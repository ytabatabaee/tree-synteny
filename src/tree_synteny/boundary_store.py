"""Disk-backed compact boundary closure for large trees."""

from __future__ import annotations

import sqlite3
from collections import defaultdict
from contextlib import closing
from dataclasses import dataclass
from itertools import islice
from pathlib import Path
from time import perf_counter

from .utils import log_memory_phase

_BATCH_SIZE = 8192
_SCHEMA = """
PRAGMA journal_mode = OFF;
PRAGMA synchronous = OFF;
PRAGMA cache_size = -65536;
PRAGMA temp_store = FILE;
PRAGMA mmap_size = 0;
CREATE TABLE block (id INTEGER PRIMARY KEY, sequence INTEGER, lo INTEGER, hi INTEGER, name TEXT);
CREATE TABLE mapping (
    id INTEGER PRIMARY KEY, source INTEGER, lo INTEGER, hi INTEGER,
    target INTEGER, target_start INTEGER, strand INTEGER
);
CREATE VIRTUAL TABLE block_span USING rtree(id, seq_lo, seq_hi, lo, hi);
CREATE VIRTUAL TABLE mapping_span USING rtree(id, seq_lo, seq_hi, lo, hi);
CREATE TABLE reached (
    sequence INTEGER, point INTEGER, structural INTEGER, PRIMARY KEY (sequence, point)
) WITHOUT ROWID;
CREATE TABLE frontier (id INTEGER PRIMARY KEY, sequence INTEGER, point INTEGER);
CREATE TABLE batch (id INTEGER PRIMARY KEY, sequence INTEGER, point INTEGER);
CREATE TRIGGER enqueue AFTER INSERT ON reached BEGIN
    INSERT INTO frontier(sequence, point) VALUES (NEW.sequence, NEW.point);
END;
"""

# R-tree boxes are rounded outwards. The integer predicates and projection
# arithmetic below establish the exact inclusivity and coordinates.
_PROPAGATE = """
INSERT OR IGNORE INTO reached
SELECT image.sequence, image.point, ?
FROM (
    SELECT m.target AS sequence, m.target_start + CASE m.strand
        WHEN 1 THEN p.point - m.lo ELSE m.hi - p.point END AS point
    FROM batch AS p
    CROSS JOIN mapping_span AS box
    CROSS JOIN mapping AS m
    WHERE m.id = box.id AND box.seq_lo <= p.sequence AND box.seq_hi >= p.sequence
      AND box.lo <= p.point AND box.hi >= p.point
      AND m.source = p.sequence AND m.lo <= p.point AND m.hi >= p.point
) AS image
WHERE EXISTS (
    SELECT 1 FROM block_span AS box
    CROSS JOIN block AS b
    WHERE b.id = box.id AND box.seq_lo <= image.sequence AND box.seq_hi >= image.sequence
      AND box.lo <= image.point AND box.hi >= image.point
      AND b.sequence = image.sequence AND b.lo <= image.point AND b.hi >= image.point
)
"""


@dataclass(frozen=True)
class _Cuts:
    database: Path
    node_sequences: dict
    structural: bool

    def __getitem__(self, node):
        cuts = defaultdict(set)
        uri = self.database.resolve().as_uri() + "?mode=ro&immutable=1"
        with closing(sqlite3.connect(uri, uri=True)) as connection:
            connection.execute("PRAGMA cache_size = -65536")
            for sequence in self.node_sequences.get(node, ()):
                rows = connection.execute(
                    """
                    SELECT b.name, r.point FROM block AS b
                    CROSS JOIN reached AS r
                    WHERE b.sequence = ? AND r.sequence = b.sequence
                      AND r.point > b.lo AND r.point < b.hi AND r.structural >= ?
                    """, (sequence, self.structural),
                )
                for block, point in rows:
                    cuts[block].add(point)
        return cuts


def _index(connection, table, rows, placeholders):
    iterator = enumerate(rows, 1)
    while batch := list(islice(iterator, _BATCH_SIZE)):
        connection.executemany(f"INSERT INTO {table} VALUES ({placeholders})",
                               ((i, *row) for i, row in batch))
        connection.executemany(f"INSERT INTO {table}_span VALUES (?, ?, ?, ?, ?)",
                               ((i, row[0], row[0], row[1], row[2]) for i, row in batch))


def close_disk_boundaries(packages, mappings, seeds, scratch):
    """Keep the boundary index, visited coordinates and propagation queue on disk."""
    database = scratch / "boundary-closure.sqlite"
    sequences = {}
    node_sequences = defaultdict(list)

    def sequence_id(key):
        index = sequences.get(key)
        if index is None:
            index = len(sequences)
            sequences[key] = index
            node_sequences[key[0]].append(index)
        return index

    with closing(sqlite3.connect(database)) as connection, connection:
        connection.executescript(_SCHEMA)
        started = perf_counter()
        _index(connection, "block", (
            (sequence_id((node, block.chrom)), block.start, block.end, block.block_id)
            for node, package in packages.items() for block in package.blocks
        ), "?, ?, ?, ?, ?")
        _index(connection, "mapping", (
            (sequence_id(source), lo, hi, sequence_id(target), start, strand)
            for source, lo, hi, target, start, strand in mappings
        ), "?, ?, ?, ?, ?, ?, ?")
        connection.execute("CREATE INDEX blocks_by_sequence ON block(sequence)")
        log_memory_phase("finalization", "indexed disk-backed boundary mappings", started=started)
        for structural in (True, False):
            started = perf_counter()
            before = connection.total_changes
            connection.executemany(
                "INSERT OR IGNORE INTO reached VALUES (?, ?, ?)",
                ((sequence_id(key), point, structural) for key, _, point in seeds(structural=structural)),
            )
            while connection.execute("SELECT 1 FROM frontier LIMIT 1").fetchone():
                connection.execute("DELETE FROM batch")
                connection.execute("INSERT INTO batch SELECT * FROM frontier ORDER BY id LIMIT ?", (_BATCH_SIZE,))
                connection.execute("DELETE FROM frontier WHERE id <= (SELECT max(id) FROM batch)")
                connection.execute(_PROPAGATE, (structural,))
            count = connection.execute("SELECT count(*) FROM reached WHERE structural=?", (structural,)).fetchone()[0]
            if connection.total_changes > before:
                label = "structural" if structural else "eligibility"
                log_memory_phase("finalization", f"propagated disk-backed {label} boundaries ({count:,} new coordinates)",
                                 started=started)
    return _Cuts(database, node_sequences, False), _Cuts(database, node_sequences, True)
