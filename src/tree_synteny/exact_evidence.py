"""Indexed coordinates for compact finalization checkpoints."""

from __future__ import annotations

import json
import sqlite3
from contextlib import closing

SUPPORT_DATABASE = "exact_support.sqlite"
SUPPORT_FORMAT = "sqlite-v1"


def has_index(directory):
    mode = json.loads((directory / "manifest.json").read_text()).get("evidence_format")
    if mode is not None and mode != SUPPORT_FORMAT:
        raise ValueError(f"unsupported exact evidence format: {mode}")
    return mode == SUPPORT_FORMAT


def save_index(connection, edges, row_ranges, piece_keys, disconnected, coarse_links):
    """Attach exact-evidence identities in the caller's committed transaction."""
    coarse_keys, coarse_by_piece, accepted = coarse_links
    connection.executescript("""
        BEGIN;
        CREATE TABLE edge (id INTEGER PRIMARY KEY, parent TEXT, child TEXT,
                           first_row INTEGER, last_row INTEGER, UNIQUE (parent, child));
        CREATE TABLE piece (id INTEGER PRIMARY KEY, name TEXT, coarse INTEGER, connected INTEGER);
        CREATE TABLE coarse_block (id INTEGER PRIMARY KEY, name TEXT);
        CREATE TABLE coarse_link (a INTEGER, b INTEGER, PRIMARY KEY (a, b)) WITHOUT ROWID;
        CREATE VIEW exact_rows AS
            SELECT s.rowid AS ordinal, s.edge, s.run, p.name AS parent_piece, q.name AS child_piece,
                   s.p0, s.p1, s.q0, s.q1, CASE WHEN s.reverse THEN '-' ELSE '+' END AS strand,
                   s.eligible AND p.connected AS fine_link,
                   pc.name AS parent_coarse, qc.name AS child_coarse,
                   s.eligible AND p.connected AND l.a IS NOT NULL AS coarse_link
            FROM support AS s
            JOIN piece AS p ON p.id = s.parent
            JOIN piece AS q ON q.id = s.child
            JOIN coarse_block AS pc ON pc.id = p.coarse
            JOIN coarse_block AS qc ON qc.id = q.coarse
            LEFT JOIN coarse_link AS l ON l.a = min(p.coarse, q.coarse)
                                      AND l.b = max(p.coarse, q.coarse);
    """)
    connection.executemany("INSERT INTO edge VALUES (?, ?, ?, ?, ?)", (
        (i, parent, child, *row_ranges.get(i, (0, -1))) for i, (parent, child) in enumerate(edges)
    ))
    connection.executemany("INSERT INTO piece VALUES (?, ?, ?, ?)", (
        (i, block_id, coarse_by_piece[i], i not in disconnected)
        for i, (_, block_id) in enumerate(piece_keys)
    ))
    connection.executemany("INSERT INTO coarse_block VALUES (?, ?)", (
        (i, name) for i, (_, name) in enumerate(coarse_keys)
    ))
    connection.executemany("INSERT INTO coarse_link VALUES (?, ?)", sorted(accepted))
    connection.execute("DROP TABLE support_ranges")


def open_index(path):
    uri = path.resolve().as_uri() + "?mode=ro&immutable=1"
    return closing(sqlite3.connect(uri, uri=True))


def coarse_projections(connection, parent, child):
    row = connection.execute(
        "SELECT first_row, last_row FROM edge WHERE parent = ? AND child = ?", (parent, child),
    ).fetchone()
    if row is None:
        raise ValueError(f"missing exact support edge {child} → {parent}")
    yield from connection.execute(
        "SELECT parent_coarse, child_coarse, p0, p1, q0, q1, strand "
        "FROM exact_rows WHERE ordinal BETWEEN ? AND ? AND coarse_link ORDER BY ordinal", row,
    )
