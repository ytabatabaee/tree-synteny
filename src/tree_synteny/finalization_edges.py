"""Compact, verified edge geometry for repeated downward passes."""

from __future__ import annotations

import json
from dataclasses import dataclass
from struct import Struct
from struct import error as StructError
from typing import NamedTuple

from .checkpoints import CheckpointError, CheckpointTable
from .finalization_stages import phase_tables
from .utils import WrittenDigest, accepted_mapping, hashed_binary_writer, hashed_text_writer

# Dictionary codes for block, query sequence and target sequence, followed by
# four half-open coordinates and flags. Record ordinals match the clipped TSV
# iterator, including rejected and ambiguous mappings needed for ordinal replay.
_RECORD = Struct("<IIIQQQQB")
_BATCH_BYTES = _RECORD.size * 32768
_REVERSE, _ACCEPTED, _BARRIER = 1, 2, 4


class CompactEdgeRun(NamedTuple):
    child_node: str
    child_block_id: str
    child_chrom: str
    child_start: int
    child_end: int
    parent_node: str
    parent_chrom: str
    parent_start: int
    parent_end: int
    strand: str
    accepted: bool
    ambiguous_barrier: bool


def edge_accepted(run):
    return run.accepted if isinstance(run, CompactEdgeRun) else accepted_mapping(run)


def edge_ambiguous_barrier(run):
    if isinstance(run, CompactEdgeRun):
        return run.ambiguous_barrier
    return "ambiguous" in (run.inherited_barrier_status, run.current_edge_barrier_status)


@dataclass(frozen=True, slots=True)
class _PackedEdge:
    parent: str
    child: str
    rows: CheckpointTable
    names: CheckpointTable

    def __iter__(self):
        with self.names.open_text() as stream:
            blocks, q_chroms, p_chroms = json.load(stream)
        with self.rows.open_binary() as stream:
            try:
                while data := stream.read(_BATCH_BYTES):
                    for block, query, target, q0, q1, p0, p1, flags in _RECORD.iter_unpack(data):
                        yield CompactEdgeRun(
                            self.child, blocks[block], q_chroms[query], q0, q1,
                            self.parent, p_chroms[target], p0, p1, "-" if flags & _REVERSE else "+",
                            bool(flags & _ACCEPTED), bool(flags & _BARRIER),
                        )
            except (IndexError, StructError) as error:
                raise CheckpointError(f"invalid packed edge data in {self.rows.path}") from error


def pack_edge(directory, name, parent, child, runs):
    """Decode and mask a verified native edge once, retaining every row ordinal."""
    columns = ({}, {}, {})

    def rows(path):
        buffer = bytearray(_BATCH_BYTES)
        offset = 0
        block_ids, query_ids, target_ids = columns
        with hashed_binary_writer(path) as (stream, digest):
            for run in runs:
                if (run.parent_node, run.child_node) != (parent, child):
                    raise ValueError("stored downward mapping run disagrees with original child block/edge")
                flags = (int(run.strand == "-") * _REVERSE
                         | int(accepted_mapping(run)) * _ACCEPTED
                         | int(edge_ambiguous_barrier(run)) * _BARRIER)
                block = block_ids.setdefault(run.child_block_id, len(block_ids))
                query = query_ids.setdefault(run.child_chrom, len(query_ids))
                target = target_ids.setdefault(run.parent_chrom, len(target_ids))
                _RECORD.pack_into(buffer, offset, block, query, target, run.child_start, run.child_end,
                                  run.parent_start, run.parent_end, flags)
                offset += _RECORD.size
                if offset == _BATCH_BYTES:
                    stream.write(buffer)
                    offset = 0
            if offset:
                stream.write(memoryview(buffer)[:offset])
        return WrittenDigest(digest.hexdigest())

    def names(path):
        with hashed_text_writer(path) as (stream, digest):
            json.dump([list(column) for column in columns], stream, separators=(",", ":"))
        return WrittenDigest(digest.hexdigest())

    tables = phase_tables(directory, name, {"rows.bin": rows, "names.json": names})
    return _PackedEdge(parent, child, tables["rows.bin"], tables["names.json"])
