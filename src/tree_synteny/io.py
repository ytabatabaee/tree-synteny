"""TSV readers and deterministic writers."""

from __future__ import annotations

import csv
import json
from collections.abc import Iterable
from contextlib import ExitStack
from io import TextIOWrapper
from itertools import pairwise
from pathlib import Path
from sys import intern

from .checkpoints import CheckpointTable, open_table
from .models import (
    AlignmentRun,
    AncestralBlock,
    BlockOccurrence,
    EdgeMappingRun,
    LeafOccurrence,
    NodeBlock,
    NodeBlockOccurrence,
    ParentMappedRun,
    UnmappedEdgeEvidence,
)
from .projection import ProjectionIssue, ProjectionSegment
from .reconcile import (
    AtomicInterval,
    ConflictRecord,
    MergeDecision,
    ParentBlock,
    ParentGap,
    ProvenanceRecord,
    ReconciledOccurrence,
)
from .utils import WrittenDigest, gzip_writer, hashed_text_writer

RUN_FIELDS = (
    "anchor_id",
    "species",
    "chrom",
    "start",
    "end",
    "ancestor",
    "anc_chrom",
    "anc_start",
    "anc_end",
    "strand",
)

PARENT_RUN_CORE_FIELDS = (
    "child_node",
    "child_block_id",
    "child_occurrence_id",
    "species",
    "chrom",
    "start",
    "end",
    "parent_node",
    "parent_chrom",
    "parent_start",
    "parent_end",
    "strand",
    "copy_id",
    "status",
    "source_anchor_id",
)

PARENT_RUN_FIELDS = PARENT_RUN_CORE_FIELDS + (
    "hypothesis_id",
    "raw_mapping_outcome",
    "inherited_barrier_status",
    "inherited_barrier_reason",
    "synteny_chain_id",
    "component_id",
    "current_edge_barrier_status",
    "current_edge_barrier_reason",
    "source_block_id",
    "fragment_id",
    "projection_copy_id",
)

NODE_BLOCK_FIELDS = (
    "block_id",
    "node",
    "chrom",
    "start",
    "end",
    "classification",
    "mapping_status",
)

NODE_OCCURRENCE_FIELDS = (
    "block_id",
    "node",
    "node_chrom",
    "node_start",
    "node_end",
    "occurrence_id",
    "copy_id",
    "status",
    "source_block_id",
)

LEAF_OCCURRENCE_FIELDS = (
    "block_id",
    "occurrence_id",
    "leaf",
    "chrom",
    "start",
    "end",
    "strand",
    "copy_id",
    "status",
    "source",
    "node",
    "node_chrom",
    "node_start",
    "node_end",
)

EDGE_MAPPING_CORE_FIELDS = (
    "child_node",
    "child_block_id",
    "child_occurrence_id",
    "child_chrom",
    "child_start",
    "child_end",
    "parent_node",
    "parent_chrom",
    "parent_start",
    "parent_end",
    "strand",
    "copy_id",
    "status",
    "source_anchor_id",
    "tool",
    "command",
)

EDGE_MAPPING_FIELDS = EDGE_MAPPING_CORE_FIELDS + (
    "hypothesis_id",
    "query_strand",
    "target_strand_explicit",
    "raw_strand_field",
    "psl_line_number",
    "component_order",
    "raw_mapping_outcome",
    "inherited_barrier_status",
    "inherited_barrier_reason",
    "synteny_chain_id",
    "component_id",
    "current_edge_barrier_status",
    "current_edge_barrier_reason",
    "source_block_id",
    "fragment_id",
    "projection_copy_id",
)

_COMMAND_RLE_FIELD = "command_rle"
_COMMAND_INDEX = EDGE_MAPPING_FIELDS.index("command")

PROJECTION_UNMAPPED_TABLE = "unmapped_edge_evidence.tsv"

UNMAPPED_EDGE_FIELDS = (
    "child_node",
    "parent_node",
    "child_block_id",
    "child_chrom",
    "child_start",
    "child_end",
    "status",
    "reason",
    "source_anchor_id",
    "tool",
    "command",
    "raw_mapping_outcome",
    "inherited_barrier_status",
    "inherited_barrier_reason",
)

LEAF_SEED_FIELDS = (
    "leaf",
    "block_id",
    "chrom",
    "start",
    "end",
    "strand",
    "copy_id",
    "status",
    "source",
)


def read_runs(path: str | Path) -> list[AlignmentRun]:
    records: list[AlignmentRun] = []
    with Path(path).open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError("input has no header")
        missing = sorted(set(RUN_FIELDS) - set(reader.fieldnames))
        if missing:
            raise ValueError(f"missing required columns: {', '.join(missing)}")
        for line_number, row in enumerate(reader, start=2):
            try:
                records.append(
                    AlignmentRun(
                        anchor_id=row["anchor_id"],
                        species=row["species"],
                        chrom=row["chrom"],
                        start=int(row["start"]),
                        end=int(row["end"]),
                        ancestor=row["ancestor"],
                        anc_chrom=row["anc_chrom"],
                        anc_start=int(row["anc_start"]),
                        anc_end=int(row["anc_end"]),
                        strand=row["strand"],
                        status=row.get("status") or "unique",
                        copy_id=row.get("copy_id") or "1",
                    )
                )
            except (KeyError, ValueError) as exc:
                raise ValueError(f"invalid record at line {line_number}: {exc}") from exc
    return records


def read_parent_runs(path: str | Path) -> list[ParentMappedRun]:
    """Read and normalize a parent-mapped run table.

    ``unmapped`` is accepted as a legacy spelling and normalized to ``unaligned``.
    """
    records: list[ParentMappedRun] = []
    with Path(path).open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError("input has no header")
        missing = sorted(set(PARENT_RUN_CORE_FIELDS) - set(reader.fieldnames))
        if missing:
            raise ValueError(f"missing required columns: {', '.join(missing)}")
        for line_number, row in enumerate(reader, start=2):
            try:
                status = row["status"]
                if status == "unmapped":
                    status = "unaligned"
                records.append(
                    ParentMappedRun(
                        child_node=row["child_node"],
                        child_block_id=row["child_block_id"],
                        child_occurrence_id=row["child_occurrence_id"],
                        species=row["species"],
                        chrom=row["chrom"],
                        start=int(row["start"]),
                        end=int(row["end"]),
                        parent_node=row["parent_node"],
                        parent_chrom=row["parent_chrom"],
                        parent_start=int(row["parent_start"]),
                        parent_end=int(row["parent_end"]),
                        strand=row["strand"],
                        copy_id=row["copy_id"],
                        status=status,
                        source_anchor_id=row["source_anchor_id"],
                        hypothesis_id=row.get("hypothesis_id", ""),
                        raw_mapping_outcome=row.get("raw_mapping_outcome", ""),
                        inherited_barrier_status=row.get("inherited_barrier_status", ""),
                        inherited_barrier_reason=row.get("inherited_barrier_reason", ""),
                        synteny_chain_id=row.get("synteny_chain_id", ""),
                        component_id=row.get("component_id", ""),
                        current_edge_barrier_status=row.get("current_edge_barrier_status", ""),
                        current_edge_barrier_reason=row.get("current_edge_barrier_reason", ""),
                        source_block_id=row.get("source_block_id", ""),
                        fragment_id=row.get("fragment_id", ""),
                        projection_copy_id=row.get("projection_copy_id", ""),
                    )
                )
            except (KeyError, ValueError) as exc:
                raise ValueError(f"invalid record at line {line_number}: {exc}") from exc
    return records


def iter_node_blocks(path: str | Path | CheckpointTable) -> Iterable[NodeBlock]:
    with open_table(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError("input has no header")
        missing = sorted(set(NODE_BLOCK_FIELDS) - set(reader.fieldnames))
        if missing:
            raise ValueError(f"missing required columns: {', '.join(missing)}")
        for line_number, row in enumerate(reader, start=2):
            try:
                yield NodeBlock(
                    row["block_id"],
                    intern(row["node"]),
                    intern(row["chrom"]),
                    int(row["start"]),
                    int(row["end"]),
                    intern(row["classification"]),
                    intern(row["mapping_status"]),
                )
            except (KeyError, ValueError) as exc:
                raise ValueError(f"invalid node block at line {line_number}: {exc}") from exc


def read_node_blocks(path: str | Path) -> list[NodeBlock]:
    return list(iter_node_blocks(path))


def iter_node_occurrences(path: str | Path | CheckpointTable) -> Iterable[NodeBlockOccurrence]:
    with open_table(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError("input has no header")
        missing = sorted(set(NODE_OCCURRENCE_FIELDS) - set(reader.fieldnames))
        if missing:
            raise ValueError(f"missing required columns: {', '.join(missing)}")
        for line_number, row in enumerate(reader, start=2):
            try:
                yield NodeBlockOccurrence(
                    row["block_id"],
                    row["node"],
                    row["node_chrom"],
                    int(row["node_start"]),
                    int(row["node_end"]),
                    row["occurrence_id"],
                    row["copy_id"],
                    row["status"],
                    row["source_block_id"],
                )
            except (KeyError, ValueError) as exc:
                raise ValueError(f"invalid node occurrence at line {line_number}: {exc}") from exc


def read_node_occurrences(path: str | Path) -> list[NodeBlockOccurrence]:
    return list(iter_node_occurrences(path))


def iter_leaf_occurrences(path: str | Path | CheckpointTable) -> Iterable[LeafOccurrence]:
    with open_table(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError("input has no header")
        missing = sorted(set(LEAF_OCCURRENCE_FIELDS) - set(reader.fieldnames))
        if missing:
            raise ValueError(f"missing required columns: {', '.join(missing)}")
        for line_number, row in enumerate(reader, start=2):
            try:
                yield LeafOccurrence(
                    row["block_id"],
                    row["occurrence_id"],
                    row["leaf"],
                    row["chrom"],
                    int(row["start"]),
                    int(row["end"]),
                    row["strand"],
                    row["copy_id"],
                    row["status"],
                    row["source"],
                    row["node"],
                    row["node_chrom"],
                    int(row["node_start"]),
                    int(row["node_end"]),
                )
            except (KeyError, ValueError) as exc:
                raise ValueError(f"invalid leaf occurrence at line {line_number}: {exc}") from exc


def read_leaf_occurrences(path: str | Path) -> list[LeafOccurrence]:
    return list(iter_leaf_occurrences(path))


def read_reconciled_occurrences(path: str | Path) -> list[ReconciledOccurrence]:
    with Path(path).open(newline="", encoding="utf-8") as handle:
        return [
            ReconciledOccurrence(**{key: int(value) if key in {"start", "end", "anc_start", "anc_end"}
                                    else value for key, value in row.items()})
            for row in csv.DictReader(handle, delimiter="\t")
        ]


def iter_edge_mapping_runs(path: str | Path | CheckpointTable) -> Iterable[EdgeMappingRun]:
    with open_table(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError("input has no header")
        fields = set(reader.fieldnames)
        compact = _COMMAND_RLE_FIELD in fields
        if compact:
            if "command" in fields:
                raise ValueError("edge mapping input has both command encodings")
            fields.add("command")
        missing = sorted(set(EDGE_MAPPING_CORE_FIELDS) - fields)
        if missing:
            raise ValueError(f"missing required columns: {', '.join(missing)}")
        previous_command = None
        for line_number, row in enumerate(reader, start=2):
            try:
                if compact:
                    value = row[_COMMAND_RLE_FIELD]
                    if value and value.startswith("="):
                        previous_command = intern(value[1:])
                    elif value != "" or previous_command is None:
                        raise ValueError("invalid compact command")
                    command = previous_command
                else:
                    command = intern(row["command"])
                yield EdgeMappingRun(
                    intern(row["child_node"]),
                    intern(row["child_block_id"]),
                    intern(row["child_occurrence_id"]),
                    intern(row["child_chrom"]),
                    int(row["child_start"]),
                    int(row["child_end"]),
                    intern(row["parent_node"]),
                    intern(row["parent_chrom"]),
                    int(row["parent_start"]),
                    int(row["parent_end"]),
                    row["strand"],
                    intern(row["copy_id"]),
                    intern(row["status"]),
                    row["source_anchor_id"],
                    intern(row["tool"]),
                    command,
                    row.get("hypothesis_id", ""),
                    row.get("query_strand", ""),
                    row.get("target_strand_explicit", ""),
                    row.get("raw_strand_field", ""),
                    int(row.get("psl_line_number") or 0),
                    int(row.get("component_order") or 0),
                    row.get("raw_mapping_outcome", ""),
                    row.get("inherited_barrier_status", ""),
                    row.get("inherited_barrier_reason", ""),
                    row.get("synteny_chain_id", ""),
                    row.get("component_id", ""),
                    row.get("current_edge_barrier_status", ""),
                    row.get("current_edge_barrier_reason", ""),
                    intern(row.get("source_block_id", "")),
                    row.get("fragment_id", ""),
                    row.get("projection_copy_id", ""),
                )
            except (KeyError, ValueError) as exc:
                raise ValueError(f"invalid edge mapping at line {line_number}: {exc}") from exc


def read_edge_mapping_runs(path: str | Path) -> list[EdgeMappingRun]:
    return list(iter_edge_mapping_runs(path))


def read_leaf_seed_blocks(path: str | Path) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    with Path(path).open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError("input has no header")
        missing = sorted(set(LEAF_SEED_FIELDS) - set(reader.fieldnames))
        if missing:
            raise ValueError(f"missing required columns: {', '.join(missing)}")
        for row in reader:
            rows.append({field: row[field] for field in LEAF_SEED_FIELDS})
    return rows


def validate_parent_runs(
    records: list[ParentMappedRun], parent_node: str | None = None, *, block_aware: bool = False,
    identities_sorted: bool = False,
) -> tuple[list[str], list[str]]:
    """Return fatal errors and warnings that require scientific review."""
    errors: list[str] = []
    warnings: list[str] = []
    parents = sorted({record.parent_node for record in records})
    if len(parents) > 1:
        errors.append(f"mixed parent nodes: {', '.join(parents)}")
    if parent_node is not None and any(record.parent_node != parent_node for record in records):
        errors.append(f"records do not all use requested parent node {parent_node!r}")
    if identities_sorted:
        identities = (record.record_id for record in records)
        duplicate = any(a == b for a, b in pairwise(identities))
    else:
        duplicate = len(records) != len({record.record_id for record in records})
    if duplicate:
        errors.append("duplicate record identities")

    if not block_aware:
        first_copy: dict[tuple[str, str, str], str] = {}
        for record in records:
            key = (record.child_node, record.child_block_id, record.child_occurrence_id)
            if first_copy.setdefault(key, record.copy_id) != record.copy_id:
                errors.append("child occurrence identity is associated with incompatible copy IDs")
                break

    ordered = sorted(
        records,
        key=lambda record: (
            record.child_node,
            record.species,
            record.parent_chrom,
            record.parent_start,
            record.parent_end,
            record.copy_id,
        ),
    )
    for previous, current in pairwise(ordered):
        if warning := parent_overlap_warning(previous, current):
            warnings.append(warning)
    return errors, sorted(set(warnings))


def parent_overlap_warning(previous, current):
    if (
        previous.child_node == current.child_node
        and previous.species == current.species
        and previous.parent_chrom == current.parent_chrom
        and previous.copy_id == current.copy_id
        and current.parent_start < previous.parent_end
        and previous.status != "duplicated"
        and current.status != "duplicated"
        and previous.child_occurrence_id != current.child_occurrence_id
    ):
        return ("overlapping parent mappings imply possible unmarked duplication: "
                f"{previous.source_anchor_id}, {current.source_anchor_id}")
    return None


def _write_dataclasses(path: str | Path, records: Iterable[object], fields: list[str], *, checksum=False):
    rows = (tuple(getattr(record, field) for field in fields) for record in records)
    return _write_tsv_rows(path, fields, rows, checksum=checksum)


def _write_tsv_rows(path, fields, rows, *, checksum):
    path = Path(path)
    with ExitStack() as stack:
        if checksum:
            handle, digest = stack.enter_context(hashed_text_writer(path))
        elif path.suffix == ".gz":
            compressed = stack.enter_context(gzip_writer(path))
            handle = stack.enter_context(TextIOWrapper(compressed, encoding="utf-8", newline=""))
        else:
            handle = stack.enter_context(path.open("w", newline="", encoding="utf-8"))
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)
    return WrittenDigest(digest.hexdigest()) if checksum else None


def write_blocks(path: str | Path, blocks: Iterable[AncestralBlock]) -> None:
    _write_dataclasses(
        path,
        blocks,
        [
            "block_id",
            "ancestor",
            "anc_chrom",
            "anc_start",
            "anc_end",
            "species_count",
            "occurrence_count",
        ],
    )


def write_occurrences(path: str | Path, occurrences: Iterable[BlockOccurrence]) -> None:
    _write_dataclasses(
        path,
        occurrences,
        [
            "block_id",
            "occurrence_id",
            "species",
            "chrom",
            "start",
            "end",
            "strand",
            "copy_id",
            "status",
            "ancestor",
            "anc_chrom",
            "anc_start",
            "anc_end",
            "source_anchor_id",
        ],
    )


def write_summary(path: str | Path, summary: dict[str, object]) -> None:
    with Path(path).open("w", encoding="utf-8") as stream:
        json.dump(summary, stream, indent=2, sort_keys=True)
        stream.write("\n")


def write_parent_blocks(path: str | Path, records: Iterable[ParentBlock]) -> None:
    _write_dataclasses(path, records, list(ParentBlock.__dataclass_fields__))


def write_reconciled_occurrences(
    path: str | Path, records: Iterable[ReconciledOccurrence]
) -> None:
    _write_dataclasses(path, records, list(ReconciledOccurrence.__dataclass_fields__))


def write_atomic_intervals(path: str | Path, records: Iterable[AtomicInterval]) -> None:
    _write_dataclasses(path, records, list(AtomicInterval.__dataclass_fields__))


def write_provenance(path: str | Path, records: Iterable[ProvenanceRecord]) -> None:
    _write_dataclasses(path, records, list(ProvenanceRecord.__dataclass_fields__))


def write_conflicts(path: str | Path, records: Iterable[ConflictRecord]) -> None:
    _write_dataclasses(path, records, list(ConflictRecord.__dataclass_fields__))


def write_parent_gaps(path: str | Path, records: Iterable[ParentGap]) -> None:
    _write_dataclasses(path, records, list(ParentGap.__dataclass_fields__))


def write_projection_segments(path, rows: Iterable[ProjectionSegment]) -> None:
    _write_dataclasses(path, rows, list(ProjectionSegment.__dataclass_fields__))


def write_projection_issues(path, rows: Iterable[ProjectionIssue]) -> None:
    _write_dataclasses(path, rows, list(ProjectionIssue.__dataclass_fields__))


def read_projection_issues(path: Path | CheckpointTable) -> list[ProjectionIssue]:
    with open_table(path) as stream:
        return [
            ProjectionIssue(**{key: int(value) if key in {"start", "end"} else value
                               for key, value in row.items()})
            for row in csv.DictReader(stream, delimiter="\t")
        ]


def write_node_blocks(path: str | Path, records: Iterable[NodeBlock], *, checksum=False):
    return _write_dataclasses(path, records, list(NODE_BLOCK_FIELDS), checksum=checksum)


def write_node_occurrences(path: str | Path, records: Iterable[NodeBlockOccurrence], *, checksum=False):
    return _write_dataclasses(path, records, list(NODE_OCCURRENCE_FIELDS), checksum=checksum)


def write_leaf_occurrences(path: str | Path, records: Iterable[LeafOccurrence], *, checksum=False):
    return _write_dataclasses(path, records, list(LEAF_OCCURRENCE_FIELDS), checksum=checksum)


def write_edge_mapping_runs(path: str | Path, records: Iterable[EdgeMappingRun], *,
                            checksum=False, compact=False):
    fields = list(EDGE_MAPPING_FIELDS)
    if not compact:
        return _write_dataclasses(path, records, fields, checksum=checksum)

    def rows():
        previous = None
        for record in records:
            values = [getattr(record, field) for field in EDGE_MAPPING_FIELDS]
            # A blank cell repeats the last command. "=" starts an explicit value,
            # including an empty command, with no ambiguity about its contents.
            values[_COMMAND_INDEX] = "" if record.command == previous else "=" + record.command
            previous = record.command
            yield values

    fields[_COMMAND_INDEX] = _COMMAND_RLE_FIELD
    return _write_tsv_rows(path, fields, rows(), checksum=checksum)


def write_parent_runs(path: str | Path, records: Iterable[ParentMappedRun]) -> None:
    _write_dataclasses(path, records, list(PARENT_RUN_FIELDS))


def iter_unmapped_edge_evidence(
    path: str | Path | CheckpointTable,
) -> Iterable[UnmappedEdgeEvidence]:
    with open_table(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames != list(UNMAPPED_EDGE_FIELDS):
            raise ValueError("Invalid unmapped edge evidence header")
        for line, row in enumerate(reader, 2):
            try:
                row["child_start"] = int(row["child_start"])
                row["child_end"] = int(row["child_end"])
                yield UnmappedEdgeEvidence(**row)
            except (TypeError, ValueError) as error:
                raise ValueError(f"Invalid unmapped edge evidence at line {line}: {error}") from error


def write_unmapped_edge_evidence(
    path: str | Path, records: Iterable[UnmappedEdgeEvidence], *, checksum=False,
):
    return _write_dataclasses(path, records, list(UNMAPPED_EDGE_FIELDS), checksum=checksum)


def write_merge_decisions(path: str | Path, records: Iterable[MergeDecision]) -> None:
    _write_dataclasses(path, records, list(MergeDecision.__dataclass_fields__))


def write_node_statistics(path: str | Path, rows: Iterable[dict[str, object]]) -> None:
    materialized = list(rows)
    fields = sorted({key for row in materialized for key in row})
    with Path(path).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in materialized:
            writer.writerow({field: json.dumps(row.get(field), sort_keys=True) if isinstance(row.get(field), (dict, list)) else row.get(field, "") for field in fields})
