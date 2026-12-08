"""Project exact saved components to a retained HAL ancestor in one liftover."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Sequence
from dataclasses import replace

from .extract import EdgeExtractionResult
from .hal import hal_ancestral_path
from .io import validate_parent_runs
from .models import NodeBlock, ParentMappedRun
from .projection import union_intervals
from .psl_extract import HalPslPiecewiseExtractor
from .utils import effective_status, project_interval


def _aligned_union(rows: Sequence[ParentMappedRun]) -> int:
    intervals = defaultdict(list)
    for row in rows:
        intervals[row.chrom].append((row.start, row.end))
    return sum(hi - lo for spans in intervals.values() for lo, hi in union_intervals(spans))


def project_polytomy_child(
    extractor: HalPslPiecewiseExtractor, rows: Sequence[ParentMappedRun], *, child: str, ancestor: str,
    parent_region: tuple[str, int, int] | None = None,
) -> tuple[list[ParentMappedRun], EdgeExtractionResult, dict[str, object]]:
    path = hal_ancestral_path(extractor.parent_map, child, ancestor)
    errors, warnings = validate_parent_runs(list(rows), path[1], block_aware=True)
    if any(row.child_node != child for row in rows):
        errors.append(f"records do not all use requested child node {child!r}")
    if errors:
        raise ValueError("; ".join(errors))
    if parent_region and (parent_region[1] < 0 or parent_region[1] >= parent_region[2]):
        raise ValueError("expected a nonempty half-open parent region")

    source_coords = defaultdict(list)
    for row in sorted(rows, key=lambda record: record.record_id):
        source_coords[row.chrom, row.start, row.end].append(row)
    sources = {}
    seeds = []
    for index, ((chrom, start, end), members) in enumerate(sorted(source_coords.items()), 1):
        component = f"component{index:09d}"
        sources[component] = members
        seeds.append(NodeBlock(component, child, chrom, start, end))
    lift = extractor.extract(child, ancestor, child, ancestor, seeds,
                             allow_ancestor_path=True, detailed_audit=False)

    projected = []
    for piece in lift.runs:
        lo, hi = piece.parent_start, piece.parent_end
        if parent_region:
            chrom, start, end = parent_region
            if piece.parent_chrom != chrom:
                continue
            lo, hi = max(lo, start), min(hi, end)
            if lo >= hi:
                continue
        child_start, child_end = project_interval(
            lo, hi, piece.parent_start, piece.parent_end, piece.child_start, piece.strand,
        )
        for source in sources[piece.child_block_id]:
            inherited = effective_status(source.status, source.inherited_barrier_status,
                                         source.current_edge_barrier_status,
                                         "ambiguous" if source.hypothesis_id else "")
            status = effective_status(inherited, piece.status)
            hypothesis = ":".join(filter(None, (source.hypothesis_id, piece.hypothesis_id)))
            projected.append(replace(
                source, start=child_start, end=child_end, parent_node=ancestor,
                parent_chrom=piece.parent_chrom, parent_start=lo, parent_end=hi, strand=piece.strand,
                status=status, hypothesis_id=hypothesis, raw_mapping_outcome=piece.raw_mapping_outcome,
                inherited_barrier_status="" if inherited == "unique" else inherited,
                inherited_barrier_reason="; ".join(filter(None, (
                    source.inherited_barrier_reason, source.current_edge_barrier_reason,
                    f"saved source status {inherited}" if inherited != "unique" else "",
                ))),
                current_edge_barrier_status=piece.current_edge_barrier_status,
                current_edge_barrier_reason=piece.current_edge_barrier_reason,
                fragment_id=":".join(filter(None, (
                    source.fragment_id, piece.source_anchor_id, piece.fragment_id, f"{lo}-{hi}",
                ))),
            ))
    projected.sort(key=lambda row: (row.parent_chrom, row.parent_start, row.parent_end, row.record_id))
    return projected, lift, {
        "hal_path": str(extractor.hal_path), "hal_sha256": extractor.hal_checksum,
        "ancestral_path": path, "parent_region": parent_region, "tools": lift.tool_versions,
        "commands": lift.commands, "source_rows": len(rows), "source_query_intervals": len(seeds),
        "source_blocks": len({row.child_block_id for row in rows}), "source_aligned_bp": _aligned_union(rows),
        "direct_projected_rows": len(projected), "direct_projected_source_bp": _aligned_union(projected),
        "projected_source_blocks": len({row.child_block_id for row in projected}),
        "raw_direct_projection": lift.edge_statistics, "warnings": [*warnings, *lift.warnings],
    }
