"""Joint reconciliation of saved child mappings at one unresolved node."""

from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections import defaultdict
from collections.abc import Mapping, Sequence
from dataclasses import asdict, dataclass
from itertools import accumulate, groupby, pairwise
from operator import attrgetter

from .io import validate_parent_runs
from .models import ParentMappedRun
from .projection import analyze_projections, clip_issues, index_issues, union_intervals
from .reconcile import ReconcileConfig
from .utils import accepted_mapping, effective_status, log_memory_phase, project_interval


@dataclass(frozen=True, slots=True)
class _Evidence:
    run: ParentMappedRun
    start: int
    end: int
    segment: str
    reasons: tuple[str, ...]


@dataclass(frozen=True, slots=True)
class _Atom:
    chrom: str
    start: int
    end: int
    evidence: tuple[_Evidence, ...]
    blocks: dict[str, str]
    tracks: dict[tuple[str, str], str]
    conflicts: dict[str, tuple[str, ...]]


def _placement_key(row, child_chrom, copy_id, hypothesis):
    return (row.child_node, row.child_block_id, row.source_block_id or row.child_block_id,
            row.child_occurrence_id, row.species, child_chrom, row.parent_chrom,
            row.strand, copy_id, hypothesis)


def _projection_evidence(records, config):
    segments, issues = analyze_projections(records, config)
    by_placement = defaultdict(list)
    for segment in segments:
        key = _placement_key(segment, segment.child_chrom, segment.copy_id, segment.hypothesis_id)
        by_placement[key].append(segment)
    segment_index = {}
    for key, track in by_placement.items():
        track.sort(key=attrgetter("child_start"))
        starts = [segment.child_start for segment in track]
        greatest_ends = list(accumulate((segment.child_end for segment in track), max))
        segment_index[key] = track, starts, greatest_ends
    issue_index = index_issues(issues)

    for run in records:
        copy = run.copy_id or run.projection_copy_id
        key = _placement_key(run, run.chrom, copy, "" if copy else run.hypothesis_id)
        track, starts, greatest_ends = segment_index.get(key, ((), (), ()))
        first = bisect_left(greatest_ends, run.end)
        last = bisect_right(starts, run.start)
        matches = [segment.segment_id for segment in track[first:last]
                   if run.end <= segment.child_end and segment.start <= run.parent_start
                   and run.parent_end <= segment.end]
        status = effective_status(run.status, run.inherited_barrier_status, run.current_edge_barrier_status)
        base = set() if status == "unique" else {status}
        if status == "unique" and (not accepted_mapping(run) or run.hypothesis_id):
            base.add("unresolved_placement")
        if len(matches) != 1:
            if status != "unaligned":
                base.add("unresolved_projection_segment")
            matches = [""]
        for start, end, local_issues in clip_issues(run, issue_index):
            reasons = base if status == "unaligned" else base | local_issues
            yield _Evidence(run, start, end, matches[0], tuple(sorted(reasons)))


def _make_atom(chrom, start, end, items):
    block_ids, segment_ids, conflicts = defaultdict(set), defaultdict(set), defaultdict(set)
    for item in items:
        child = item.run.child_node
        if item.reasons:
            conflicts[child].update(set(item.reasons) - {"unaligned"})
            continue
        block_ids[child].add(item.run.child_block_id)
        segment_ids[child, item.run.species].add(item.segment)
    for child, blocks in block_ids.items():
        if len(blocks) > 1:
            conflicts[child].add("competing_child_blocks")
    for (child, _), tracks in segment_ids.items():
        if len(tracks) > 1:
            conflicts[child].add("competing_child_occurrences")
    blocked = {child: tuple(sorted(reasons)) for child, reasons in conflicts.items() if reasons}
    return _Atom(
        chrom, start, end, tuple(sorted(items, key=lambda item: item.run.record_id)),
        {child: next(iter(ids)) for child, ids in block_ids.items() if child not in blocked},
        {key: next(iter(ids)) for key, ids in segment_ids.items() if key[0] not in blocked}, blocked,
    )


def _atoms(observations):
    # Ordered input bounds the sweep to one ancestral sequence at a time.
    for chrom, items in groupby(observations, key=lambda item: item.run.parent_chrom):
        starts, ends = defaultdict(list), defaultdict(list)
        for item in items:
            starts[item.start].append(item)
            ends[item.end].append(item)
        active = set()
        for start, end in pairwise(sorted(starts.keys() | ends.keys())):
            active.difference_update(ends.get(start, ()))
            active.update(starts.get(start, ()))
            if active:
                yield _make_atom(chrom, start, end, active)


def _join(previous, current, block_history, track_history):
    support = sorted({child for (child, species), segment in previous.tracks.items()
                      if current.tracks.get((child, species)) == segment})
    blocked = defaultdict(set)
    for atom in (previous, current):
        for child, reasons in atom.conflicts.items():
            blocked[child].update(reasons)
    # Remember earlier placements across gaps in a child's observations so
    # continuing support from a different child cannot bridge a contradiction.
    for child in current.blocks.keys() & block_history.keys():
        if current.blocks[child] != block_history[child]:
            blocked[child].add("child_block_change")
    for track in current.tracks.keys() & track_history.keys():
        if current.tracks[track] != track_history[track]:
            blocked[track[0]].add("projection_segment_change")
    decision = "split" if blocked or not support else "join"
    return {
        "parent_chrom": current.chrom, "left_end": previous.end, "right_start": current.start,
        "decision": decision, "supporting_children": support,
        "blocking_children": {child: sorted(reasons) for child, reasons in sorted(blocked.items())},
        "reason": "conflicting_evidence" if blocked else
                  "continuing_projection" if support else "no_continuing_projection",
    }


def _summarize_block(group, children, parent_node, index):
    covered_by_child = defaultdict(list)
    evidence_by_component = defaultdict(list)
    conflicts = defaultdict(set)
    for atom in group:
        for child, reasons in atom.conflicts.items():
            conflicts[child].update(reasons)
        for item in atom.evidence:
            child = item.run.child_node
            reasons = tuple(sorted(set(item.reasons) | set(atom.conflicts.get(child, ()))))
            interval = atom.start, atom.end
            evidence_by_component[item.run, reasons].append(interval)
            if not reasons:
                covered_by_child[child].append(interval)
    components = []
    for (run, reasons), intervals in sorted(evidence_by_component.items(), key=lambda cell: (
        cell[0][0].record_id, cell[0][1],
    )):
        for start, end in union_intervals(intervals):
            child_start, child_end = project_interval(
                start, end, run.parent_start, run.parent_end, run.start, run.strand,
            )
            components.append(asdict(run) | {
                "start": child_start, "end": child_end, "parent_start": start, "parent_end": end,
                "eligible": not reasons, "exclusion_reasons": reasons,
            })

    def aligned_length(intervals):
        return sum(end - start for start, end in union_intervals(intervals))

    support = {}
    for child in children:
        aligned = aligned_length(covered_by_child[child])
        support[child] = {
            "state": "uncertain" if conflicts[child] else "supported" if aligned else "unknown",
            "aligned_bp": aligned, "conflicts": sorted(conflicts[child]),
        }
    return {
        "block_id": f"POLY{index:08d}", "parent_node": parent_node, "parent_chrom": group[0].chrom,
        "start": group[0].start, "end": group[-1].end,
        "aligned_bp": aligned_length(interval for spans in covered_by_child.values() for interval in spans),
        "child_support": support, "components": components,
    }


def _validated_runs(child_runs, parent_node):
    children = sorted(child_runs)
    if (not parent_node.strip() or len(children) < 3 or parent_node in children
            or any(not child.strip() for child in children)):
        raise ValueError("a soft polytomy needs a named parent and at least three distinct child nodes")
    records, warnings = [], []
    for child in children:
        rows = sorted(child_runs[child], key=lambda run: run.record_id)
        if any(row.child_node != child for row in rows):
            raise ValueError(f"child {child!r} contains records from a different node")
        log_memory_phase("reconciliation", f"{parent_node}: decoded {len(rows):,} runs from {child}")
        errors, notes = validate_parent_runs(rows, parent_node, block_aware=True, identities_sorted=True)
        if errors:
            raise ValueError(f"child {child!r}: {'; '.join(errors)}")
        records.extend(rows)
        warnings.extend(notes)

    records.sort(key=lambda row: (row.parent_chrom, row.parent_start, row.parent_end, row.record_id))
    return records, warnings


def _groups(records, config, boundary):
    group = []
    block_history, track_history = {}, {}
    for current in _atoms(_projection_evidence(records, config)):
        decision = None
        if group and group[-1].chrom == current.chrom:
            decision = _join(group[-1], current, block_history, track_history)
            boundary(decision)
        if group and (decision is None or decision["decision"] == "split"):
            yield group
            group = []
            block_history.clear()
            track_history.clear()
        group.append(current)
        block_history.update(current.blocks)
        track_history.update(current.tracks)
    if group:
        yield group


def reconcile_polytomy(
    child_runs: Mapping[str, Sequence[ParentMappedRun]], *, parent_node: str,
    block_gap_policy: str = "inherited", max_merge_gap: int = 0, max_child_gap: int = 0,
) -> dict[str, object]:
    """Reconcile already projected blocks across at least three child lineages."""
    children = sorted(child_runs)
    config = ReconcileConfig(min_block_length=1, block_aware=True, block_gap_policy=block_gap_policy,
                             max_merge_gap=max_merge_gap, max_child_gap=max_child_gap)
    records, warnings = _validated_runs(child_runs, parent_node)
    boundaries = []
    blocks = [_summarize_block(group, children, parent_node, index)
              for index, group in enumerate(_groups(records, config, boundaries.append), 1)]
    return {
        "parent_node": parent_node, "children": children, "blocks": blocks, "boundaries": boundaries,
        "input_records": len(records), "warnings": warnings, "coordinate_convention": "zero-based, half-open",
        "parameters": {"block_gap_policy": block_gap_policy, "max_merge_gap": max_merge_gap,
                       "max_child_gap": max_child_gap},
    }
