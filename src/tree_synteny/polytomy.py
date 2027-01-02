"""Joint reconciliation of saved child mappings at one unresolved node."""

from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections import defaultdict
from collections.abc import Mapping, Sequence
from dataclasses import asdict, dataclass
from heapq import heappop, heappush
from itertools import accumulate, chain, groupby, pairwise
from math import inf
from operator import attrgetter

from .io import parent_overlap_warning, validate_parent_runs
from .models import ParentMappedRun
from .projection import (
    analyze_projections,
    clip_issues,
    index_issues,
    source_occurrence,
    union_intervals,
)
from .reconcile import ReconcileConfig
from .reconcile_spill import SortedRuns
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


def _projection_evidence(records, config, *, segment_prefix=""):
    if len(records) == 1:
        run = records[0]
        if (run.status == "unique" and not run.hypothesis_id
                and run.inherited_barrier_status in {"", "unique"}
                and run.current_edge_barrier_status in {"", "unique"}):
            # A single certain component forms the first segment and has no
            # competing geometry within its source occurrence.
            yield _Evidence(run, run.parent_start, run.parent_end, segment_prefix + "SEG00000001", ())
            return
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
            segment = segment_prefix + matches[0] if matches[0] else ""
            yield _Evidence(run, start, end, segment, tuple(sorted(reasons)))


def _make_atom(chrom, start, end, items):
    blocks, tracks, conflicts = {}, {}, defaultdict(set)
    for item in items:
        run = item.run
        child = run.child_node
        if item.reasons:
            if item.reasons != ("unaligned",):
                conflicts[child].update(reason for reason in item.reasons if reason != "unaligned")
            continue
        if blocks.setdefault(child, run.child_block_id) != run.child_block_id:
            conflicts[child].add("competing_child_blocks")
        key = child, run.species
        if tracks.setdefault(key, item.segment) != item.segment:
            conflicts[child].add("competing_child_occurrences")
    blocked = {child: tuple(sorted(reasons)) for child, reasons in conflicts.items() if reasons}
    if blocked:
        for child in blocked:
            blocks.pop(child, None)
        tracks = {key: segment for key, segment in tracks.items() if key[0] not in blocked}
    # The block writer orders the distinct components after merging their spans.
    return _Atom(chrom, start, end, tuple(items), blocks, tracks, blocked)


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


def _sorted_atoms(observations):
    """Sweep by clipped parent start while retaining only the active evidence."""
    for chrom, items in groupby(observations, key=lambda item: item.run.parent_chrom):
        active, ends = {}, []
        serial = 0
        start = 0
        for position, arrivals in chain(groupby(items, key=attrgetter("start")), ((inf, ()),)):
            while ends and ends[0][0] <= position:
                stop = ends[0][0]
                if start < stop:
                    yield _make_atom(chrom, start, stop, active.values())
                while ends and ends[0][0] == stop:
                    _, index = heappop(ends)
                    del active[index]
                start = stop
            if active and start < position:
                yield _make_atom(chrom, start, position, active.values())
            for item in arrivals:
                active[serial] = item
                heappush(ends, (item.end, serial))
                serial += 1
            start = position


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


def _split_reason(previous, current, block_history, track_history):
    """Return the compact checkpoint's rejection reason without building an audit row."""
    if previous.conflicts or current.conflicts:
        return "conflicting_evidence"
    for child, block in current.blocks.items():
        if block_history.get(child, block) != block:
            return "conflicting_evidence"
    continues = False
    for track, segment in current.tracks.items():
        if track_history.get(track, segment) != segment:
            return "conflicting_evidence"
        if previous.tracks.get(track) == segment:
            continues = True
    return None if continues else "no_continuing_projection"


def _block_components(group):
    evidence_by_component = defaultdict(list)
    for atom in group:
        start, end = atom.start, atom.end
        for item in atom.evidence:
            run = item.run
            conflicts = atom.conflicts.get(run.child_node, ())
            reasons = item.reasons or conflicts
            if item.reasons and conflicts and item.reasons != conflicts:
                reasons = tuple(sorted(set(item.reasons).union(conflicts)))
            intervals = evidence_by_component[run, reasons]
            # Atoms are nonoverlapping and arrive in coordinate order.
            if intervals and start <= intervals[-1][1]:
                intervals[-1] = (intervals[-1][0], end)
            else:
                intervals.append((start, end))
    for (run, reasons), intervals in sorted(evidence_by_component.items(), key=lambda cell: (
        cell[0][0].record_id, cell[0][1],
    )):
        for start, end in intervals:
            child_start, child_end = project_interval(
                start, end, run.parent_start, run.parent_end, run.start, run.strand,
            )
            yield run, reasons, start, end, child_start, child_end


def _summarize_block(group, children, parent_node, index):
    conflicts = defaultdict(set)
    for atom in group:
        for child, reasons in atom.conflicts.items():
            conflicts[child].update(reasons)
    covered_by_child = defaultdict(list)
    components = []
    for run, reasons, start, end, child_start, child_end in _block_components(group):
        if not reasons:
            covered_by_child[run.child_node].append((start, end))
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


def _groups(records, config, boundary, *, summarize=False):
    yield from _group_atoms(_atoms(_projection_evidence(records, config)), boundary, summarize=summarize)


def _group_atoms(atoms, boundary, *, summarize=False):
    group = []
    block_history, track_history = {}, {}
    for current in atoms:
        can_join = False
        if group and group[-1].chrom == current.chrom:
            if summarize:
                reason = _split_reason(group[-1], current, block_history, track_history)
                can_join = reason is None
                if reason is not None:
                    boundary(reason)
            else:
                decision = _join(group[-1], current, block_history, track_history)
                can_join = decision["decision"] == "join"
                boundary(decision)
        if group and not can_join:
            yield group
            group = []
            block_history.clear()
            track_history.clear()
        group.append(current)
        block_history.update(current.blocks)
        track_history.update(current.tracks)
    if group:
        yield group


def _source_key(run):
    return source_occurrence(run), run.record_id


def _parent_key(item):
    run = item.run
    return run.parent_chrom, item.start, run.child_node, run.parent_end, run.copy_id, run.record_id


def _note_overlaps(evidence, warnings):
    previous = {}
    for item in evidence:
        run = item.run
        # The first clipped piece starts where the original run does. These
        # pieces preserve the per-child order used by validate_parent_runs.
        if item.start == run.parent_start:
            before = previous.get(run.child_node)
            if before is not None and (warning := parent_overlap_warning(before, run)):
                warnings.add((run.child_node, warning))
            previous[run.child_node] = run
        yield item


def _spilled_groups(child_runs, parent_node, config, boundary, scratch, *, summarize=False):
    origins = SortedRuns(scratch / "origins", _source_key)
    for child, records in sorted(child_runs.items()):
        count = 0
        for run in records:
            if run.child_node != child or run.species != child or run.parent_node != parent_node:
                raise ValueError(f"invalid workflow edge record for {child!r} to {parent_node!r}")
            origins.add(run)
            count += 1
        log_memory_phase("reconciliation", f"{parent_node}: staged {count:,} runs from {child}")

    evidence = SortedRuns(scratch / "parent", _parent_key)
    count = 0
    for index, (origin, records) in enumerate(groupby(origins.rows(), key=source_occurrence)):
        # The sort keeps the entire original occurrence together, including
        # placements on other parent sequences and unresolved copy tracks.
        runs = list(records)
        if any(a.record_id == b.record_id for a, b in pairwise(runs)):
            raise ValueError(f"child {origin[0]!r}: duplicate record identities")
        for item in _projection_evidence(runs, config, segment_prefix=f"{index}:"):
            evidence.add(item)
            count += 1
    log_memory_phase("reconciliation", f"{parent_node}: staged {count:,} clipped mapping components")

    warnings = SortedRuns(scratch / "warnings", None)
    observations = _note_overlaps(evidence.rows(), warnings)
    groups = _group_atoms(_sorted_atoms(observations), boundary, summarize=summarize)
    return groups, (warning for (_, warning), _ in groupby(warnings.rows()))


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
