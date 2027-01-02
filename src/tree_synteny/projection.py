"""Source-ordered projection segments and exact conflicts for block-aware reconciliation."""

from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections import defaultdict
from dataclasses import dataclass
from itertools import accumulate, groupby, pairwise
from operator import attrgetter

from .refined_lineage import original_block_ids
from .utils import project_interval


@dataclass(frozen=True, slots=True, order=True)
class Geometry:
    child_chrom: str
    start: int
    end: int
    parent_chrom: str
    parent_start: int
    parent_end: int
    strand: str
    copy_id: str

    @property
    def diagonal(self):
        offset = self.parent_start - (self.start if self.strand == "+" else -self.end)
        return self.child_chrom, self.parent_chrom, self.strand, offset

    @property
    def direction(self):
        return self.parent_chrom, self.strand

    @property
    def ordered_parent(self):
        return ((self.parent_start, self.parent_end) if self.strand == "+"
                else (-self.parent_end, -self.parent_start))

    def image(self, start, end):
        return project_interval(start, end, self.start, self.end, self.parent_start, self.strand)


@dataclass(frozen=True, slots=True, order=True)
class ProjectionIssue:
    child_node: str
    source_block_id: str
    child_occurrence_id: str
    copy_id: str
    species: str
    parent_chrom: str
    start: int
    end: int
    kind: str

    @property
    def source(self):
        return self.child_node, self.source_block_id, self.child_occurrence_id, self.copy_id, self.species


@dataclass(frozen=True, slots=True, order=True)
class ProjectionSegment:
    segment_id: str
    child_node: str
    child_block_id: str
    source_block_id: str
    child_occurrence_id: str
    copy_id: str
    species: str
    child_chrom: str
    child_start: int
    child_end: int
    parent_chrom: str
    start: int
    end: int
    strand: str
    hypothesis_id: str


def source_occurrence(run):
    return (run.child_node, run.source_block_id or run.child_block_id,
            run.child_occurrence_id, getattr(run, "species", run.child_node))


def source_identity(run):
    node, block, occurrence, species = source_occurrence(run)
    return node, block, occurrence, run.copy_id, species


def _structural_copy(run):
    return run.copy_id or run.projection_copy_id


def _run_diagonal(run):
    offset = run.parent_start - (run.start if run.strand == "+" else -run.end)
    return run.chrom, run.parent_chrom, run.strand, offset


def _canonical_geometry(runs, copy_id):
    diagonals = defaultdict(list)
    for run in runs:
        diagonals[_run_diagonal(run)].append((run.start, run.end))
    result = []
    for (child_chrom, parent_chrom, strand, offset), intervals in diagonals.items():
        for lo, hi in union_intervals(intervals):
            p0, p1 = ((lo + offset, hi + offset) if strand == "+" else (offset - hi, offset - lo))
            result.append(Geometry(child_chrom, lo, hi, parent_chrom, p0, p1, strand, copy_id))
    return sorted(result)


def union_intervals(intervals):
    merged = []
    for lo, hi in sorted(intervals):
        if merged and lo <= merged[-1][1]:
            merged[-1] = merged[-1][0], max(hi, merged[-1][1])
        else:
            merged.append((lo, hi))
    return merged


class RefinedPieces:
    """Index the sorted half-open partition of each original block."""

    def __init__(self, pieces, lineage):
        self._tracks = defaultdict(list)
        for piece, original in zip(pieces, original_block_ids(lineage), strict=True):
            self._tracks[original, piece.chrom].append(piece)

    def overlaps(self, block_id, chrom, start, end):
        if end <= start:
            return
        track = self._tracks.get((block_id, chrom), ())
        first = bisect_right(track, start, key=_piece_end)
        for i in range(first, len(track)):
            piece = track[i]
            if piece.start >= end:
                break
            yield piece


_piece_end = attrgetter("end")


def _overlapping_pairs(geometry, chromosome, start, end):
    active_by_copy = defaultdict(list)
    previous_chrom = None
    for current in sorted(geometry, key=attrgetter(chromosome, start, end)):
        chrom, lo, hi = (getattr(current, name) for name in (chromosome, start, end))
        if chrom != previous_chrom:
            active_by_copy.clear()
        compatible = ((active_by_copy[current.copy_id], active_by_copy[""])
                      if current.copy_id else active_by_copy.values())
        for track in compatible:
            track[:] = [other for other in track if getattr(other, end) > lo]
            for other in track:
                if other.diagonal != current.diagonal:
                    yield other, current, lo, min(hi, getattr(other, end))
        active_by_copy[current.copy_id].append(current)
        previous_chrom = chrom


def _reversed_order(geometry):
    """Find participants in disjoint order contradictions within one directional stretch."""
    by_end = sorted(geometry, key=attrgetter("end"))
    ends = [g.end for g in by_end]
    max_before = list(accumulate((g.ordered_parent[0] for g in by_end), max))
    starts = [g.start for g in geometry]
    min_after = list(reversed(list(accumulate(
        (g.ordered_parent[1] for g in reversed(geometry)), min,
    ))))
    for g in geometry:
        before = bisect_right(ends, g.start) - 1
        after = bisect_left(starts, g.end)
        lo, hi = g.ordered_parent
        if (before >= 0 and max_before[before] >= hi) or (after < len(starts) and min_after[after] <= lo):
            yield g


def _order_conflicts(track, geometry):
    """Detect reversals on the structural track and report their effective copies."""
    witnesses = defaultdict(list)
    for _, stretch in groupby(geometry, key=lambda g: (g.child_chrom, *g.direction)):
        for g in _reversed_order(list(stretch)):
            witnesses[g.diagonal].append((g.parent_start, g.parent_end))
    if not witnesses:
        return

    intervals = {key: union_intervals(spans) for key, spans in witnesses.items()}
    ends = {key: [end for _, end in spans] for key, spans in intervals.items()}
    for run in track:
        key = _run_diagonal(run)
        if key not in intervals:
            continue
        i = bisect_right(ends[key], run.parent_start)
        spans = intervals[key]
        while i < len(spans) and spans[i][0] < run.parent_end:
            lo, hi = spans[i]
            yield run.copy_id, run.parent_chrom, max(lo, run.parent_start), min(hi, run.parent_end)
            i += 1


def analyze_projections(records, config):
    """Process complete original occurrences before assigning rows to chromosome shards."""
    originals, placements = defaultdict(list), defaultdict(list)
    for run in records:
        identity = source_identity(run)
        originals[source_occurrence(run)].append(run)
        # Local barriers and status-derived hypotheses annotate the placement.
        # A known structural copy already distinguishes the track; hypotheses
        # distinguish placements whose copy correspondence remains unknown.
        copy = _structural_copy(run)
        structural_identity = (*identity[:3], copy, identity[4])
        hypothesis = "" if copy else run.hypothesis_id
        placements[structural_identity, run.child_block_id, run.chrom, hypothesis,
                   run.synteny_chain_id].append(run)

    conflicts = defaultdict(list)
    occupied = {}
    for node, block, occurrence, species in tuple(originals):
        runs = originals.pop((node, block, occurrence, species))
        by_copy = defaultdict(list)
        for run in runs:
            by_copy[run.copy_id].append(run)
        geometry_by_copy = {copy: _canonical_geometry(track, copy) for copy, track in by_copy.items()}
        geometry = sorted(g for track in geometry_by_copy.values() for g in track)
        identities = {copy: (node, block, occurrence, copy, species) for copy in by_copy}
        for copy in by_copy.keys() | {r.projection_copy_id for r in runs if r.projection_copy_id}:
            # Occupancy can interrupt a compatible track without assigning
            # the intervening observation to an established copy.
            compatible = sorted(geometry_by_copy.get(copy, []) + geometry_by_copy.get("", [])) if copy else geometry
            for chrom, intervals in groupby(compatible, key=attrgetter("child_chrom")):
                union = union_intervals((g.start, g.end) for g in intervals)
                occupied[(node, block, occurrence, copy, species), chrom] = (
                    [lo for lo, _ in union], [hi for _, hi in union],
                )
        structural_tracks = by_copy
        if any(r.projection_copy_id for r in by_copy.get("", ())):
            structural_tracks = defaultdict(list)
            for run in runs:
                structural_tracks[_structural_copy(run)].append(run)
        for copy, track in structural_tracks.items():
            structural_geometry = (geometry_by_copy[copy] if structural_tracks is by_copy
                                   else _canonical_geometry(track, copy))
            for effective_copy, chrom, lo, hi in _order_conflicts(track, structural_geometry):
                conflicts[identities[effective_copy], chrom, "order_reversal"].append((lo, hi))
        for first, second, lo, hi in _overlapping_pairs(geometry, "child_chrom", "start", "end"):
            for g in (first, second):
                conflicts[identities[g.copy_id], g.parent_chrom, "competing_placement"].append(g.image(lo, hi))
        for first, second, lo, hi in _overlapping_pairs(geometry, "parent_chrom", "parent_start", "parent_end"):
            for g in (first, second):
                conflicts[identities[g.copy_id], g.parent_chrom, "target_reuse"].append((lo, hi))

    segments = []
    bounded = config.block_gap_policy == "bounded"
    for key in sorted(placements):
        runs = placements.pop(key)
        identity, block_id, child_chrom, hypothesis, _ = key
        starts, ends = occupied[identity, child_chrom]
        geometry = _canonical_geometry(runs, identity[3])
        first = geometry[0]
        for previous, current in pairwise(geometry):
            parent_gap = current.ordered_parent[0] - previous.ordered_parent[1]
            child_gap = current.start - previous.end
            next_occupied = bisect_right(ends, previous.end)
            intervenes = child_gap > 0 and next_occupied < len(starts) and starts[next_occupied] < current.start
            if (
                previous.direction != current.direction
                or min(parent_gap, child_gap) < 0
                or intervenes
                or (bounded and (parent_gap > config.max_merge_gap or child_gap > config.max_child_gap))
            ):
                segments.append(_segment(len(segments), identity, block_id, hypothesis, first, previous))
                first = current
        segments.append(_segment(len(segments), identity, block_id, hypothesis, first, geometry[-1]))

    issues = tuple(sorted(
        ProjectionIssue(*identity, chrom, lo, hi, kind)
        for (identity, chrom, kind), intervals in conflicts.items()
        for lo, hi in union_intervals(intervals)
    ))
    return tuple(segments), issues


def _segment(index, identity, block_id, hypothesis, first, last):
    return ProjectionSegment(
        f"SEG{index + 1:08d}", identity[0], block_id, *identity[1:], first.child_chrom, first.start, last.end,
        first.parent_chrom, min(first.parent_start, last.parent_start),
        max(first.parent_end, last.parent_end), first.strand, hypothesis,
    )


def index_issues(issues):
    matches = defaultdict(list)
    for issue in issues:
        matches[issue.source, issue.parent_chrom].append(issue)
    return matches


def clip_issues(run, index):
    """Yield exact parent subintervals and their issue kinds."""
    issues = [issue for issue in index.get((source_identity(run), run.parent_chrom), ())
              if issue.start < run.parent_end and issue.end > run.parent_start]
    points = {run.parent_start, run.parent_end}
    for issue in issues:
        points.update((max(run.parent_start, issue.start), min(run.parent_end, issue.end)))
    for lo, hi in pairwise(sorted(points)):
        yield lo, hi, frozenset(issue.kind for issue in issues if issue.start < hi and issue.end > lo)


PLACEMENT_CONFLICTS = frozenset({"target_reuse", "competing_placement", "polytomy_conflict"})
