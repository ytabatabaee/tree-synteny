"""Spatial evidence below a block summary, shared by traversal and finalization."""

from __future__ import annotations

from array import array
from bisect import bisect_left, bisect_right
from dataclasses import replace

from .extract import _IntervalIndex
from .models import NodeBlock
from .projection import PLACEMENT_CONFLICTS, clip_issues, union_intervals
from .reconcile import CONFLICT_REASONS, summarize_local_evidence
from .utils import effective_status, project_interval


def family_eligible(piece):
    return (piece.classification not in CONFLICT_REASONS
            and piece.mapping_status not in {"ambiguous", "unaligned"})


class _EvidenceRanges:
    """Store a sorted, disjoint block partition without one Python object per row."""

    __slots__ = ("annotations", "codes", "ends", "key", "starts")

    def __init__(self, key, annotations):
        self.key = key
        self.annotations = annotations
        self.starts = array("Q")
        self.ends = array("Q")
        self.codes = array("I")

    def accepts(self, row):
        return row.end < 2**64 and (not self.ends or self.ends[-1] <= row.start)

    def append(self, row, code):
        self.starts.append(row.start)
        self.ends.append(row.end)
        self.codes.append(code)

    def rows(self, first, stop):
        block, chrom = self.key
        for index in range(first, stop):
            node, classification, status = self.annotations[self.codes[index]]
            yield NodeBlock(block, node, chrom, self.starts[index], self.ends[index], classification, status)

    def query(self, start, end):
        first = bisect_right(self.ends, start)
        stop = bisect_left(self.starts, end)
        return self.rows(first, stop)


class LocalEvidence:
    def __init__(self, rows=()):
        indices = {}
        annotation_ids = {}
        annotations = []
        for row in rows:
            key = row.block_id, row.chrom
            track = indices.get(key)
            if track is None:
                track = indices[key] = _EvidenceRanges(key, annotations)
            if isinstance(track, list):
                track.append(row)
                continue
            if not track.accepts(row):
                # Older or supplied evidence can be overlapping, unordered or outside 64-bit coordinates.
                indices[key] = [*track.rows(0, len(track.starts)), row]
                continue
            annotation = row.node, row.classification, row.mapping_status
            code = annotation_ids.get(annotation)
            if code is None:
                code = annotation_ids[annotation] = len(annotations)
                annotations.append(annotation)
            track.append(row, code)
        for key, track in indices.items():
            if isinstance(track, list):
                indices[key] = _IntervalIndex(track)
        self.indices = indices

    def overlaps(self, block, start, end):
        index = self.indices.get((block.block_id, block.chrom))
        return list(index.query(start, end)) if index else ()

    def summarize(self, block, start, end):
        rows = self.overlaps(block, start, end)
        return summarize_local_evidence(rows) if rows else (block.classification, block.mapping_status)

    def eligibility_cuts(self, blocks):
        for block in blocks:
            rows = self.overlaps(block, block.start, block.end)
            conflicts = [(row.start, row.end) for row in rows if not family_eligible(row)]
            if not family_eligible(block):
                pending = block.start
                for lo, hi in union_intervals((row.start, row.end) for row in rows):
                    if pending < lo:
                        conflicts.append((pending, lo))
                    pending = hi
                if pending < block.end:
                    conflicts.append((pending, block.end))
            conflicts = union_intervals(conflicts)
            for lo, hi in conflicts:
                yield block.block_id, block.chrom, lo
                yield block.block_id, block.chrom, hi

    def inherit(self, run, block):
        """Use saved intervals to localize status; uncovered source stays conservative."""
        start, end = run.child_start, run.child_end
        windows = []

        def add(lo, hi, status):
            if lo == hi:
                return
            if status not in {"ambiguous", "duplicated", "unaligned"}:
                status = "unique"
            if windows and windows[-1][2] == status:
                windows[-1] = windows[-1][0], hi, status
            else:
                windows.append((lo, hi, status))

        pending = start
        for row in self.overlaps(block, start, end):
            lo, hi = max(start, row.start), min(end, row.end)
            add(pending, lo, block.mapping_status)
            add(lo, hi, row.mapping_status)
            pending = hi
        add(pending, end, block.mapping_status)
        for lo, hi, inherited in windows:
            p0, p1 = project_interval(lo, hi, start, end, run.parent_start, run.strand)
            barrier = effective_status(inherited, run.inherited_barrier_status)
            reason = run.inherited_barrier_reason
            if barrier != "unique" and barrier != run.inherited_barrier_status:
                reason = f"child evidence: {block.block_id}"
            yield replace(
                run, child_start=lo, child_end=hi, parent_start=p0, parent_end=p1,
                inherited_barrier_status="" if barrier == "unique" else barrier,
                inherited_barrier_reason=reason,
                fragment_id=(run.fragment_id if (lo, hi) == (start, end) else
                             f"{run.fragment_id}:{lo}-{hi}"),
            )


def apply_placement_conflicts(runs, issue_index):
    """Clip exact edge evidence for closure and family export, retaining its provenance."""
    if not issue_index:
        yield from runs
        return
    for run in runs:
        for lo, hi, issues in clip_issues(run, issue_index):
            conflicts = issues & PLACEMENT_CONFLICTS
            if (lo, hi) == (run.parent_start, run.parent_end) and not conflicts:
                yield run
                continue
            c0, c1 = project_interval(lo, hi, run.parent_start, run.parent_end, run.child_start, run.strand)
            updates = {}
            if conflicts:
                updates = {
                    "current_edge_barrier_status": "ambiguous",
                    "current_edge_barrier_reason": ",".join(filter(None, (
                        run.current_edge_barrier_reason, *sorted(conflicts),
                    ))),
                }
            if (c0, c1) != (run.child_start, run.child_end):
                updates["fragment_id"] = f"{run.fragment_id}:{c0}-{c1}"
            yield replace(run, child_start=c0, child_end=c1, parent_start=lo, parent_end=hi, **updates)
