"""Deterministic reconciliation of two child block systems at one parent node."""

from __future__ import annotations

import time
from collections import Counter, defaultdict
from collections.abc import Iterable
from dataclasses import dataclass
from hashlib import sha256
from itertools import chain, groupby, pairwise

from .models import NodeBlock, ParentMappedRun
from .projection import (
    PLACEMENT_CONFLICTS,
    ProjectionIssue,
    ProjectionSegment,
    analyze_projections,
    clip_issues,
    index_issues,
    source_identity,
)
from .utils import accepted_mapping, effective_status, log_memory_phase, unresolved_mapping

CLASSIFICATIONS = (
    "shared_consistent",
    "left_only",
    "right_only",
    "orientation_conflict",
    "order_conflict",
    "duplication_conflict",
    "ambiguous",
    "unaligned",
    "complex",
)

COPY_ID_SCOPES = ("local", "global")
BLOCK_GAP_POLICIES = ("inherited", "bounded")
BLOCK_AWARE_SEMANTICS = "structural-projection-segments-v6"
CONFLICT_REASONS = {
    "orientation_conflict": "unresolved_orientation_conflict",
    "order_conflict": "unresolved_order_conflict",
    "duplication_conflict": "unresolved_duplication_conflict",
    "ambiguous": "ambiguous_evidence",
    "unaligned": "unaligned_evidence",
    "complex": "complex_conflict",
}


_CONFLICT_EXPLANATIONS = {
    "orientation_conflict": "child support has incompatible parent-relative orientations",
    "order_conflict": "a child occurrence is non-collinear, non-monotonic, or changes chromosome",
    "duplication_conflict": "candidate copies cannot be paired uniquely by copy identity",
    "ambiguous": "input mapping is explicitly ambiguous",
    "unaligned": "one or both sides have explicit unaligned evidence or no usable mapping",
    "complex": "multiple conflict conditions occur in the same atomic interval",
}

class BarrierInvariantError(ValueError):
    """A reconciled group lost an evidence or topology barrier."""


def _ids(records: Iterable[ParentMappedRun], attribute: str) -> str:
    return ",".join(sorted({getattr(record, attribute) for record in records}))


@dataclass(frozen=True, slots=True)
class ReconcileConfig:
    min_block_length: int = 50
    boundary_tolerance: int = 1
    max_merge_gap: int = 0
    guide_tree_id: str | None = None
    copy_id_scope: str = "local"
    preserve_atomic_boundaries: bool = False
    segment_chaining: bool = False
    max_child_gap: int = 0
    gap_tolerant: bool = False
    anchor_chaining: bool = False
    block_aware: bool = False
    block_gap_policy: str = "inherited"

    def __post_init__(self) -> None:
        if self.min_block_length < 1:
            raise ValueError("min_block_length must be at least 1")
        if self.boundary_tolerance < 0:
            raise ValueError("boundary_tolerance must be non-negative")
        if self.max_merge_gap < 0:
            raise ValueError("max_merge_gap must be non-negative")
        if self.max_child_gap < 0:
            raise ValueError("max_child_gap must be non-negative")
        if self.copy_id_scope not in COPY_ID_SCOPES:
            raise ValueError(f"copy_id_scope must be one of {list(COPY_ID_SCOPES)}")
        if self.block_gap_policy not in BLOCK_GAP_POLICIES:
            raise ValueError(f"block_gap_policy must be one of {list(BLOCK_GAP_POLICIES)}")
        if self.block_gap_policy == "bounded" and not self.block_aware:
            raise ValueError("bounded block gap policy requires block-aware reconciliation")


@dataclass(frozen=True, slots=True)
class AtomicInterval:
    atomic_interval_id: str
    parent_node: str
    parent_chrom: str
    parent_start: int
    parent_end: int
    left_record_ids: str
    right_record_ids: str
    left_block_ids: str
    right_block_ids: str
    classification: str
    left_orientations: str
    right_orientations: str
    left_copies: str
    right_copies: str
    disposition: str
    merge_reason: str
    final_parent_block_id: str


@dataclass(frozen=True, slots=True)
class ParentBlock:
    block_id: str
    parent_node: str
    parent_chrom: str
    parent_start: int
    parent_end: int
    classification: str
    left_block_ids: str
    right_block_ids: str
    species_count: int
    occurrence_count: int
    copy_count: int
    mapping_quality: str
    atomic_interval_count: int


@dataclass(frozen=True, slots=True)
class ParentGap:
    block_id: str
    parent_node: str
    parent_chrom: str
    parent_start: int
    parent_end: int


@dataclass(frozen=True, slots=True)
class ReconciledOccurrence:
    block_id: str
    occurrence_id: str
    species: str
    chrom: str
    start: int
    end: int
    strand: str
    copy_id: str
    status: str
    ancestor: str
    anc_chrom: str
    anc_start: int
    anc_end: int
    coverage: str
    source_anchor_id: str
    child_side: str
    child_node: str
    child_block_id: str
    child_occurrence_id: str
    source_block_id: str = ""


@dataclass(frozen=True, slots=True)
class ProvenanceRecord:
    parent_block_id: str
    child_side: str
    child_node: str
    child_block_id: str
    child_occurrence_id: str
    source_anchor_id: str
    relationship: str


@dataclass(frozen=True, slots=True)
class ConflictRecord:
    parent_node: str
    parent_chrom: str
    parent_start: int
    parent_end: int
    conflict_type: str
    left_block_ids: str
    right_block_ids: str
    left_copies: str
    right_copies: str
    explanation: str
    resolution: str


@dataclass(frozen=True, slots=True)
class MergeDecision:
    parent_node: str
    parent_chrom: str
    left_start: int
    left_end: int
    right_start: int
    right_end: int
    can_merge: bool
    accepted_reason: str
    rejection_reasons: tuple[str, ...]
    parent_gap: int
    left_child_gaps: str
    right_child_gaps: str


@dataclass(frozen=True, slots=True)
class ReconcileResult:
    blocks: tuple[ParentBlock, ...]
    occurrences: tuple[ReconciledOccurrence, ...]
    atomic_intervals: tuple[AtomicInterval, ...]
    provenance: tuple[ProvenanceRecord, ...]
    conflicts: tuple[ConflictRecord, ...]
    input_records: int
    splits: int
    merges: int
    warnings: tuple[str, ...]
    merge_decisions: tuple[MergeDecision, ...] = ()
    statistics: dict[str, object] | None = None
    final_blocks: tuple[ParentBlock, ...] = ()
    parent_gaps: tuple[ParentGap, ...] = ()
    projection_segments: tuple[ProjectionSegment, ...] = ()
    projection_issues: tuple[ProjectionIssue, ...] = ()
    local_evidence: tuple[NodeBlock, ...] = ()

    @property
    def conflict_count(self):
        if self.conflicts or not self.statistics:
            return len(self.conflicts)
        counts = self.statistics.get("classification_counts", {})
        return sum(counts.get(name, 0) for name in _CONFLICT_EXPLANATIONS)


@dataclass(slots=True)
class _Atom:
    chrom: str
    start: int
    end: int
    left: tuple[ParentMappedRun, ...]
    right: tuple[ParentMappedRun, ...]
    classification: str
    retained: bool
    block_id: str = ""
    topology: frozenset = frozenset()
    projection_issues: frozenset[str] = frozenset()


@dataclass(frozen=True, slots=True)
class _ProjectedPiece:
    record: ParentMappedRun
    parent_start: int
    parent_end: int
    start: int
    end: int


@dataclass(frozen=True, slots=True)
class _TrackSummary:
    occurrence_keys: frozenset[tuple[str, str, str, str, str]]
    copy_ids_by_species: dict[str, frozenset[str]]
    duplicated_species: frozenset[str]
    repeated_copy_species: frozenset[str]


def _record_sort_key(record: ParentMappedRun) -> tuple[object, ...]:
    return (
        record.parent_start,
        record.parent_end,
        record.child_node,
        record.child_block_id,
        record.child_occurrence_id,
        record.species,
        record.chrom,
        record.start,
        record.end,
        record.copy_id,
        record.source_anchor_id,
        record.source_block_id,
        record.fragment_id,
    )


def _project_run_to_parent_block(
    record: ParentMappedRun, block_start: int, block_end: int
) -> _ProjectedPiece:
    overlap_start = max(record.parent_start, block_start)
    overlap_end = min(record.parent_end, block_end)
    if overlap_end <= overlap_start:
        raise ValueError("cannot project an empty parent intersection")

    if record.strand == "+":
        child_start = record.start + (overlap_start - record.parent_start)
        child_end = record.start + (overlap_end - record.parent_start)
    else:
        child_start = record.end - (overlap_end - record.parent_start)
        child_end = record.end - (overlap_start - record.parent_start)

    if child_end - child_start != overlap_end - overlap_start:
        raise ValueError("projected child interval length does not match parent overlap")
    return _ProjectedPiece(record, overlap_start, overlap_end, child_start, child_end)


def _source_track(run: ParentMappedRun) -> tuple[str, ...]:
    return run.child_node, run.child_block_id, run.child_occurrence_id, run.copy_id


def _order_conflicts(runs: Iterable[ParentMappedRun]) -> set[tuple[str, ...]]:
    """Legacy whole-track conflicts for atomic reconciliation."""
    grouped: dict[tuple[str, ...], list[ParentMappedRun]] = defaultdict(list)
    for run in runs:
        grouped[_source_track(run)].append(run)
    conflicts: set[tuple[str, ...]] = set()
    for key, group in grouped.items():
        ordered = sorted(group, key=lambda r: (r.parent_chrom, r.parent_start, r.parent_end))
        if len({run.parent_chrom for run in ordered}) > 1 or len({run.chrom for run in ordered}) > 1:
            conflicts.add(key)
            continue
        for previous, current in pairwise(ordered):
            same_interval = (
                previous.parent_start == current.parent_start
                and previous.parent_end == current.parent_end
                and previous.start == current.start
                and previous.end == current.end
            )
            if same_interval:
                continue
            monotonic = (
                previous.end <= current.start
                if previous.strand == current.strand == "+"
                else current.end <= previous.start
                if previous.strand == current.strand == "-"
                else False
            )
            if not monotonic:
                conflicts.add(key)
                break
    return conflicts


def _summarize_tracks(records: tuple[ParentMappedRun, ...], block_aware: bool) -> _TrackSummary:
    """Summarize records by biological occurrence track.

    Rows sharing child node, species, child block, child occurrence, and copy ID
    are fragments or source anchors for one occurrence. Rows with different
    occurrence identities within one species are separate candidate copies.
    """
    occurrence_keys = set()
    copy_ids_by_species: dict[str, set[str]] = defaultdict(set)
    species_copy_to_occurrences: dict[
        tuple[str, str], set[tuple[str, str, str, str, str]]
    ] = defaultdict(set)
    duplicated_species: set[str] = set()
    for record in records:
        key = (
            record.child_node,
            record.species,
            (record.source_block_id or record.child_block_id) if block_aware else record.child_block_id,
            record.child_occurrence_id,
            record.copy_id,
        )
        occurrence_keys.add(key)
        copy_ids_by_species[record.species].add(record.copy_id)
        species_copy_to_occurrences[(record.species, record.copy_id)].add(key)
        if record.status == "duplicated":
            duplicated_species.add(record.species)
    repeated_copy_species = {
        species
        for (species, _copy_id), keys in species_copy_to_occurrences.items()
        if len(keys) > 1
    }
    return _TrackSummary(
        frozenset(occurrence_keys),
        {species: frozenset(copy_ids) for species, copy_ids in copy_ids_by_species.items()},
        frozenset(duplicated_species),
        frozenset(repeated_copy_species),
    )


def _has_species_level_duplication(summary: _TrackSummary) -> bool:
    occurrence_counts: dict[str, int] = defaultdict(int)
    for _child_node, species, _block_id, _occurrence_id, _copy_id in summary.occurrence_keys:
        occurrence_counts[species] += 1
    return any(count > 1 for count in occurrence_counts.values()) or bool(
        summary.duplicated_species or summary.repeated_copy_species
    )


def _global_copy_ids_resolve(
    left_summary: _TrackSummary,
    right_summary: _TrackSummary,
) -> bool:
    if left_summary.repeated_copy_species or right_summary.repeated_copy_species:
        return False
    for summary in (left_summary, right_summary):
        if any(len(summary.copy_ids_by_species[species]) < 2 for species in summary.duplicated_species):
            return False
    left_copies = set().union(*left_summary.copy_ids_by_species.values())
    right_copies = set().union(*right_summary.copy_ids_by_species.values())
    if not left_copies or not right_copies:
        return False
    return left_copies == right_copies


def _biological_track_count(occurrences: Iterable[ReconciledOccurrence]) -> int:
    return len(
        {
            (
                occurrence.child_side,
                occurrence.child_node,
                occurrence.species,
                occurrence.source_block_id or occurrence.child_block_id,
                occurrence.child_occurrence_id,
                occurrence.copy_id,
            )
            for occurrence in occurrences
            if occurrence.copy_id
        }
    )


def _evidence_status(record: ParentMappedRun, block_aware: bool) -> str:
    if block_aware and record.status != "unaligned":
        return effective_status(record.status, record.inherited_barrier_status,
                                record.current_edge_barrier_status)
    return record.status


def _has_inherited_duplication(records: Iterable[ParentMappedRun], block_aware: bool) -> bool:
    return any(
        _evidence_status(record, block_aware) == "duplicated"
        and (record.inherited_barrier_status == "duplicated" or record.synteny_chain_id)
        for record in records
    )


def _classify(
    left: tuple[ParentMappedRun, ...],
    right: tuple[ParentMappedRun, ...],
    order_conflicts: set[tuple[str, ...]],
    config: ReconcileConfig,
    issues: frozenset[str] = frozenset(),
) -> str:
    all_records = left + right
    statuses = {record: _evidence_status(record, config.block_aware) for record in all_records}
    usable_left = tuple(record for record in left if statuses[record] in {"unique", "duplicated"})
    usable_right = tuple(record for record in right if statuses[record] in {"unique", "duplicated"})

    ambiguous = "ambiguous" in statuses.values() or "competing_placement" in issues
    unaligned = "unaligned" in statuses.values()
    has_usable = bool(usable_left or usable_right)
    if not usable_left and not usable_right:
        if ambiguous and unaligned:
            return "complex"
        if ambiguous:
            return "ambiguous"
        return "unaligned"
    if has_usable and (ambiguous or unaligned):
        return "complex"
    if _has_inherited_duplication(all_records, config.block_aware):
        return "duplication_conflict"
    if not config.block_aware:
        if not usable_right:
            return "left_only"
        if not usable_left:
            return "right_only"

    conflict_types: list[str] = []
    left_orientations = {record.strand for record in usable_left}
    right_orientations = {record.strand for record in usable_right}
    # A constant opposite orientation between the two child tracks is a valid
    # relative arrangement.  A conflict is an orientation transition within
    # one continuing track (or mixed orientation evidence in one atom).
    if len(left_orientations) > 1 or len(right_orientations) > 1:
        conflict_types.append("orientation_conflict")
    if any(
        _source_track(record) in order_conflicts
        for record in usable_left + usable_right
    ) or issues & {"order_reversal", "target_reuse"}:
        conflict_types.append("order_conflict")

    left_summary = _summarize_tracks(usable_left, config.block_aware)
    right_summary = _summarize_tracks(usable_right, config.block_aware)
    has_candidates = _has_species_level_duplication(left_summary) or _has_species_level_duplication(
        right_summary
    )
    if config.block_aware and config.copy_id_scope == "global" and usable_left and usable_right:
        left_copies = {record.copy_id for record in usable_left if record.copy_id}
        right_copies = {record.copy_id for record in usable_right if record.copy_id}
        if left_copies and right_copies and left_copies != right_copies:
            conflict_types.append("duplication_conflict")
    if has_candidates and "duplication_conflict" not in conflict_types:
        copies_resolve = config.copy_id_scope == "global" and _global_copy_ids_resolve(
            left_summary, right_summary
        )
        if not copies_resolve:
            conflict_types.append("duplication_conflict")

    if len(conflict_types) > 1:
        return "complex"
    if conflict_types:
        return conflict_types[0]
    if not usable_right:
        return "left_only"
    if not usable_left:
        return "right_only"
    return "shared_consistent"


def _sweep_chromosome(
    chrom: str,
    left: list[ParentMappedRun],
    right: list[ParentMappedRun],
    config: ReconcileConfig,
    order_conflicts: set[tuple[str, ...]],
    segments=(),
    issues=(),
) -> list[_Atom]:
    starts: dict[int, list[tuple[str, ParentMappedRun]]] = defaultdict(list)
    ends: dict[int, list[tuple[str, ParentMappedRun]]] = defaultdict(list)
    for side, records in (("left", left), ("right", right)):
        for record in records:
            event = (side, record)
            starts[record.parent_start].append(event)
            ends[record.parent_end].append(event)
    boundaries = starts.keys() | ends.keys()
    span_starts, span_ends = defaultdict(list), defaultdict(list)
    for segment in segments:
        span_starts[segment.start].append(segment.segment_id)
        span_ends[segment.end].append(segment.segment_id)
    issue_starts, issue_ends = defaultdict(list), defaultdict(list)
    for issue in issues:
        boundaries.update((issue.start, issue.end))
        issue_starts[issue.start].append(issue)
        issue_ends[issue.end].append(issue)
    topology = set()
    empty = frozenset()
    topology_snapshot = empty
    active_issues = set()
    active: dict[str, dict[tuple[str, ...], ParentMappedRun]] = {
        "left": {},
        "right": {},
    }
    atoms: list[_Atom] = []
    points = sorted(boundaries)
    del boundaries
    for start, end in pairwise(points):
        leaving, entering = span_ends.pop(start, ()), span_starts.pop(start, ())
        if leaving or entering:
            topology.difference_update(leaving)
            topology.update(entering)
            topology_snapshot = frozenset(topology) if topology else empty
        active_issues.difference_update(issue_ends.pop(start, ()))
        active_issues.update(issue_starts.pop(start, ()))
        for side, record in ends.pop(start, ()):
            active[side].pop(record.record_id, None)
        for side, record in starts.pop(start, ()):
            active[side][record.record_id] = record
        left_active = tuple(sorted(active["left"].values(), key=_record_sort_key))
        right_active = tuple(sorted(active["right"].values(), key=_record_sort_key))
        if not left_active and not right_active:
            continue
        local_issues = empty
        if active_issues:
            sources = {source_identity(run) for run in left_active + right_active}
            local_issues = frozenset(issue.kind for issue in active_issues if issue.source in sources)
        classification = _classify(left_active, right_active, order_conflicts, config, local_issues)
        atoms.append(
            _Atom(
                chrom,
                start,
                end,
                left_active,
                right_active,
                classification,
                config.block_aware or end - start >= config.min_block_length,
                topology=topology_snapshot,
                projection_issues=local_issues,
            )
        )
    return atoms


def _membership(atom: _Atom) -> tuple[object, ...]:
    def signature(records: tuple[ParentMappedRun, ...]) -> tuple[tuple[str, ...], ...]:
        return tuple(
            sorted(
                (
                    record.child_node,
                    record.child_block_id,
                    record.child_occurrence_id,
                    record.species,
                    record.chrom,
                    record.strand,
                    record.copy_id,
                    record.status,
                )
                for record in records
            )
        )

    return atom.classification, signature(atom.left), signature(atom.right)


def merge_decision(
    previous: _Atom,
    current: _Atom,
    config: ReconcileConfig,
    parent_node: str = "",
    intervening_filtered: bool = False,
) -> MergeDecision:
    gap = current.start - previous.end
    if config.block_aware:
        reasons = []
        if config.preserve_atomic_boundaries and not config.anchor_chaining:
            reasons.append("common_refinement_boundary")
        if previous.chrom != current.chrom:
            reasons.append("different_parent_chromosome")
        elif not previous.topology or previous.topology != current.topology:
            reasons.append("block_topology_change")
        if intervening_filtered:
            reasons.append("intervening_filtered_atom")
        return MergeDecision(
            parent_node, previous.chrom, previous.start, previous.end, current.start, current.end,
            not reasons, "collinear_block_membership" if not reasons else "", tuple(reasons), gap,
            _child_gap_text(previous, current, "left"), _child_gap_text(previous, current, "right"),
        )

    reasons: list[str] = []
    if config.preserve_atomic_boundaries and not config.anchor_chaining:
        reasons.append("common_refinement_boundary")
    for classification in (previous.classification, current.classification):
        reason = CONFLICT_REASONS.get(classification)
        if reason and reason not in reasons:
            reasons.append(reason)
    if ("ambiguous_evidence" not in reasons and
        any(record.hypothesis_id and record.status == "ambiguous"
            for record in previous.left + previous.right + current.left + current.right)):
        reasons.append("ambiguous_evidence")
    if any(record.status == "duplicated" and record.inherited_barrier_status == "duplicated"
           for record in previous.left + previous.right + current.left + current.right):
        reasons.append("inherited_duplication")
    if any(record.status == "duplicated" and record.synteny_chain_id
           for record in previous.left + previous.right + current.left + current.right):
        reasons.append("duplication_conflict")
    for side in ("left", "right"):
        before = previous.left if side == "left" else previous.right
        after = current.left if side == "left" else current.right
        chain_before = {r.synteny_chain_id for r in before if r.synteny_chain_id}
        chain_after = {r.synteny_chain_id for r in after if r.synteny_chain_id}
        if chain_before or chain_after:
            if chain_before != chain_after:
                reasons.append("synteny_chain_boundary")
            # Existing overlay chains are exact evidence components, not
            # inferred synteny chains; never bridge their internal gaps.
            elif gap != 0 or any(
                (first.end != second.start if first.strand == "+" else second.end != first.start)
                for first in before for second in after
                if first.synteny_chain_id == second.synteny_chain_id and first != second
            ):
                reasons.append("synteny_component_gap")
    if reasons:
        return MergeDecision(parent_node, previous.chrom, previous.start, previous.end, current.start, current.end,
                             False, "", tuple(reasons), gap, _child_gap_text(previous, current, "left"),
                             _child_gap_text(previous, current, "right"))
    if previous.chrom != current.chrom:
        reasons.append("different_parent_chromosome")
    if gap > config.max_merge_gap:
        reasons.append("parent_gap_exceeds_threshold")
    if intervening_filtered:
        reasons.append("intervening_filtered_atom")
    if reasons:
        return MergeDecision(parent_node, previous.chrom, previous.start, previous.end, current.start, current.end,
                             False, "", tuple(reasons), gap, _child_gap_text(previous, current, "left"), _child_gap_text(previous, current, "right"))

    def side_is_collinear(
        before: tuple[ParentMappedRun, ...], after: tuple[ParentMappedRun, ...]
    ) -> bool:
        if config.anchor_chaining and (not before or not after):
            # Missing evidence is not a deletion call. In anchor mode an
            # absent side contributes no order constraint; the supported side,
            # hard structural checks, and explicit gap limits still govern.
            return True
        if not before and not after:
            return True
        if not before or not after:
            return False
        def key(record: ParentMappedRun) -> tuple[str, ...]:
            return (
                record.species,
                record.chrom,
                record.strand,
                record.copy_id,
                record.status,
            )

        before_by_key = {key(record): record for record in before}
        after_by_key = {key(record): record for record in after}
        if len(before_by_key) != len(before) or len(after_by_key) != len(after):
            return False
        if before_by_key.keys() != after_by_key.keys():
            return False
        for record_key, first in before_by_key.items():
            second = after_by_key[record_key]
            if first == second:
                continue
            child_gap = (second.start - first.end if first.strand == "+"
                         else first.start - second.end)
            if child_gap < 0:
                return False
            if config.gap_tolerant:
                if gap < 0 or gap > config.max_merge_gap or child_gap > config.max_child_gap:
                    return False
            elif child_gap != 0:
                return False
        return True

    if previous.classification != current.classification and not config.anchor_chaining:
        reasons.append("different_classification")
    for side in ("left", "right"):
        before = previous.left if side == "left" else previous.right
        after = current.left if side == "left" else current.right
        before_barriers = {record.inherited_barrier_reason for record in before if record.inherited_barrier_reason}
        after_barriers = {record.inherited_barrier_reason for record in after if record.inherited_barrier_reason}
        if (before_barriers or after_barriers) and before_barriers != after_barriers and not config.anchor_chaining:
            reasons.append("descendant_classification_boundary")
    same_membership = _membership(previous) == _membership(current)
    if config.segment_chaining or config.anchor_chaining:
        # Both opt-in policies relax source block identity. Anchor chaining
        # additionally treats compatible inherited/classification changes as
        # soft, while collinearity, orientation, copy, and status checks stay.
        same_membership = True
    if (not same_membership and not config.anchor_chaining and
            min(previous.end - previous.start, current.end - current.start) > config.boundary_tolerance):
        reasons.append("boundary_atom_exceeds_tolerance")
    previous_records = previous.left + previous.right
    current_records = current.left + current.right
    if any(record.status == "ambiguous" for record in previous_records + current_records):
        reasons.append("ambiguous_continuation")
    if any(first.chrom != second.chrom for first, second in zip(previous_records, current_records)):
        reasons.append("descendant_chromosome_change")
    if any(first.strand != second.strand for first, second in zip(previous_records, current_records)):
        reasons.append("orientation_change")
    if any(first.copy_id != second.copy_id for first, second in zip(previous_records, current_records)):
        reasons.append("copy_identity_change")
    if any(record.status == "duplicated" for record in previous_records + current_records):
        reasons.append("duplication_conflict")
    left_ok = side_is_collinear(previous.left, current.left)
    right_ok = side_is_collinear(previous.right, current.right)
    if (not left_ok or not right_ok) and not same_membership:
        reasons.append("different_child_support")
    if not left_ok:
        reasons.append("non_collinear_forward" if any(r.strand == "+" for r in previous.left + current.left) else "non_collinear_reverse")
    if not right_ok:
        reasons.append("non_collinear_forward" if any(r.strand == "+" for r in previous.right + current.right) else "non_collinear_reverse")
    ok = not reasons and left_ok and right_ok
    if not ok and left_ok and right_ok and not reasons:
        reasons.append("different_child_support")
    accepted_reason = ""
    if ok:
        accepted_reason = "merge_compatible"
        if config.anchor_chaining:
            accepted_reason = f"anchor_chain_compatible:score={current.end - previous.start - gap:.3f}"
    return MergeDecision(parent_node, previous.chrom, previous.start, previous.end, current.start, current.end,
                         ok, accepted_reason, tuple(dict.fromkeys(reasons)), gap,
                         _child_gap_text(previous, current, "left"), _child_gap_text(previous, current, "right"))


def _child_gap_text(previous: _Atom, current: _Atom, side: str) -> str:
    before = previous.left if side == "left" else previous.right
    after = current.left if side == "left" else current.right
    values = []
    for first in before:
        for second in after:
            if first.chrom == second.chrom and first.strand == second.strand:
                values.append(str(second.start - first.end if first.strand == "+" else first.start - second.end))
    return ",".join(sorted(set(values)))


def _mapping_quality(records: Iterable[ParentMappedRun], block_aware: bool) -> str:
    statuses = {_evidence_status(record, block_aware) for record in records}
    if "unaligned" in statuses:
        return "unaligned"
    if "ambiguous" in statuses:
        return "ambiguous"
    if "duplicated" in statuses:
        return "duplicated"
    return "unique"


def summarize_local_evidence(evidence):
    """Summarize spatial evidence without classifying disconnected rows as co-occurring."""
    classes = {row.classification for row in evidence}
    conflicts = classes & CONFLICT_REASONS.keys()
    if len(conflicts) > 1:
        classification = "complex"
    elif conflicts:
        classification = next(iter(conflicts))
    elif "shared_consistent" in classes or {"left_only", "right_only"} <= classes:
        classification = "shared_consistent"
    else:
        classification = next(iter(classes))
    quality = effective_status(*(row.mapping_status for row in evidence))
    return classification, quality


def _local_quality(atom):
    quality = _mapping_quality(atom.left + atom.right, True)
    if atom.classification in {"ambiguous", "complex"} or atom.projection_issues & PLACEMENT_CONFLICTS:
        return "ambiguous"
    if atom.classification == "duplication_conflict":
        return effective_status(quality, "duplicated")
    return quality


@dataclass(slots=True)
class _Relationship:
    filtered: bool = False
    retained_bp: int = 0
    first_block: str = ""
    split: bool = False


def _chromosome_relationships(atoms):
    relationships: dict[ParentMappedRun, _Relationship] = {}
    for atom in atoms:
        width = atom.end - atom.start
        for record in atom.left + atom.right:
            stats = relationships.get(record)
            if stats is None:
                stats = relationships[record] = _Relationship()
            if atom.retained:
                stats.retained_bp += width
                if not stats.first_block:
                    stats.first_block = atom.block_id
                elif stats.first_block != atom.block_id:
                    stats.split = True
            else:
                stats.filtered = True
    return relationships


def _atoms_with_merge_reasons(atoms, decisions):
    by_sequence = groupby(decisions, key=lambda decision: decision.parent_chrom)
    decision_chrom, local_decisions = next(by_sequence, (None, ()))
    for chrom, local_atoms in groupby(atoms, key=lambda atom: atom.chrom):
        reasons = {}
        if decision_chrom == chrom:
            reasons = {decision.right_start: decision.accepted_reason if decision.can_merge else "not_merged"
                       for decision in local_decisions}
            decision_chrom, local_decisions = next(by_sequence, (None, ()))
        for atom in local_atoms:
            yield atom, reasons.get(atom.start, "not_merged")


def _relationship(record: ParentMappedRun, stats: _Relationship, group_coverage: int,
                  group_count: int) -> str:
    if record.status in {"duplicated", "ambiguous", "unaligned"}:
        return record.status

    record_length = record.parent_end - record.parent_start
    if stats.filtered:
        return "filtered_partial"
    if stats.split:
        return "split_partial" if stats.retained_bp < record_length else "split"
    if group_count > 1:
        return "merged"
    if group_coverage < record_length:
        return "split_partial"
    return "preserved"


def _project_occurrences(
    block_id: str,
    block_start: int,
    block_end: int,
    records: tuple[ParentMappedRun, ...],
    is_left,
    parent_node: str,
    parent_chrom: str,
    *,
    block_aware: bool = False,
    projection_issues=None,
) -> list[ReconciledOccurrence]:
    grouped: dict[tuple[object, ...], list[_ProjectedPiece]] = defaultdict(list)
    for record in records:
        status = _evidence_status(record, block_aware)
        if unresolved_mapping(record) or (record.hypothesis_id and (
                (block_aware and not accepted_mapping(record))
                or (record.synteny_chain_id and record.raw_mapping_outcome == "ambiguous"))):
            # PSL hypotheses provide spatial barriers, never biological tracks.
            # Exact components and record identity remain in edge evidence.
            continue
        if block_aware and status == "unaligned":
            continue
        side = "left" if is_left(record) else "right"
        key = (
            side,
            record.child_node,
            record.child_block_id,
            record.child_occurrence_id,
            record.species,
            record.chrom,
            record.strand,
            record.copy_id,
            status,
            record.source_block_id if block_aware else "",
        )
        for start, end, issues in clip_issues(record, projection_issues or {}):
            lo, hi = max(start, block_start), min(end, block_end)
            if lo < hi and not issues & PLACEMENT_CONFLICTS:
                grouped[key].append(_project_run_to_parent_block(record, lo, hi))

    coalesced: list[tuple[tuple[object, ...], list[_ProjectedPiece]]] = []
    for key, pieces in sorted(grouped.items()):
        ordered = sorted(
            pieces,
            key=lambda piece: (
                piece.parent_start,
                piece.parent_end,
                piece.start,
                piece.end,
                piece.record.source_anchor_id,
            ),
        )
        for piece in ordered:
            if block_aware or not coalesced or coalesced[-1][0] != key:
                coalesced.append((key, [piece]))
                continue
            previous = coalesced[-1][1][-1]
            same_interval = (
                previous.parent_start == piece.parent_start
                and previous.parent_end == piece.parent_end
                and previous.start == piece.start
                and previous.end == piece.end
            )
            adjacent_in_parent = previous.parent_end == piece.parent_start
            if piece.record.strand == "+":
                adjacent_in_child = previous.end == piece.start
            else:
                adjacent_in_child = piece.end == previous.start
            if same_interval or (adjacent_in_parent and adjacent_in_child):
                coalesced[-1][1].append(piece)
            else:
                coalesced.append((key, [piece]))

    occurrences: list[ReconciledOccurrence] = []
    for occurrence_index, (key, pieces) in enumerate(coalesced, start=1):
        (
            side,
            child_node,
            child_block_id,
            child_occurrence_id,
            species,
            chrom,
            strand,
            copy_id,
            status,
            source_block_id,
        ) = key
        anchors = ",".join(sorted({piece.record.source_anchor_id for piece in pieces}))
        anc_start = min(piece.parent_start for piece in pieces)
        anc_end = max(piece.parent_end for piece in pieces)
        start = min(piece.start for piece in pieces)
        end = max(piece.end for piece in pieces)
        if end - start != anc_end - anc_start:
            raise ValueError("coalesced occurrence lengths disagree between child and parent")
        coverage = "full" if anc_start == block_start and anc_end == block_end else "partial"
        occurrences.append(
            ReconciledOccurrence(
                block_id,
                f"{block_id}.{occurrence_index}",
                species,
                chrom,
                start,
                end,
                strand,
                copy_id,
                status,
                parent_node,
                parent_chrom,
                anc_start,
                anc_end,
                coverage,
                anchors,
                side,
                child_node,
                child_block_id,
                child_occurrence_id,
                source_block_id,
            )
        )
    return occurrences


def _validate_barrier_group(
    group: list[_Atom], records: tuple[ParentMappedRun, ...], *, block_aware: bool = False,
) -> None:
    if block_aware:
        first = group[0]
        if len(group) > 1 and (
            not first.topology
            or any(atom.chrom != first.chrom or atom.topology != first.topology for atom in group[1:])
        ):
            raise BarrierInvariantError("block topology changed within a coarse block")
        for atom in group:
            evidence = atom.left + atom.right
            if (any(record.hypothesis_id and _evidence_status(record, True) == "ambiguous"
                    for record in evidence) and atom.classification not in {"ambiguous", "complex"}):
                raise BarrierInvariantError("unresolved hypothesis lost its conflict annotation")
            if (_has_inherited_duplication(evidence, True)
                    and atom.classification not in {"duplication_conflict", "complex"}):
                raise BarrierInvariantError("inherited duplication lost its conflict annotation")
        return
    if len(group) > 1:
        chains_by_child: dict[str, set[str]] = defaultdict(set)
        for record in records:
            if record.synteny_chain_id:
                chains_by_child[record.child_node].add(record.synteny_chain_id)
        if any(len(chains) > 1 for chains in chains_by_child.values()):
            raise BarrierInvariantError("synteny_chain_boundary escaped its merge barrier")
    if (any(record.hypothesis_id and record.status == "ambiguous" for record in records)
            and (len(group) != 1 or group[0].classification not in {"ambiguous", "complex"})):
        raise BarrierInvariantError("unresolved PSL ambiguity must remain a single conflict atom")
    if (_has_inherited_duplication(records, False)
            and (len(group) != 1 or group[0].classification not in {"duplication_conflict", "complex"})):
        raise BarrierInvariantError("inherited_duplication must remain a single conflict atom")


def reconcile_node(
    left_runs: list[ParentMappedRun],
    right_runs: list[ParentMappedRun],
    *,
    parent_node: str,
    left_node: str,
    right_node: str,
    config: ReconcileConfig | None = None,
    profile: dict[str, float] | None = None,
    detailed_audit: bool = True,
    keep_merge_decisions: bool = False,
) -> ReconcileResult:
    """Reconcile two child systems already mapped into one common parent."""
    config = config or ReconcileConfig(block_aware=True)
    input_sides = left_runs, right_runs
    input_count = len(left_runs) + len(right_runs)
    if any(run.parent_node != parent_node for run in chain.from_iterable(input_sides)):
        found = sorted({run.parent_node for run in chain.from_iterable(input_sides)})
        raise ValueError(f"all runs must use requested parent node {parent_node!r}; found {found}")
    if any(run.child_node != left_node for run in left_runs):
        raise ValueError(f"left input contains records not from left node {left_node!r}")
    if any(run.child_node != right_node for run in right_runs):
        raise ValueError(f"right input contains records not from right node {right_node!r}")
    if len({run.record_id for run in chain.from_iterable(input_sides)}) != input_count:
        raise ValueError("duplicate record identity (child node/block/occurrence/source anchor)")
    if left_node == right_node:
        is_left = set(left_runs).__contains__
    else:
        def is_left(record):
            return record.child_node == left_node

    order_conflicts = set() if config.block_aware else _order_conflicts(chain.from_iterable(input_sides))
    projection_start = time.perf_counter()
    segments, issues = analyze_projections(chain.from_iterable(input_sides), config) if config.block_aware else ((), ())
    log_memory_phase("reconciliation", f"{parent_node}: indexed {len(segments):,} projection segments",
                     started=projection_start)
    segments_by_chrom, issues_by_chrom = defaultdict(list), defaultdict(list)
    for segment in segments:
        segments_by_chrom[segment.parent_chrom].append(segment)
    for issue in issues:
        issues_by_chrom[issue.parent_chrom].append(issue)
    projection_issues = index_issues(issues)
    by_chrom: dict[str, dict[str, list[ParentMappedRun]]] = defaultdict(
        lambda: {"left": [], "right": []}
    )
    for run in left_runs:
        by_chrom[run.parent_chrom]["left"].append(run)
    for run in right_runs:
        by_chrom[run.parent_chrom]["right"].append(run)
    atoms: list[_Atom] = []
    stage_start = time.perf_counter()
    for chrom in sorted(by_chrom):
        sides = by_chrom[chrom]
        atoms.extend(
            _sweep_chromosome(chrom, sides["left"], sides["right"], config, order_conflicts,
                              segments_by_chrom[chrom], issues_by_chrom[chrom])
        )
    del by_chrom, segments_by_chrom, issues_by_chrom
    log_memory_phase("reconciliation", f"{parent_node}: swept {len(atoms):,} intervals", started=stage_start)
    if profile is not None:
        profile["atomic_sweep_and_classification"] += time.perf_counter() - stage_start

    groups: list[list[_Atom]] = []
    decisions: list[MergeDecision] = []
    accepted_merges = 0
    merge_rejection_counts = Counter()

    def record_decision(decision):
        nonlocal accepted_merges
        accepted_merges += int(decision.can_merge)
        merge_rejection_counts.update(set(decision.rejection_reasons))
        if detailed_audit or keep_merge_decisions:
            decisions.append(decision)

    hit_barrier = False
    filtered_chains: set[tuple[str, str]] = set()
    stage_start = time.perf_counter()
    for atom in atoms:
        if not atom.retained:
            hit_barrier = True
            filtered_chains.update((r.child_node, r.synteny_chain_id) for r in atom.left + atom.right if r.synteny_chain_id)
            continue
        if groups and hit_barrier:
            previous = groups[-1][-1]
            base = merge_decision(previous, atom, config, parent_node, intervening_filtered=True)
            crossed = filtered_chains | {(r.child_node, r.synteny_chain_id)
                for r in previous.left + previous.right + atom.left + atom.right if r.synteny_chain_id}
            chain_boundary = any(len({chain for node, chain in crossed if node == child}) > 1
                                 for child, _ in crossed)
            record_decision(MergeDecision(base.parent_node, base.parent_chrom, base.left_start, base.left_end,
                base.right_start, base.right_end, False, "", tuple(dict.fromkeys(base.rejection_reasons + ("intervening_filtered_atom",) +
                    (("synteny_chain_boundary",) if chain_boundary else ()))),
                base.parent_gap, base.left_child_gaps, base.right_child_gaps))
            groups.append([atom])
        elif groups:
            decision = merge_decision(groups[-1][-1], atom, config, parent_node)
            record_decision(decision)
            if decision.can_merge:
                groups[-1].append(atom)
            else:
                groups.append([atom])
        else:
            groups.append([atom])
        hit_barrier = False
        filtered_chains.clear()
    if profile is not None:
        profile["chaining_decisions"] += time.perf_counter() - stage_start

    stage_start = time.perf_counter()
    blocks: list[ParentBlock] = []
    parent_gaps: list[ParentGap] = []
    local_evidence: list[NodeBlock] = []
    occurrences: list[ReconciledOccurrence] = []
    provenance: list[ProvenanceRecord] = []
    for index, group in enumerate(groups, start=1):
        block_id = f"HMSP{index:08d}"
        for atom in group:
            atom.block_id = block_id

    # A mapped record belongs to one parent sequence. Keep only that
    # sequence's provenance counters while generating its parent blocks.
    atom_chromosomes = groupby(atoms, key=lambda atom: atom.chrom)
    current_chrom = None
    relationship_stats = {}
    split_records = 0
    for index, group in enumerate(groups, start=1):
        chrom = group[0].chrom
        if chrom != current_chrom:
            del relationship_stats
            for atom_chrom, chromosome_atoms in atom_chromosomes:
                if atom_chrom == chrom:
                    relationship_stats = _chromosome_relationships(chromosome_atoms)
                    break
            else:
                raise BarrierInvariantError(f"parent block has no intervals on {chrom}")
            current_chrom = chrom
            split_records += sum(stats.split for stats in relationship_stats.values())
            if not detailed_audit:
                relationship_stats.clear()

        if detailed_audit:
            group_coverage: dict[ParentMappedRun, list[int]] = {}
            for atom in group:
                atom_length = atom.end - atom.start
                for record in atom.left + atom.right:
                    values = group_coverage.setdefault(record, [0, 0])
                    values[0] += atom_length
                    values[1] += 1
            records = tuple(sorted(group_coverage, key=_record_sort_key))
        else:
            records = tuple(sorted({record for atom in group for record in atom.left + atom.right},
                                   key=_record_sort_key))
        block_id = f"HMSP{index:08d}"
        _validate_barrier_group(group, records, block_aware=config.block_aware)
        block_occurrences = _project_occurrences(
            block_id,
            group[0].start,
            group[-1].end,
            records,
            is_left,
            parent_node,
            group[0].chrom,
            block_aware=config.block_aware,
            projection_issues=projection_issues,
        )
        occurrences.extend(block_occurrences)
        classification = group[0].classification
        quality = _mapping_quality(records, config.block_aware)
        if config.block_aware:
            parent_gaps.extend(
                ParentGap(block_id, parent_node, first.chrom, first.end, second.start)
                for first, second in pairwise(group) if first.end < second.start
            )
            evidence = [
                NodeBlock(block_id, parent_node, atom.chrom, atom.start, atom.end, atom.classification,
                          _local_quality(atom))
                for atom in group
            ]
            local_evidence.extend(evidence)
            classification, quality = summarize_local_evidence(evidence)
        blocks.append(
            ParentBlock(
                block_id,
                parent_node,
                group[0].chrom,
                group[0].start,
                group[-1].end,
                classification,
                _ids((record for atom in group for record in atom.left), "child_block_id"),
                _ids((record for atom in group for record in atom.right), "child_block_id"),
                len({occurrence.species for occurrence in block_occurrences}),
                len(block_occurrences),
                _biological_track_count(block_occurrences),
                quality,
                len(group),
            )
        )
        for record in records if detailed_audit else ():
            side = "left" if is_left(record) else "right"
            provenance.append(
                ProvenanceRecord(
                    block_id,
                    side,
                    record.child_node,
                    record.child_block_id,
                    record.child_occurrence_id,
                    record.source_anchor_id,
                    _relationship(record, relationship_stats[record], *group_coverage[record]),
                )
            )
    merges = sum(max(0, len(group) - 1) for group in groups)
    del relationship_stats, atom_chromosomes, groups, projection_issues

    atomic_rows: list[AtomicInterval] = []
    blocks_by_id = {block.block_id: block for block in blocks} if detailed_audit else {}
    atom_audit = _atoms_with_merge_reasons(atoms, decisions) if detailed_audit else ()
    for index, (atom, merge_reason) in enumerate(atom_audit, start=1):
        merged = bool(atom.block_id and blocks_by_id[atom.block_id].atomic_interval_count > 1)
        atomic_rows.append(
            AtomicInterval(
                f"ATOM{index:08d}",
                parent_node,
                atom.chrom,
                atom.start,
                atom.end,
                _ids(atom.left, "source_anchor_id"),
                _ids(atom.right, "source_anchor_id"),
                _ids(atom.left, "child_block_id"),
                _ids(atom.right, "child_block_id"),
                atom.classification,
                _ids(atom.left, "strand"),
                _ids(atom.right, "strand"),
                _ids(atom.left, "copy_id"),
                _ids(atom.right, "copy_id"),
                "filtered" if not atom.retained else "merged" if merged else "retained",
                "below_min_block_length"
                if not atom.retained
                else "stable coarse track membership"
                if merged and config.block_aware
                else "identical evidence; collinear monotonic projections"
                if merged
                else merge_reason,
                atom.block_id,
            )
        )

    conflicts = tuple(
        ConflictRecord(
            parent_node,
            atom.chrom,
            atom.start,
            atom.end,
            atom.classification,
            _ids(atom.left, "child_block_id"),
            _ids(atom.right, "child_block_id"),
            _ids(atom.left, "copy_id"),
            _ids(atom.right, "copy_id"),
            _CONFLICT_EXPLANATIONS[atom.classification],
            "unresolved",
        )
        for atom in atoms
        if atom.classification in _CONFLICT_EXPLANATIONS
    ) if detailed_audit else ()
    log_memory_phase("reconciliation", f"{parent_node}: built {len(blocks):,} parent blocks", started=stage_start)
    if profile is not None:
        profile["occurrence_projection_and_provenance"] += time.perf_counter() - stage_start
    warnings = (
        (
            "boundary tolerance is used only when evaluating near-boundary compatibility; "
            "the exact atomic partition is unchanged"
        ),
        "halSynteny transitivity has not been established; this run records provenance only",
    )
    classification_counts = {name: sum(1 for atom in atoms if atom.classification == name) for name in CLASSIFICATIONS}
    classification_bp = {name: sum(atom.end - atom.start for atom in atoms if atom.classification == name) for name in CLASSIFICATIONS}
    retained = sum(atom.retained for atom in atoms)
    mapped_blocks = len({(run.child_node, run.child_block_id) for run in chain.from_iterable(input_sides)})
    statistics = {
        "left_input_block_count": len({run.child_block_id for run in left_runs}),
        "right_input_block_count": len({run.child_block_id for run in right_runs}),
        "left_mapped_child_block_count": len({run.child_block_id for run in left_runs}),
        "right_mapped_child_block_count": len({run.child_block_id for run in right_runs}),
        "left_mapping_run_count": len(left_runs), "right_mapping_run_count": len(right_runs),
        "left_unmapped_child_block_count": 0, "right_unmapped_child_block_count": 0,
        "distinct_input_boundaries": len({point for run in chain.from_iterable(input_sides)
                                          for point in (run.parent_start, run.parent_end)}),
        "covered_atomic_intervals": len(atoms), "below_minimum_length_atoms": sum(not a.retained for a in atoms),
        "retained_atoms_before_merging": retained, "final_parent_blocks": len(blocks),
        "coarse_parent_blocks": len(blocks),
        "uncovered_parent_gaps": len(parent_gaps),
        "uncovered_parent_gap_bp": sum(gap.parent_end - gap.parent_start for gap in parent_gaps),
        "accepted_pairwise_merges": accepted_merges,
        "compression_ratio": len(blocks) / retained if retained else 0.0,
        "fragmentation_expansion": retained / mapped_blocks if mapped_blocks else 0.0,
        "classification_counts": classification_counts, "classification_bp": classification_bp,
        "unique_mappings": sum(run.status == "unique" for run in chain.from_iterable(input_sides)),
        "duplicated_mappings": sum(run.status == "duplicated" for run in chain.from_iterable(input_sides)),
        "ambiguous_mappings": sum(run.status == "ambiguous" for run in chain.from_iterable(input_sides)),
        "unaligned_mappings": sum(run.status == "unaligned" for run in chain.from_iterable(input_sides)),
        "leaf_occurrences_represented": len(occurrences),
        "merge_rejection_counts": dict(sorted(merge_rejection_counts.items())),
    }
    provenance.sort(key=lambda row: (row.parent_block_id, row.child_side, row.child_node, row.child_block_id,
                                     row.child_occurrence_id, row.source_anchor_id))
    return ReconcileResult(
        tuple(blocks),
        tuple(occurrences),
        tuple(atomic_rows),
        tuple(provenance),
        conflicts,
        input_count,
        split_records,
        merges,
        warnings,
        tuple(decisions),
        statistics,
        tuple(block for block in blocks if block.parent_end - block.parent_start >= config.min_block_length),
        tuple(parent_gaps),
        segments,
        issues,
        tuple(local_evidence),
    )


def checksum(path_bytes: bytes) -> str:
    """Return a stable SHA-256 checksum for summary metadata."""
    return sha256(path_bytes).hexdigest()
