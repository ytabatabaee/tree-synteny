"""Captured-PSL tests for the source-atom piecewise liftover policy."""
from __future__ import annotations

from dataclasses import replace
from itertools import combinations, pairwise
from random import Random
from types import SimpleNamespace

import pytest
from test_psl_extract import fake_extractor

from tree_synteny.audit import AuditBlock
from tree_synteny.extract import _IntervalIndex
from tree_synteny.io import read_edge_mapping_runs, write_edge_mapping_runs
from tree_synteny.local_evidence import LocalEvidence
from tree_synteny.models import NodeBlock
from tree_synteny.psl_extract import (
    HalPslPiecewiseExtractor,
    _source_atom_statistics,
    _target_reuse_intervals,
)
from tree_synteny.reconcile import ReconcileConfig, _Atom, merge_decision, reconcile_node
from tree_synteny.source_diagnostic import classify_source_mapping, read_source_psl


def _psl(block: str, q0: int, q1: int, t0: int, t1: int, strand: str = "++", target: str = "chrP") -> str:
    size = q1 - q0
    q_start = 200 - q1 if strand[0] == "-" else q0
    t_start = 500 - t1 if strand[1:] == "-" else t0
    fields = [str(size), "0", "0", "0", "0", "0", "0", "0", strand,
              "chrQ", "200", str(q0), str(q1), target, "500", str(t0), str(t1), "1",
              f"{size},", f"{q_start},", f"{t_start},"]
    return block + "\t" + "\t".join(fields)


def _extractor(tmp_path, raw):
    tmp_path.mkdir(parents=True, exist_ok=True)
    conservative = fake_extractor(tmp_path, raw)
    return HalPslPiecewiseExtractor(conservative.hal_path,
                                    hal_liftover=conservative.hal_liftover,
                                    hal_stats=conservative.hal_stats)


def _extract(extractor, block, **kwargs):
    return extractor.extract("q", "p", "Q", "P",
                             (NodeBlock(block, "q", "chrQ", 0, 100, **kwargs),))


def test_source_disjoint_records_are_unique_fragments(tmp_path):
    raw = _psl("b", 0, 40, 100, 140) + "\n" + _psl("b", 60, 100, 200, 240) + "\n"
    result = _extract(_extractor(tmp_path, raw), "b")
    state, = result.block_states
    assert state.raw_mapping_outcome == state.effective_status == "unique"
    assert len(result.runs) == 2
    assert result.edge_statistics["blocks"][0]["resolution_category"] == "source_disjoint_fragments"
    assert result.edge_statistics["blocks"][0]["covered_source_bases"] == 80
    assert result.edge_statistics["blocks"][0]["uncovered_source_bases"] == 20
    assert {run.copy_id for run in result.runs} == {"1"}
    assert len({run.child_occurrence_id for run in result.runs}) == 1
    assert len({run.component_id for run in result.runs}) == 2


def test_summary_only_projection_keeps_components_states_and_counts(tmp_path):
    raw = _psl("b", 0, 60, 100, 160) + "\n" + _psl("b", 40, 100, 300, 360) + "\n"
    extractor = _extractor(tmp_path, raw)
    blocks = (NodeBlock("b", "q", "chrQ", 0, 100), NodeBlock("missing", "q", "chrQ", 100, 120))
    full = extractor.extract("q", "p", "Q", "P", blocks)
    compact = extractor.extract("q", "p", "Q", "P", blocks, detailed_audit=False)
    assert compact.runs == full.runs
    assert compact.block_states == full.block_states
    assert compact.edge_statistics == {key: value for key, value in full.edge_statistics.items() if key != "blocks"}
    assert dict(compact.artifacts) == {key: value for key, value in full.artifacts
                                       if key not in {"psl_provenance.json", "piecewise_statistics.json"}}


def test_projection_can_build_inherited_evidence_after_liftover(tmp_path):
    extractor = _extractor(tmp_path, _psl("b", 0, 40, 100, 140) + "\n")
    block = NodeBlock("b", "q", "chrQ", 0, 100)
    rows = (NodeBlock("b", "q", "chrQ", 10, 20, "complex", "ambiguous"),)

    def load():
        assert (tmp_path / "invoked").is_file()
        return LocalEvidence(iter(rows))

    result = extractor.extract("q", "p", "Q", "P", (block,), load_local_evidence=load)
    expected = extractor.extract("q", "p", "Q", "P", (block,), local_evidence=LocalEvidence(rows))
    assert result == expected
    assert [run.inherited_barrier_status for run in result.runs] == ["", "ambiguous", ""]


def test_local_evidence_preserves_disjoint_and_overlapping_queries():
    rows = (
        NodeBlock("ordered", "q", "chrQ", 10, 20, "shared_consistent"),
        NodeBlock("unordered", "q", "chrQ", 16, 28, "ambiguous", "ambiguous"),
        NodeBlock("ordered", "q", "chrQ", 20, 25, "complex", "ambiguous"),
        NodeBlock("unordered", "q", "chrQ", 10, 21, "shared_consistent"),
        NodeBlock("large", "q", "chrQ", 2**64, 2**64 + 5, "shared_consistent"),
    )
    evidence = LocalEvidence(iter(rows))
    for label in ("ordered", "unordered", "large"):
        selected = [row for row in rows if row.block_id == label]
        reference = _IntervalIndex(selected)
        for start, end in ((0, 10), (10, 20), (15, 26), (20, 20), (25, 35), (0, 2**64 + 1)):
            assert tuple(evidence.overlaps(selected[0], start, end)) == reference.query(start, end)


def test_many_components_across_disjoint_records(tmp_path):
    count = 12_000
    span = 2 * count
    records = []
    for start in (0, 1):
        starts = range(start, span, 2)
        fields = ["b", count, 0, 0, 0, count - 1, count - 1, count - 1, count - 1, "++",
                  "chrQ", span, start, span - 1 + start, "chrP", span + 100, start + 100,
                  span + 99 + start, count, "1," * count,
                  "".join(f"{i}," for i in starts), "".join(f"{i + 100}," for i in starts)]
        records.append("\t".join(map(str, fields)))
    raw = "\n".join(records) + "\n"
    path = tmp_path / "records.psl"
    path.write_text(raw)
    diagnostic = classify_source_mapping(AuditBlock("b", "chrQ", 0, span), read_source_psl(path)["b"])
    assert diagnostic["records_have_disjoint_source_coverage"] == "true"
    result = _extractor(tmp_path, raw).extract("q", "p", "Q", "P", (NodeBlock("b", "q", "chrQ", 0, span),))
    stats = result.edge_statistics["blocks"][0]
    assert stats["covered_source_bases"] == stats["uniquely_mapped_atom_count"] == span
    assert stats["overlapping_alternative_atom_count"] == 0
    assert len(result.runs) == span
    assert all(run.child_start + 100 == run.parent_start and run.copy_id == "1" for run in result.runs)


def test_interval_sweeps_match_pairwise_reference():
    rng = Random(701)
    block = SimpleNamespace(start=0, end=24)

    def overlap(a_start, a_end, b_start, b_end):
        return a_start < b_end and b_start < a_end

    for _ in range(400):
        components = []
        for _ in range(rng.randrange(1, 18)):
            start, width, target = rng.randrange(17), rng.randrange(1, 8), rng.randrange(12)
            components.append(SimpleNamespace(q_start=start, q_end=start + width,
                t_start=target, t_end=target + width, t_name=rng.choice(("p", "q")),
                relative_orientation=rng.choice(("+", "-"))))
        boundaries = sorted({block.start, block.end} | {p for c in components for p in (c.q_start, c.q_end)})
        covered = unique = ambiguous = 0
        for lo, hi in pairwise(boundaries):
            placements = set()
            for c in components:
                if c.q_start <= lo and hi <= c.q_end:
                    start = (c.t_start + lo - c.q_start if c.relative_orientation == "+"
                             else c.t_end - hi + c.q_start)
                    placements.add((c.t_name, c.relative_orientation, start, start + hi - lo))
            covered += hi - lo if placements else 0
            unique += len(placements) == 1
            ambiguous += len(placements) > 1
        expected_conflict = any(a.t_name == b.t_name
            and overlap(a.t_start, a.t_end, b.t_start, b.t_end)
            and not overlap(a.q_start, a.q_end, b.q_start, b.q_end)
            for a, b in combinations(components, 2))
        assert _source_atom_statistics(block, components) == (covered, len(boundaries) - 1, unique, ambiguous)
        assert bool(_target_reuse_intervals(components)) == expected_conflict


def test_single_record_components_and_reverse_projection_are_exact(tmp_path):
    reverse = ("b\t40\t0\t0\t0\t0\t0\t0\t0\t+-\tchrQ\t200\t60\t100\t"
               "chrP\t500\t260\t300\t1\t40,\t60,\t200,\n")
    raw = _psl("b", 0, 40, 100, 140) + "\n" + reverse
    result = _extract(_extractor(tmp_path, raw), "b")
    assert result.block_states[0].raw_mapping_outcome == "unique"
    assert [(run.child_start, run.child_end) for run in result.runs] == [(0, 40), (60, 100)]
    assert result.runs[1].strand == "-"
    assert (result.runs[1].parent_start, result.runs[1].parent_end) == (260, 300)
    assert all(run.component_id for run in result.runs)


def test_one_record_with_source_gap_remains_unique_components(tmp_path):
    raw = ("b\t80\t0\t0\t0\t1\t20\t1\t60\t++\tchrQ\t200\t0\t100\t"
           "chrP\t500\t100\t240\t2\t40,40,\t0,60,\t100,200,\n")
    result = _extract(_extractor(tmp_path, raw), "b")
    assert result.block_states[0].raw_mapping_outcome == "unique"
    assert len(result.runs) == 2
    assert [(run.child_start, run.child_end) for run in result.runs] == [(0, 40), (60, 100)]


def test_disjoint_different_target_chromosomes_remain_separate_fragments(tmp_path):
    raw = _psl("b", 0, 40, 100, 140, target="chrP") + "\n" + _psl("b", 60, 100, 200, 240, target="chrQ") + "\n"
    result = _extract(_extractor(tmp_path, raw), "b")
    assert result.block_states[0].effective_status == "unique"
    assert {run.parent_chrom for run in result.runs} == {"chrP", "chrQ"}
    assert result.edge_statistics["blocks"][0]["chromosome_boundary_count"] == 1
    reconciled = reconcile_node([run.to_parent_mapped_run() for run in result.runs], [],
                                parent_node="p", left_node="q", right_node="s",
                                config=ReconcileConfig(min_block_length=1))
    assert len(reconciled.blocks) == 2
    assert len(reconciled.occurrences) == 2


def test_overlapping_source_records_are_ambiguous(tmp_path):
    raw = _psl("b", 0, 60, 100, 160) + "\n" + _psl("b", 40, 100, 300, 360) + "\n"
    result = _extract(_extractor(tmp_path, raw), "b")
    assert result.block_states[0].raw_mapping_outcome == "ambiguous"
    assert result.block_states[0].effective_status == "ambiguous"
    assert {run.copy_id for run in result.runs} == {""}
    assert all(run.hypothesis_id for run in result.runs)


def test_duplicate_rows_are_one_mapping_and_deterministic(tmp_path):
    row = _psl("b", 0, 100, 100, 200)
    first = _extract(_extractor(tmp_path, row + "\n" + row + "\n"), "b")
    second = _extract(_extractor(tmp_path, row + "\n" + row + "\n"), "b")
    assert first.block_states[0].raw_mapping_outcome == "unique"
    assert len(first.runs) == 1
    assert first.runs == second.runs
    assert first.runs[0].copy_id == "1"


def test_reordered_rows_preserve_scientific_fragment_identity(tmp_path):
    first_raw = _psl("b", 0, 40, 100, 140) + "\n" + _psl("b", 60, 100, 200, 240) + "\n"
    second_raw = "\n".join(reversed(first_raw.splitlines())) + "\n"
    first = _extract(_extractor(tmp_path / "first", first_raw), "b")
    second = _extract(_extractor(tmp_path / "second", second_raw), "b")
    normalize = lambda run: (run.child_start, run.child_end, run.parent_chrom, run.parent_start,
                             run.parent_end, run.strand, run.copy_id, run.status,
                             run.source_anchor_id, run.component_id)
    assert [normalize(run) for run in first.runs] == [normalize(run) for run in second.runs]
    assert first.block_states == second.block_states


def test_piecewise_edge_fields_round_trip(tmp_path):
    raw = _psl("b", 0, 40, 100, 140) + "\n" + _psl("b", 60, 100, 120, 160) + "\n"
    result = _extract(_extractor(tmp_path, raw), "b")
    path = tmp_path / "runs.tsv"
    write_edge_mapping_runs(path, result.runs)
    loaded = read_edge_mapping_runs(path)
    assert loaded == list(result.runs)
    assert {row.current_edge_barrier_status for row in loaded} == {"", "ambiguous"}


def test_inherited_barriers_survive_piecewise_unique_mapping(tmp_path):
    raw = _psl("b", 0, 100, 100, 200)
    for mapping_status, classification, expected in (
        ("ambiguous", "leaf_seed", "ambiguous"),
        ("duplicated", "duplication_conflict", "duplicated"),
    ):
        work = tmp_path / expected
        work.mkdir(parents=True)
        result = _extract(_extractor(work, raw), "b",
                          mapping_status=mapping_status, classification=classification)
        assert result.block_states[0].effective_status == expected
        assert {run.status for run in result.runs} == {expected}
        assert {run.copy_id for run in result.runs} == {""}


@pytest.mark.parametrize(("strand", "second_overlap"), [("++", (60, 80)), ("+-", (80, 100))])
def test_target_reuse_masks_only_the_participating_source_and_target_intervals(tmp_path, strand, second_overlap):
    raw = "\n".join((_psl("b", 0, 40, 100, 140), _psl("b", 60, 100, 120, 160, strand))) + "\n"
    result = _extract(_extractor(tmp_path, raw), "b")
    assert result.block_states[0].effective_status == "ambiguous"
    assert result.block_states[0].inherited_barrier_status == ""
    assert result.block_states[0].current_edge_barrier_status == "ambiguous"
    assert "current-edge" in result.block_states[0].current_edge_barrier_reason
    assert result.edge_statistics["blocks"][0]["target_overlap_conflict"] is True
    assert result.edge_statistics["target_reuse_source_bases"] == 40
    assert len(result.runs) == 4
    assert len({r.child_occurrence_id for r in result.runs}) == 1
    assert len({r.component_id for r in result.runs}) == 2
    assert len({r.fragment_id for r in result.runs}) == 4
    assert {r.projection_copy_id for r in result.runs} == {"1"}
    masked = [r for r in result.runs if r.current_edge_barrier_status]
    assert {(r.child_start, r.child_end) for r in masked} == {(20, 40), second_overlap}
    assert {(r.parent_start, r.parent_end) for r in masked} == {(120, 140)}
    assert all(r.status == "ambiguous" and r.hypothesis_id and not r.copy_id for r in masked)
    usable = [r for r in result.runs if not r.current_edge_barrier_status]
    assert {(r.parent_start, r.parent_end) for r in usable} == {(100, 120), (140, 160)}
    assert all(r.status == "unique" and r.copy_id == "1" and not r.hypothesis_id for r in usable)
    reconciled = reconcile_node([r.to_parent_mapped_run() for r in result.runs], [],
                                parent_node="p", left_node="q", right_node="s",
                                config=ReconcileConfig(min_block_length=1, block_aware=True))
    assert {(i.start, i.end) for i in reconciled.projection_issues if i.kind == "target_reuse"} == {(120, 140)}
    assert {(r.anc_start, r.anc_end) for r in reconciled.occurrences} == {(100, 120), (140, 160)}


def test_piecewise_identity_has_distinct_schema_and_policy(tmp_path):
    extractor = _extractor(tmp_path, _psl("b", 0, 100, 100, 200))
    identity = extractor.identity()
    assert identity["backend"] == "hal-psl-piecewise"
    assert identity["edge_schema_version"] == "4"
    assert identity["status_policy_version"] == "4"


def test_piecewise_barrier_reaches_merge_decision(tmp_path):
    raw = _psl("b", 0, 40, 100, 140) + "\n" + _psl("b", 60, 100, 200, 240) + "\n"
    result = _extract(_extractor(tmp_path, raw), "b", mapping_status="duplicated")
    run = result.runs[0].to_parent_mapped_run()
    left = _Atom("chrP", 0, 40, (run,), (), "left_only", True)
    right = _Atom("chrP", 40, 80, (replace(run, parent_start=140, parent_end=180),), (), "left_only", True)
    decision = merge_decision(left, right, ReconcileConfig(max_merge_gap=1000, boundary_tolerance=1000))
    assert not decision.can_merge
    assert "inherited_duplication" in decision.rejection_reasons


def test_empty_piecewise_extraction_does_not_invoke_hal(tmp_path, monkeypatch):
    extractor = _extractor(tmp_path, "")
    def forbidden(*args, **kwargs):
        raise AssertionError("HAL was invoked for empty piecewise input")
    monkeypatch.setattr("tree_synteny.psl_extract.subprocess.run", forbidden)
    result = extractor.extract("q", "p", "Q", "P", ())
    assert result.backend == "hal-psl-piecewise"
    assert not result.runs and not result.unmapped
