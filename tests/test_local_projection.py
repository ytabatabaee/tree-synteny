import json
from collections import Counter
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import pytest
from test_block_aware import edge, occurrence_pairs, reconcile_tracks, rows, run_pairs, subdivide
from test_psl_piecewise import _psl

from tree_synteny import psl_extract, runner
from tree_synteny.ancestry import get_descendant_occurrences
from tree_synteny.block_inputs import normalize_edge_runs
from tree_synteny.extract import EdgeExtractionResult
from tree_synteny.io import read_edge_mapping_runs, read_node_blocks, write_edge_mapping_runs
from tree_synteny.local_evidence import LocalEvidence, apply_placement_conflicts
from tree_synteny.models import NodeBlock
from tree_synteny.projection import index_issues
from tree_synteny.runner import RunTreeConfig, run_tree
from tree_synteny.utils import accepted_mapping


@pytest.mark.parametrize("change", ["sequence", "inversion"])
def test_unique_returning_tracks_have_separate_locally_clean_segments(change):
    left = [
        edge("A", "a", "P", lo, lo + 10, lo, target="other" if change == "sequence" and lo == 10 else "p",
             strand="-" if change == "inversion" and lo == 10 else "+")
        for lo in (0, 10, 20)
    ]
    right = [edge("B", "b", "P", 0, 30, 0)]
    expected = Counter(pair for run in left + right for pair in run_pairs(run))
    original = reconcile_tracks(left, right)
    divided = reconcile_tracks([p for run in reversed(left) for p in subdivide(run, 10)],
                               list(subdivide(right[0], 10)))
    assert original.projection_segments == divided.projection_segments
    assert len([s for s in original.projection_segments if s.child_node == "A"]) == 3
    assert not original.conflicts and not original.projection_issues
    assert occurrence_pairs(original) == occurrence_pairs(divided) == expected
    assert [(b.parent_chrom, b.parent_start, b.parent_end) for b in original.blocks if b.parent_chrom == "p"] == [
        ("p", 0, 10), ("p", 10, 20), ("p", 20, 30),
    ]


@pytest.mark.parametrize("intervening_copy", ["1", "", "2"])
def test_return_still_splits_if_intervening_placement_has_a_different_hypothesis(intervening_copy):
    left = [
        edge("A", "source", "P", 0, 10, 0),
        edge("A", "source", "P", 20, 30, 100, target="other", hypothesis="sampling-hypothesis",
             copy=intervening_copy, status="unique" if intervening_copy else "ambiguous"),
        edge("A", "source", "P", 40, 50, 40),
    ]
    for inputs in (left, normalize_edge_runs(left)):
        result = reconcile_tracks(inputs, [])
        expected = [(0, 50)] if intervening_copy == "2" else [(0, 10), (40, 50)]
        assert [(s.child_start, s.child_end) for s in result.projection_segments if s.parent_chrom == "p"] == expected
        assert {row.child_block_id for row in result.projection_segments} == {"source"}


@pytest.mark.parametrize("normalize", [False, True])
def test_unknown_copy_competes_on_the_overlap_without_relabeling_the_known_copy(normalize):
    primary = edge("A", "a", "P", 0, 20, 0)
    alternative = edge("A", "a", "P", 5, 15, 100, target="other", copy="", status="ambiguous", hypothesis="h")
    left = (primary, alternative)
    inputs = normalize_edge_runs(left) if normalize else left
    expected = Counter(pair for run in left for pair in run_pairs(run))
    assert Counter(pair for run in inputs for pair in run_pairs(run)) == expected
    assert {run.copy_id for run in inputs if run.source_anchor_id == primary.source_anchor_id} == {"1"}
    result = reconcile_tracks(inputs, [edge("B", "b", "P", 0, 20, 0)])
    assert {(issue.parent_chrom, issue.start, issue.end, issue.copy_id, issue.kind)
            for issue in result.projection_issues} == {
        ("p", 5, 15, "1", "competing_placement"), ("other", 100, 110, "", "competing_placement"),
    }
    assert [(atom.parent_start, atom.parent_end, atom.classification)
            for atom in result.atomic_intervals if atom.parent_chrom == "p"] == [
        (0, 5, "shared_consistent"), (5, 15, "complex"), (15, 20, "shared_consistent"),
    ]
    clipped = list(apply_placement_conflicts(inputs, index_issues(result.projection_issues)))
    assert Counter(pair for run in clipped for pair in run_pairs(run)) == expected
    assert [(run.parent_start, run.parent_end) for run in clipped if accepted_mapping(run)] == [(0, 5), (15, 20)]


def test_distinct_established_copies_are_independent_in_both_paths():
    left = [edge("A", "a", "P", 0, 20, 0), edge("A", "a", "P", 5, 15, 100, target="other", copy="2")]
    for inputs in (left, normalize_edge_runs(left)):
        result = reconcile_tracks(inputs, [])
        assert not result.projection_issues
        assert {run.copy_id for run in inputs if accepted_mapping(run)} == {"1", "2"}
        assert occurrence_pairs(result) == Counter(pair for run in left for pair in run_pairs(run))


def test_unknown_copy_target_reuse_is_localized_to_the_shared_target_interval():
    left = [
        edge("A", "a", "P", 0, 20, 0),
        edge("A", "a", "P", 30, 40, 5, copy="", status="ambiguous", hypothesis="h"),
    ]
    result = reconcile_tracks(left, [])
    assert {(issue.start, issue.end, issue.copy_id, issue.kind) for issue in result.projection_issues} == {
        (5, 15, "1", "target_reuse"), (5, 15, "", "target_reuse"),
    }
    assert {pair[4] for pair in occurrence_pairs(result)} == {*range(5), *range(15, 20)}


@pytest.mark.parametrize("changed", ["none", "first_inherited", "second_inherited", "other_copy"])
def test_order_reversal_is_local_to_the_implicated_projections(changed):
    left = [edge("A", "a", "P", lo, lo + 10, p0)
            for lo, p0 in zip((0, 10, 20, 30), (0, 20, 10, 30), strict=True)]
    masked_start = None
    if changed.endswith("_inherited"):
        index = 1 if changed == "first_inherited" else 2
        left[index] = replace(
            left[index], copy_id="", projection_copy_id="1", status="ambiguous", hypothesis_id="inherited",
            inherited_barrier_status="ambiguous", raw_mapping_outcome="unique",
        )
        masked_start = left[index].parent_start
    if changed == "other_copy":
        left[1] = replace(left[1], copy_id="2", projection_copy_id="1")

    right = [edge("B", "b", "P", 0, 40, 0)]
    result = reconcile_tracks(left, right)
    divided = reconcile_tracks(
        normalize_edge_runs([p for run in reversed(left) for p in subdivide(run, 10)]), right,
    )
    assert result.projection_issues == divided.projection_issues
    assert result.projection_segments == divided.projection_segments
    expected = {(10, 30, "1", "order_reversal")}
    if masked_start is not None:
        expected = {
            (start, start + 10, "" if start == masked_start else "1", "order_reversal")
            for start in (10, 20)
        }
    if changed == "other_copy":
        expected = set()
    assert {(i.start, i.end, i.copy_id, i.kind) for i in result.projection_issues} == expected
    classifications = {(a.parent_start, a.parent_end): a.classification for a in result.atomic_intervals}
    assert classifications[0, 10] == classifications[30, 40] == "shared_consistent"
    for start in (10, 20):
        assert classifications[start, start + 10] == (
            "shared_consistent" if changed == "other_copy"
            else "complex" if start == masked_start else "order_conflict"
        )
    clipped = apply_placement_conflicts(left, index_issues(result.projection_issues))
    assert Counter(pair for run in clipped for pair in run_pairs(run)) == Counter(
        pair for run in left for pair in run_pairs(run)
    )


@pytest.mark.parametrize("kind", ["target_reuse", "competing_placement"])
def test_conflicts_are_computed_before_segmenting_original_placements(kind):
    first = edge("A", "one", "P", 0, 20, 0, occurrence="original", hypothesis="h1")
    second = (edge("A", "two", "P", 40, 60, 15, occurrence="original", hypothesis="h2")
              if kind == "target_reuse" else
              edge("A", "two", "P", 15, 35, 40, occurrence="original", hypothesis="h2"))
    left = [replace(run, source_block_id="original-block") for run in (first, second)]
    expected = Counter(pair for run in left for pair in run_pairs(run))
    result = reconcile_tracks(left, [])
    divided = reconcile_tracks([p for run in reversed(left) for p in subdivide(run, 10)], [])
    assert result.projection_issues == divided.projection_issues
    assert result.projection_segments == divided.projection_segments
    assert {issue.kind for issue in result.projection_issues} == {kind}
    assert {issue.source_block_id for issue in result.projection_issues} == {"original-block"}
    cuts = apply_placement_conflicts(left, index_issues(result.projection_issues))
    clean, contested = Counter(), Counter()
    for run in cuts:
        # Copies, hypotheses and observations remain unchanged on both sides of each cut.
        assert (run.copy_id, run.hypothesis_id, run.source_anchor_id) in {
            (row.copy_id, row.hypothesis_id, row.source_anchor_id) for row in left
        }
        output = contested if run.current_edge_barrier_status == "ambiguous" else clean
        output.update(run_pairs(run))
    assert clean + contested == expected and sum(contested.values()) == 10
    assert occurrence_pairs(result) == occurrence_pairs(divided) == clean


def test_inherited_ambiguity_requires_spatial_evidence_to_narrow():
    block = NodeBlock("a", "A", "q", 0, 30, "complex", "ambiguous")
    run = edge("A", "a", "P", 0, 30, 0, strand="-", occurrence="original", hypothesis="original")
    assert [row.inherited_barrier_status for row in LocalEvidence().inherit(run, block)] == ["ambiguous"]
    local = LocalEvidence((
        replace(block, start=0, end=10, classification="left_only", mapping_status="unique"),
        replace(block, start=10, end=20),
    ))
    parts = list(local.inherit(run, block))
    assert [(p.child_start, p.child_end, p.parent_start, p.parent_end, p.inherited_barrier_status)
            for p in parts] == [(0, 10, 20, 30, ""), (10, 30, 0, 20, "ambiguous")]
    assert {p.hypothesis_id for p in parts} == {"original"}
    explicit = replace(run, inherited_barrier_status="ambiguous", inherited_barrier_reason="upstream evidence")
    assert all(row.inherited_barrier_status == "ambiguous" for row in local.inherit(explicit, block))


def test_saved_tree_closes_local_conflicts_and_keeps_families_shard_invariant(tmp_path):
    tree = tmp_path / "tree.nwk"
    node_map = tmp_path / "nodes.tsv"
    tree.write_text("((A,B)N,C)P;\n")
    node_map.write_text("A\tA\nB\tB\nC\tC\nN\tN\nP\tP\n")
    seeds = tmp_path / "seeds"
    seeds.mkdir()
    (seeds / "leaf_blocks.tsv").write_text(
        "leaf\tblock_id\tchrom\tstart\tend\tstrand\tcopy_id\tstatus\tsource\n"
        "A\ta\tq\t0\t70\t+\t1\tunique\tseed\n"
        "B\tb\tq\t0\t70\t+\t1\tunique\tseed\n"
        "C\tc\tq\t0\t30\t+\t1\tunique\tseed\n"
    )
    mappings = {
        ("A", "N"): [
            edge("A", "a", "N", 0, 30, 0, target="n"),
            edge("A", "a", "N", 40, 50, 0, target="n", occurrence="a2", copy="2"),
            edge("A", "a", "N", 60, 70, 20, target="n", occurrence="a2", copy="2"),
        ],
        ("B", "N"): [
            edge("B", "b", "N", 0, 30, 0, target="n"),
            edge("B", "b", "N", 40, 70, 0, target="n", occurrence="b2", copy="2"),
        ],
        ("N", "P"): [edge("N", "saved-N", "P", 0, 30, 0, chrom="n", strand="-", occurrence="saved-occ")],
        ("C", "P"): [edge("C", "c", "P", 0, 30, 0)],
    }
    snapshots = []
    for variant in ("whole", "shards", "subdivided"):
        descriptors = []
        for (child, parent), runs in mappings.items():
            prefix = f"{variant}-{child}-{parent}"
            spec = {"child": child, "parent": parent, "format": "edge-tsv"}
            if variant == "shards":
                paths = [f"{prefix}-1.tsv", f"{prefix}-2.tsv"]
                for name, shard in zip(paths, (runs[1::2], runs[::2]), strict=True):
                    write_edge_mapping_runs(tmp_path / name, list(reversed(shard)))
                spec["paths"] = paths
            else:
                spec["path"] = f"{prefix}.tsv"
                data = runs if variant == "whole" else [part for raw in runs for part in subdivide(raw, 2)]
                write_edge_mapping_runs(tmp_path / spec["path"], data)
            descriptors.append(spec)
        manifest = tmp_path / f"{variant}.json"
        manifest.write_text(json.dumps({"edges": descriptors}))
        out = tmp_path / variant
        run_tree(tree_path=tree, node_map_path=node_map, leaf_blocks=seeds, output_dir=out,
                 config=RunTreeConfig(backend="saved", saved_edges=str(manifest), copy_id_scope="global",
                                      reconciliation_policy="block-aware", compact_ancestry=variant == "shards"))
        summaries = read_node_blocks(out / "nodes/N/blocks.tsv")
        assert [(b.start, b.end, b.classification) for b in summaries] == [(0, 30, "duplication_conflict")]
        final = out / "downward"
        pieces = rows(final / "pieces.tsv")
        for node in ("N", "P"):
            assert sorted((int(r["start"]), int(r["end"]), r["family_eligible"]) for r in pieces if r["node"] == node) == [
                (0, 10, "yes"), (10, 20, "no"), (20, 30, "yes"),
            ]
        support = rows(final / "edge_support.tsv")
        root_edges = [r for r in support if r["parent_node"] == "P"]
        assert {r["family_link"] for r in root_edges if int(r["parent_start"]) < 10} == {"yes"}
        assert {r["family_link"] for r in root_edges if 10 <= int(r["parent_start"]) < 20} == {"no"}
        assert {r["family_link"] for r in root_edges if 20 <= int(r["parent_start"])} == {"yes"}
        assert not rows(final / "unresolved.tsv")
        for (child, parent), original in mappings.items():
            finalized_rows = read_edge_mapping_runs(final / "nodes" / child / "parent_edge_runs.tsv")
            assert Counter(pair for row in finalized_rows for pair in run_pairs(row)) == Counter(
                pair for row in original for pair in run_pairs(row)
            ), (child, parent)
        upper = [r for r in root_edges if r["child_node"] == "N"]
        assert {r["source_block_id"] for r in upper} == {"saved-N"}
        assert {r["child_occurrence_id"] for r in upper} == {"saved-occ"}
        assert {r["inherited_barrier_status"] for r in upper if r["family_link"] == "no"} == {"duplicated"}
        root_pieces = [r for r in pieces if r["node"] == "P"]
        assert len({r["family_id"] for r in root_pieces}) == 3
        projected = Counter(
            (r["leaf"], r["chrom"], r["start"] + i, r["node_start"] + (i if r["strand"] == "+" else
             r["end"] - r["start"] - 1 - i), r["copy_id"], r["status"])
            for p in root_pieces for r in get_descendant_occurrences(out, "P", p["piece_id"])
            for i in range(r["end"] - r["start"])
        )
        snapshots.append((pieces, rows(final / "families.tsv"), projected))
    assert snapshots[0] == snapshots[1] == snapshots[2]


@pytest.mark.parametrize("current_conflict", [False, True])
def test_runner_localizes_piecewise_inheritance_before_status_and_hypotheses(tmp_path, monkeypatch, current_conflict):
    tree = tmp_path / "tree.nwk"
    node_map = tmp_path / "nodes.tsv"
    tree.write_text("((A,B)N,C)P;\n")
    node_map.write_text("A\tA\nB\tB\nC\tC\nN\tN\nP\tP\n")
    seeds = tmp_path / "seeds"
    seeds.mkdir()
    (seeds / "leaf_blocks.tsv").write_text(
        "leaf\tblock_id\tchrom\tstart\tend\tstrand\tcopy_id\tstatus\tsource\n"
        + "".join(f"{node}\t{node.lower()}\tchrQ\t0\t30\t+\t1\tunique\tfixture\n" for node in "ABC")
    )
    mappings = {
        ("A", "N"): [
            edge("A", "a", "N", 0, 30, 0, chrom="chrQ", target="chrQ"),
            edge("A", "a", "N", 10, 20, 100, chrom="chrQ", target="other",
                 copy="", status="ambiguous", hypothesis="local-alternative"),
        ],
        ("B", "N"): [edge("B", "b", "N", 0, 30, 0, chrom="chrQ", target="chrQ")],
        ("N", "P"): [edge("N", "n", "P", 0, 30, 0, chrom="chrQ", target="p")],
        ("C", "P"): [edge("C", "c", "P", 0, 30, 0, chrom="chrQ", target="p")],
    }
    manifest = tmp_path / "edges.json"
    descriptors = []
    for (child, parent), runs in mappings.items():
        name = f"{child}-{parent}.tsv"
        write_edge_mapping_runs(tmp_path / name, runs)
        descriptors.append({"child": child, "parent": parent, "format": "edge-tsv", "path": name})
    manifest.write_text(json.dumps({"edges": descriptors}))

    native = object.__new__(psl_extract.HalPslPiecewiseExtractor)
    native.parent_map = {"A": "N", "B": "N", "N": "P", "C": "P"}
    native.hal_path = tmp_path / "unused.hal"
    native.hal_liftover = "mock-liftover"
    monkeypatch.setattr(native, "identity", lambda: {"backend": "mock-piecewise"})
    monkeypatch.setattr(native, "tool_versions", dict)
    extract_piecewise = native.extract

    def extract(child, parent, child_genome, parent_genome, blocks, **kwargs):
        if parent == "N":
            return EdgeExtractionResult(tuple(mappings[child, parent]), (), "fixture", {}, ())
        return extract_piecewise(child, parent, child_genome, parent_genome, blocks, **kwargs)

    def captured_psl(command, *, cwd, **kwargs):
        assert command[0] == "mock-liftover"
        captured = []
        for line in (Path(cwd) / "child.bed").read_text().splitlines():
            chrom, start, end, block, *_ = line.split("\t")
            if chrom == "chrQ":
                captured.append(_psl(block, int(start), int(end), int(start), int(end), target="p"))
                if current_conflict and command[3] == "N":
                    captured.append(_psl(block, 10, 20, 100, 110, target="additional"))
        (Path(cwd) / "parent.psl").write_text("\n".join(captured) + "\n")
        return SimpleNamespace(returncode=0, stdout="", stderr="")

    monkeypatch.setattr(native, "extract", extract)
    monkeypatch.setattr(psl_extract.subprocess, "run", captured_psl)
    monkeypatch.setattr(runner, "inspect_hal", lambda *args, **kwargs: {"parent_map": native.parent_map})
    build_extractor = runner._build_extractor
    monkeypatch.setattr(runner, "_build_extractor", lambda config: native if config.hal else build_extractor(config))
    accepted_by_backend = []
    for config in (
        RunTreeConfig(backend="saved", saved_edges=str(manifest), reconciliation_policy="block-aware"),
        RunTreeConfig(backend="hal-psl-piecewise", hal=str(native.hal_path), reconciliation_policy="block-aware"),
    ):
        out = tmp_path / config.backend
        run_tree(tree_path=tree, node_map_path=node_map, leaf_blocks=seeds, output_dir=out, config=config)
        child = next(b for b in read_node_blocks(out / "nodes/N/blocks.tsv") if b.chrom == "chrQ")
        assert (child.start, child.end, child.mapping_status) == (0, 30, "ambiguous")
        native_conflict = bool(config.hal and current_conflict)
        edge_runs = read_edge_mapping_runs(out / "nodes/P/left_edge_runs.tsv")
        expected_pairs = Counter(("p", pos, pos) for pos in range(30))
        if native_conflict:
            expected_pairs.update(("additional", pos, pos + 90) for pos in range(10, 20))
        for observed in (edge_runs, read_edge_mapping_runs(out / "downward/nodes/N/parent_edge_runs.tsv")):
            assert Counter(
                (row.parent_chrom, pos, row.parent_start + (pos - row.child_start))
                for row in observed for pos in range(row.child_start, row.child_end)
            ) == expected_pairs
        accepted = [(r.child_start, r.child_end) for r in edge_runs if accepted_mapping(r)]
        assert accepted == ([] if native_conflict else [(0, 10), (20, 30)])
        if not native_conflict:
            assert [(b.start, b.end) for b in read_node_blocks(out / "nodes/P/blocks.tsv")] == [(0, 30)]
        eligible_support = [r for r in rows(out / "downward/edge_support.tsv")
                            if r["child_node"] == "N" and r["family_link"] == "yes"]
        assert sum(int(r["child_end"]) - int(r["child_start"]) for r in eligible_support) == (
            0 if native_conflict else 20
        )
        unresolved = rows(out / "downward/unresolved.tsv")
        assert sum(int(r["child_end"]) - int(r["child_start"]) for r in unresolved if r["child_node"] == "N") == (
            40 if native_conflict else 10
        )
        if config.hal:
            if native_conflict:
                assert all(row.hypothesis_id and row.current_edge_barrier_status == "ambiguous" for row in edge_runs)
            else:
                assert {row.hypothesis_id for row in edge_runs} == {""}
                assert [(row.child_start, row.child_end, row.status) for row in edge_runs] == [
                    (0, 10, "unique"), (10, 20, "ambiguous"), (20, 30, "unique"),
                ]
                assert {row.projection_copy_id for row in edge_runs} == {"1"}
                assert [row.copy_id for row in edge_runs] == ["1", "", "1"]
            provenance = json.loads((out / "nodes/P/left_psl_provenance.json").read_text())
            primary = next(s for s in provenance["block_states"] if s["child_block_id"] == child.block_id)
            assert primary["raw_mapping_outcome"] == ("ambiguous" if native_conflict else "unique")
            assert primary["effective_status"] == "ambiguous"
        accepted_by_backend.append(accepted)
    if not current_conflict:
        assert accepted_by_backend == [[(0, 10), (20, 30)]] * 2
