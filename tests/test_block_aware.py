import csv
import json
from collections import Counter
from dataclasses import asdict, replace
from pathlib import Path
from types import SimpleNamespace

import pytest

from tree_synteny.ancestry import get_descendant_occurrences
from tree_synteny.block_inputs import normalize_edge_runs, read_source
from tree_synteny.cli import main
from tree_synteny.downward import (
    _close_compact_boundary_partitions,
    _structural_cuts,
    close_boundary_partitions,
    refine_tree,
)
from tree_synteny.families import export_descendants, export_finalized_evidence
from tree_synteny.io import (
    read_leaf_occurrences,
    read_node_blocks,
    read_parent_runs,
    write_edge_mapping_runs,
)
from tree_synteny.models import EdgeMappingRun, NodeBlock
from tree_synteny.projection import RefinedPieces
from tree_synteny.reconcile import ReconcileConfig, reconcile_node
from tree_synteny.runner import CheckpointError, RunTreeConfig, run_tree
from tree_synteny.source_diagnostic import read_source_psl
from tree_synteny.utils import accepted_mapping


def rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def psl(chrom, target, *, reverse=False):
    qstarts = list(range(0, 80, 8))
    tstarts = list(range(20, 100, 8))
    q0, q1 = (1000 - 78, 1000) if reverse else (0, 78)
    fields = (60, 0, 0, 0, 9, 18, 9, 18, "-" if reverse else "+", chrom, 1000, q0, q1,
              target, 1000, 20, 98, 10, "6," * 10, ",".join(map(str, qstarts)) + ",",
              ",".join(map(str, tstarts)) + ",")
    return "\t".join(map(str, fields)) + "\n"


def test_saved_coarse_psl_keeps_all_short_components_and_reverse_pairs(tmp_path):
    for name, reverse in (("A", True), ("B", False)):
        (tmp_path / f"{name}.psl").write_text(psl(name, "p", reverse=reverse))
        (tmp_path / f"{name}.json").write_text(json.dumps({"format": "psl", "path": f"{name}.psl"}))
    prefix = tmp_path / "comparison"
    assert main(["reconcile-node", "--parent-node", "P", "--left-node", "A", "--right-node", "B",
                 "--left-source", str(tmp_path / "A.json"), "--right-source", str(tmp_path / "B.json"),
                 "--output-prefix", str(prefix), "--max-merge-gap", "2", "--max-child-gap", "2"]) == 0
    blocks = rows(tmp_path / "comparison.blocks.tsv")
    assert blocks == rows(tmp_path / "comparison.final_blocks.tsv")
    assert [(b["parent_start"], b["parent_end"]) for b in blocks] == [("20", "98")]
    occurrences = rows(tmp_path / "comparison.occurrences.tsv")
    assert len(occurrences) == 20
    assert {(int(row["start"]), int(row["end"]), int(row["anc_start"]), int(row["anc_end"]), row["strand"])
            for row in occurrences if row["species"] == "A"} == {
        (994 - i * 8, 1000 - i * 8, 20 + i * 8, 26 + i * 8, "-") for i in range(10)
    }


def test_chain_net_keeps_nested_fill_and_exact_pairs(tmp_path):
    (tmp_path / "A.chain").write_text(
        "chain 100 P 1000 + 100 160 A 1000 + 10 70 1\n20 20 20\n20\n\n"
        "chain 80 Q 1000 + 20 30 A 1000 - 950 960 2\n10\n\n"
        "chain 20 P 1000 + 200 220 A 1000 + 400 420 3\n20\n"
    )
    (tmp_path / "A.net").write_text(
        "net A 1000\n fill 10 60 P + 100 60 id 1 ali 40 type top\n"
        "  gap 30 20 P + 120 20\n   fill 40 10 Q - 20 10 id 2 ali 10 type inv\n"
    )
    blocks, runs, _ = read_source({"format": "chain-net", "path": "A.net", "chains": "A.chain"},
                                   tmp_path, "A", "P")
    assert len(blocks) == 2
    assert [(r.child_start, r.child_end, r.parent_start, r.parent_end, r.strand)
            for r in sorted(runs, key=lambda r: r.child_start)] == [
        (10, 30, 100, 120, "+"), (40, 50, 20, 30, "-"), (50, 70, 140, 160, "+"),
    ]
    nested = next(r for r in runs if r.parent_chrom == "Q")
    provenance = json.loads(nested.command)
    assert provenance["parent_fill"] == next(r.child_block_id for r in runs if r.parent_chrom == "P")
    assert provenance["gap"] == [30, 50]


def test_chain_net_retains_chain_until_its_last_fill(tmp_path):
    (tmp_path / "A.chain").write_text("chain 100 P 1000 + 100 160 A 1000 + 10 70 1\n20 20 20\n20\n")
    (tmp_path / "A.net").write_text("net A 1000\n fill 10 20 P + 100 20 id 1 ali 20\n"
                                  " fill 50 20 P + 140 20 id 1 ali 20\n")
    blocks, runs, _ = read_source({"format": "chain-net", "path": "A.net", "chains": "A.chain"},
                                  tmp_path, "A", "P")
    assert len(blocks) == 2
    assert {(row.child_start, row.parent_start) for row in runs} == {(10, 100), (50, 140)}


def edge(child, block, parent, c0, c1, p0, *, chrom="q", target="p", strand="+",
         copy="1", status="unique", hypothesis="", occurrence=None):
    return EdgeMappingRun(child, block, occurrence or block, chrom, c0, c1, parent, target,
                          p0, p0 + c1 - c0, strand, copy, status,
                          f"{child}/{block}/{chrom}/{c0}/{target}/{p0}/{copy}",
                          hypothesis_id=hypothesis)


def subdivide(run, count):
    length = run.parent_end - run.parent_start
    assert 1 <= count <= length
    for index in range(count):
        begin, end = index * length // count, (index + 1) * length // count
        width = end - begin
        parent_start = run.parent_start + begin
        child_start = run.child_start + begin if run.strand == "+" else run.child_end - end
        yield replace(run, child_start=child_start, child_end=child_start + width,
                      parent_start=parent_start, parent_end=parent_start + width,
                      source_anchor_id=f"{run.source_anchor_id}:{index}")


def reconcile_tracks(left, right, **config):
    return reconcile_node(
        [run.to_parent_mapped_run() for run in left], [run.to_parent_mapped_run() for run in right],
        parent_node="P", left_node="A", right_node="B",
        config=ReconcileConfig(block_aware=True, **config),
    )


def coordinate_pairs(node, chrom, c0, c1, target, p0, p1, strand, copy, status):
    for p in range(p0, p1):
        c = c0 + p - p0 if strand == "+" else c1 - 1 - (p - p0)
        yield node, chrom, c, target, p, strand, copy, status


def run_pairs(run, p0=None, p1=None):
    return (
        pair for pair in coordinate_pairs(run.child_node, run.child_chrom, run.child_start,
            run.child_end, run.parent_chrom, run.parent_start, run.parent_end, run.strand,
            run.copy_id, run.status)
        if (p0 is None or pair[4] >= p0) and (p1 is None or pair[4] < p1)
    )


def occurrence_pairs(result):
    return Counter(pair for row in result.occurrences for pair in coordinate_pairs(
        row.child_node, row.chrom, row.start, row.end, row.anc_chrom, row.anc_start,
        row.anc_end, row.strand, row.copy_id, row.status))


def stable_tracks(classification, strand):
    first = edge("A", "a", "P", 100, 200, 0, strand=strand)
    second = edge("B", "b", "P", 0, 100, 0)
    if classification == "duplication_conflict":
        other_copy = edge("A", "a", "P", 300, 400, 0, strand=strand,
                          occurrence="copy-two", copy="2", status="duplicated")
        return [first, other_copy], [second]
    if classification in {"ambiguous", "complex"}:
        first = replace(first, status="ambiguous", copy_id="", hypothesis_id="first")
        alternative = replace(first, child_start=300, child_end=400, hypothesis_id="second",
                              source_anchor_id="alternative")
        if classification == "ambiguous":
            second = replace(second, status="ambiguous", copy_id="", hypothesis_id="right")
        return [first, alternative], [second]
    if classification == "inherited_duplication":
        return [replace(first, status="duplicated", copy_id="", hypothesis_id="inherited",
                        raw_mapping_outcome="unique", inherited_barrier_status="duplicated",
                        inherited_barrier_reason="descendant duplication")], [second]
    return [first], [second]


@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("kind", [
    "shared_consistent", "duplication_conflict", "ambiguous", "complex", "inherited_duplication",
])
def test_stable_topology_is_invariant_to_component_subdivision(kind, strand):
    original_left, original_right = stable_tracks(kind, strand)
    originals = original_left + original_right
    expected_pairs = Counter(pair for run in originals for pair in run_pairs(run))
    expected_occurrences = Counter(pair for run in originals if accepted_mapping(run) for pair in run_pairs(run))
    classification = "duplication_conflict" if kind == "inherited_duplication" else kind
    for n in (1, 2, 10, 100):
        for left_count, right_count in sorted({(n, 1), (1, n), (n, n)}):
            left = [part for track in original_left for part in subdivide(track, left_count)]
            right = [part for track in original_right for part in subdivide(track, right_count)]
            result = reconcile_tracks(left, right)
            assert result == reconcile_tracks(list(reversed(left)), list(reversed(right)))
            assert [(b.parent_start, b.parent_end, b.classification) for b in result.blocks] == [
                (0, 100, classification),
            ]
            assert result.statistics["coarse_parent_blocks"] == 1
            assert result.statistics["covered_atomic_intervals"] == len(result.atomic_intervals) == n
            assert len(result.final_blocks) == 1
            assert len(result.conflicts) == (0 if kind == "shared_consistent" else n)
            assert {row.resolution for row in result.conflicts} <= {"unresolved"}
            records = {run.source_anchor_id: run for run in left + right}
            assert Counter(
                pair
                for atom in result.atomic_intervals
                for anchor in (atom.left_record_ids + "," + atom.right_record_ids).strip(",").split(",")
                for pair in run_pairs(records[anchor], atom.parent_start, atom.parent_end)
            ) == expected_pairs
            assert occurrence_pairs(result) == expected_occurrences
            assert Counter(row.source_anchor_id for row in result.occurrences) == Counter(
                run.source_anchor_id for run in left + right if accepted_mapping(run)
            )


@pytest.mark.parametrize("change", [
    "child_chromosome", "parent_chromosome", "orientation", "order", "block", "occurrence",
    "copy", "hypothesis", "track_entry_exit",
])
def test_structural_changes_survive_subdivision(change):
    first = edge("A", "a", "P", 100, 150, 0)
    second = edge("A", "a", "P", 150, 200, 50)
    right = edge("B", "b", "P", 0, 100, 0)
    changes = {
        "child_chromosome": {"child_chrom": "other-child"},
        "parent_chromosome": {"parent_chrom": "other-parent"},
        "orientation": {"strand": "-"},
        "order": {"child_start": 0, "child_end": 50},
        "block": {"child_block_id": "other-block"},
        "occurrence": {"child_occurrence_id": "other-occurrence"},
        "copy": {"copy_id": "2"},
        "hypothesis": {"hypothesis_id": "h2", "status": "ambiguous", "copy_id": ""},
        "track_entry_exit": {},
    }
    second = replace(second, **changes[change])
    if change == "hypothesis":
        first = replace(first, status="ambiguous", copy_id="", hypothesis_id="h1")
    left = [first, second]
    if change == "track_entry_exit":
        left.append(edge("A", "a", "P", 300, 350, 25, occurrence="other", copy="2", status="duplicated"))
    coarse = reconcile_tracks(left, [right])
    fine = reconcile_tracks(
        [part for row in reversed(left) for part in subdivide(row, 10)],
        list(reversed(list(subdivide(right, 100)))),
    )
    expected = [("p", 0, 50), ("p", 50, 100)]
    if change == "parent_chromosome":
        expected.insert(0, ("other-parent", 50, 100))
    if change == "track_entry_exit":
        expected = [("p", 0, 25), ("p", 25, 75), ("p", 75, 100)]
    for result in (coarse, fine):
        assert [(b.parent_chrom, b.parent_start, b.parent_end) for b in result.blocks] == expected
    assert occurrence_pairs(coarse) == occurrence_pairs(fine)


def test_inherited_status_does_not_create_a_projection_segment():
    first = edge("A", "a", "P", 0, 50, 0)
    second = replace(edge("A", "a", "P", 50, 100, 50),
                     inherited_barrier_status="duplicated", status="duplicated")
    result = reconcile_tracks([first, second], [edge("B", "b", "P", 0, 100, 0)])
    assert len(result.blocks) == 1
    assert [(a.parent_start, a.parent_end, a.classification) for a in result.atomic_intervals] == [
        (0, 50, "shared_consistent"), (50, 100, "duplication_conflict"),
    ]


def test_implicit_alternative_identity_does_not_follow_component_endpoints():
    left = [
        edge("A", "a", "P", 0, 100, 0),
        edge("A", "a", "P", 0, 100, 1000),
    ]
    right = [edge("B", "b", "P", 0, 100, 0)]
    normalized = normalize_edge_runs(left)
    subdivided = normalize_edge_runs([part for run in reversed(left) for part in subdivide(run, 100)])
    assert {run.hypothesis_id for run in normalized} == {run.hypothesis_id for run in subdivided}
    assert all(not accepted_mapping(run) and run.copy_id == "1" for run in subdivided)
    assert [(b.parent_start, b.parent_end) for b in reconcile_tracks(subdivided, right).blocks] == [
        (0, 100), (1000, 1100),
    ]


def test_chain_net_internal_gap_is_only_refined_when_requested(tmp_path):
    for child in ("A", "B"):
        (tmp_path / f"{child}.chain").write_text(
            f"chain 100 p 20000 + 100 9180 {child} 20000 + 0 9080 1\n40 9000 9000\n40\n"
        )
        (tmp_path / f"{child}.net").write_text(
            f"net {child} 20000\n fill 0 9080 p + 100 9080 id 1 ali 80 type top\n"
        )
        (tmp_path / f"{child}.json").write_text(json.dumps({
            "format": "chain-net", "path": f"{child}.net", "chains": f"{child}.chain",
        }))
    commands = [
        "reconcile-node", "--parent-node", "P", "--left-node", "A", "--right-node", "B",
        "--left-source", str(tmp_path / "A.json"), "--right-source", str(tmp_path / "B.json"),
        "--max-merge-gap", "5000", "--max-child-gap", "5000",
    ]
    for policy, blocks in (("inherited", [("100", "9180")]),
                           ("bounded", [("100", "140"), ("9140", "9180")])):
        prefix = tmp_path / policy
        options = ["--block-gap-policy", policy] if policy == "bounded" else []
        assert main([*commands, "--output-prefix", str(prefix), *options]) == 0
        assert [(r["parent_start"], r["parent_end"]) for r in rows(prefix.with_suffix(".blocks.tsv"))] == blocks
        assert {(r["anc_start"], r["anc_end"]) for r in rows(prefix.with_suffix(".occurrences.tsv"))} == {
            ("100", "140"), ("9140", "9180"),
        }
        assert len(rows(prefix.with_suffix(".left_mapping_evidence.tsv"))) == 2
        assert [
            (row["parent_start"], row["parent_end"]) for row in rows(prefix.with_suffix(".parent_gaps.tsv"))
        ] == ([("140", "9140")] if policy == "inherited" else [])
        summary = json.loads(prefix.with_suffix(".summary.json").read_text())
        assert summary["parameters"]["block_gap_policy"] == policy
        assert summary["counts"]["coarse_blocks"] == len(blocks)
        assert summary["counts"]["atomic_intervals"] == 2


def test_global_copy_mismatch_stays_unresolved_across_components():
    left = edge("A", "a", "P", 0, 100, 0, copy="known-A")
    right = edge("B", "b", "P", 0, 100, 0, copy="known-B")
    result = reconcile_tracks(list(subdivide(left, 10)), [right], copy_id_scope="global")
    assert len(result.blocks) == 1
    assert result.blocks[0].classification == "duplication_conflict"
    assert {row.conflict_type for row in result.conflicts} == {"duplication_conflict"}
    assert {row.copy_id for row in result.occurrences} == {"known-A", "known-B"}


def test_child_gap_limit_is_independent_of_the_parent_gap_limit():
    left = [edge("A", "a", "P", 0, 20, 0), edge("A", "a", "P", 8020, 8040, 20)]
    right = [edge("B", "b", "P", 0, 40, 0)]
    assert len(reconcile_tracks(left, right).blocks) == 1
    result = reconcile_tracks(left, right, block_gap_policy="bounded", max_merge_gap=10000, max_child_gap=5000)
    assert [(b.parent_start, b.parent_end) for b in result.blocks] == [(0, 20), (20, 40)]


def test_temporary_gap_does_not_drop_the_inherited_duplication_barrier():
    (track,), right = stable_tracks("inherited_duplication", "-")
    left = [
        replace(track, child_start=170, parent_end=30, source_anchor_id="before-gap"),
        replace(track, child_end=130, parent_start=70, source_anchor_id="after-gap"),
    ]
    result = reconcile_tracks(left, right)
    block, = result.blocks
    assert (block.parent_start, block.parent_end, block.classification) == (0, 100, "duplication_conflict")
    assert [(atom.parent_start, atom.parent_end, atom.classification) for atom in result.atomic_intervals] == [
        (0, 30, "duplication_conflict"), (30, 70, "right_only"), (70, 100, "duplication_conflict"),
    ]
    assert [(row.anc_start, row.anc_end, row.status, row.copy_id)
            for row in result.occurrences if row.child_side == "left"] == [
        (0, 30, "duplicated", ""), (70, 100, "duplicated", ""),
    ]
    assert not result.parent_gaps


@pytest.mark.parametrize(("fixture", "components", "chromosomes"), [
    ("anc3_chr1026.psl", 96, 1),
    ("chromosome_switch.psl", 9, 2),
])
def test_saved_capture_preserves_structural_splits_and_exact_evidence(fixture, components, chromosomes):
    capture = Path(__file__).parent / "fixtures" / "block_aware" / fixture
    left = [
        edge("A", block, "P", pair.q_start, pair.q_end, pair.t_start,
             chrom=pair.q_name, target=pair.t_name, strand=pair.relative_orientation)
        for block, records in read_source_psl(capture).items()
        for record in records for pair in record.components
    ]
    assert len(left) == components
    result = reconcile_tracks(left, [])
    subdivided = reconcile_tracks([
        piece for run in reversed(left)
        for piece in subdivide(run, min(run.parent_end - run.parent_start, 3))
    ], [])
    assert len({block.parent_chrom for block in result.blocks}) == chromosomes
    coarse = [(b.parent_chrom, b.parent_start, b.parent_end, b.classification) for b in result.blocks]
    assert coarse == [(b.parent_chrom, b.parent_start, b.parent_end, b.classification)
                      for b in subdivided.blocks]
    assert 1 < len(result.blocks) < len(result.atomic_intervals) < len(subdivided.atomic_intervals)
    # The capture's reused target bases remain in the exact evidence, outside
    # the uniquely projectable occurrence rows.
    excluded = {(issue.parent_chrom, base) for issue in result.projection_issues if issue.kind == "target_reuse"
                for base in range(issue.start, issue.end)}
    assert occurrence_pairs(result) == occurrence_pairs(subdivided) == Counter(
        pair for run in left for pair in run_pairs(run) if (pair[3], pair[4]) not in excluded
    )


def test_saved_parent_runs_keep_distinct_copy_tracks():
    examples = Path(__file__).resolve().parents[1] / "examples"
    left = read_parent_runs(examples / "childA.to_parent.tsv")
    right = read_parent_runs(examples / "childB.to_parent.tsv")
    result = reconcile_node(left, right, parent_node="avianAncestor", left_node="childA", right_node="childB")
    duplicate = next(block for block in result.blocks if block.classification == "duplication_conflict")
    assert (duplicate.parent_start, duplicate.parent_end) == (5300, 5400)
    assert {(row.chrom, row.start, row.end, row.copy_id) for row in result.occurrences
            if row.block_id == duplicate.block_id and row.child_side == "left"} == {
        ("chr7", 2000, 2100, "1"), ("chr9", 3000, 3100, "2"),
    }


def test_duplicate_exact_evidence_preserves_component_multiplicity():
    left = edge("A", "a", "P", 0, 100, 0)
    repeated = replace(left, source_anchor_id="second-observation")
    result = reconcile_tracks(list(subdivide(left, 10)) + [repeated], [])
    assert len(result.blocks) == 1
    assert occurrence_pairs(result) == Counter(pair for run in (left, repeated) for pair in run_pairs(run))


@pytest.mark.parametrize("kind", ["duplication_conflict", "complex", "disjoint_support"])
def test_coarse_groups_keep_exact_links_without_unsupported_family_equivalence(tmp_path, kind):
    tree, node_map = tmp_path / "tree", tmp_path / "node-map"
    tree.write_text("(A,B)P;\n")
    node_map.write_text("A\tA\nB\tB\nP\tP\n")
    seeds = tmp_path / "seeds"
    seeds.mkdir()
    (seeds / "leaf_blocks.tsv").write_text(
        "leaf\tblock_id\tchrom\tstart\tend\tstrand\tcopy_id\tstatus\tsource\n"
        "A\ta\tq\t0\t400\t+\t1\tunique\tseed\n"
        "B\tb\tq\t0\t120\t+\t1\tunique\tseed\n"
    )
    if kind == "disjoint_support":
        left = [edge("A", "a", "P", 0, 10, 0), edge("A", "a", "P", 90, 100, 90)]
        right = [edge("B", "b", "P", 20, 30, 20), edge("B", "b", "P", 110, 120, 110)]
        region = (20, 100)
    else:
        originals, sibling = stable_tracks(kind, "-")
        left = [part for run in originals for part in subdivide(run, 10)]
        right = list(subdivide(sibling[0], 2))
        region = (0, 100)
    manifest = tmp_path / "edges.json"
    manifest.write_text(json.dumps({"edges": [
        {"child": child, "parent": "P", "format": "edge-tsv", "path": f"{child}.tsv"}
        for child in ("A", "B")
    ]}))
    for child, runs in (("A", left), ("B", right)):
        write_edge_mapping_runs(tmp_path / f"{child}.tsv", list(reversed(runs)))
    config = RunTreeConfig(backend="saved", saved_edges=str(manifest), reconciliation_policy="block-aware")
    snapshots = []
    for compact in (False, True):
        out = tmp_path / ("compact" if compact else "explicit")
        args = {"tree_path": tree, "node_map_path": node_map, "leaf_blocks": seeds, "output_dir": out}
        run_tree(**args, config=replace(config, compact_ancestry=compact))
        stats = json.loads((out / "nodes/P/summary.json").read_text())["node_statistics"]
        if kind != "disjoint_support":
            assert stats["coarse_parent_blocks"] == 1
            assert stats["covered_atomic_intervals"] == 10
        root_piece = next(block for block in read_node_blocks(out / "downward/nodes/P/blocks.tsv")
                          if (block.start, block.end) == region)
        output = get_descendant_occurrences(out, "P", root_piece.block_id)
        assert Counter(pair for row in output for pair in coordinate_pairs(
            row["leaf"], row["chrom"], row["start"], row["end"], row["node_chrom"], row["node_start"],
            row["node_end"], row["strand"], row["copy_id"], row["status"]
            if kind != "complex" else "unique")) == Counter(
                pair for run in left + right if accepted_mapping(run) for pair in run_pairs(run, *region)
            )
        if kind == "complex":
            assert {row["status"] for row in output} == {"ambiguous"}
        if not compact:
            explicit = read_leaf_occurrences(out / "downward/nodes/P/leaf_occurrences.tsv")
            assert Counter(tuple(row.values()) for row in output) == Counter(
                tuple(asdict(row).values()) for row in explicit if row.block_id == root_piece.block_id
            )
        supported = [r for r in rows(out / "downward/edge_support.tsv")
                     if r["parent_piece_id"] == root_piece.block_id]
        assert supported and {r["family_link"] for r in supported} == {"no"}
        for support in supported:
            start, end = int(support["parent_start"]), int(support["parent_end"])
            assert any(
                run.child_node == support["child_node"] and run.parent_start <= start < end <= run.parent_end
                for run in left + right
            )
        unresolved = rows(out / "downward/unresolved.tsv")
        assert len(unresolved) == (len(left) if kind == "complex" else 0)
        assert all(row["hypothesis_id"] and not row["copy_id"] for row in unresolved)
        output_path = out / "descendants.tsv"
        export_descendants(out, output_path)
        assert not any(row["piece_id"] == root_piece.block_id for row in rows(output_path))
        snapshots.append((output, (out / "downward/families.tsv").read_bytes(), output_path.read_bytes()))
    assert snapshots[0] == snapshots[1]


def test_block_gap_policy_and_checkpoint_schema_control_resume(tmp_path):
    examples = Path(__file__).resolve().parents[1] / "examples/pilot_tree"
    out = tmp_path / "run"
    command = [
        "run-tree", "--tree", str(examples / "pilot.nwk"), "--node-map", str(examples / "node-map.tsv"),
        "--leaf-blocks", str(examples / "leaf-blocks"), "--backend", "fake",
        "--fake-mappings", str(examples / "fake-edge-mappings.tsv"), "--output-dir", str(out),
        "--max-merge-gap", "5000", "--max-child-gap", "5000",
    ]
    assert main(command) == 0
    summary = json.loads((out / "run-summary.json").read_text())
    assert summary["identity"]["block_gap_policy"] == "inherited"
    assert summary["identity"]["max_merge_gap"] == summary["identity"]["max_child_gap"] == 5000
    assert main([*command, "--resume"]) == 0
    with pytest.raises(CheckpointError, match="stale checkpoint"):
        run_tree(tree_path=examples / "pilot.nwk", node_map_path=examples / "node-map.tsv",
                 leaf_blocks=examples / "leaf-blocks", output_dir=out,
                 config=RunTreeConfig(backend="fake", fake_mappings=str(examples / "fake-edge-mappings.tsv"),
                                      reconciliation_policy="block-aware", block_gap_policy="bounded",
                                      max_merge_gap=5000, max_child_gap=5000, resume=True))
    node_manifest = next((out / "nodes").glob("*/manifest.json"))
    old_manifest = json.loads(node_manifest.read_text())
    old_manifest["schema_version"] = "0.9.0"
    node_manifest.write_text(json.dumps(old_manifest))
    with pytest.raises(ValueError, match="incompatible ancestry checkpoint schema"):
        get_descendant_occurrences(out, old_manifest["node_id"], "example")
    finalized_manifest = out / "downward/manifest.json"
    old_manifest = json.loads(finalized_manifest.read_text())
    old_manifest["schema_version"] = "2"
    finalized_manifest.write_text(json.dumps(old_manifest))
    with pytest.raises(ValueError, match="incompatible finalized checkpoint schema"):
        export_descendants(out, tmp_path / "descendants.tsv")


def test_boundary_closure_on_a_second_accepted_copy_image():
    child = SimpleNamespace(blocks=(NodeBlock("child", "C", "q", 0, 100),))
    parent = SimpleNamespace(blocks=(
        NodeBlock("p1", "P", "p", 0, 50), NodeBlock("p2", "P", "p", 50, 100),
        NodeBlock("p3", "P", "p", 200, 300),
    ))
    first = edge("C", "child", "P", 0, 100, 0, copy="known1", occurrence="track1")
    second = edge("C", "child", "P", 0, 100, 200, copy="known2", occurrence="track2")
    packages = {"C": child, "P": parent}
    cuts = close_boundary_partitions(packages, {("P", "C"): (first, second)})
    assert cuts == {"C": {"child": {50}}, "P": {"p3": {250}}}
    alternative = replace(second, child_occurrence_id=first.child_occurrence_id, copy_id=first.copy_id)
    uncertain = normalize_edge_runs((first, alternative))
    assert len(uncertain) == 2 and all(r.hypothesis_id.startswith("C->P:") for r in uncertain)
    assert close_boundary_partitions(packages, {("P", "C"): uncertain}) == {"C": {}, "P": {}}


def test_refined_piece_index_preserves_half_open_overlaps_and_original_ids():
    pieces = (
        NodeBlock("a", "P", "chr", 0, 10), NodeBlock("b", "P", "chr", 10, 20),
        NodeBlock("c", "P", "chr", 20, 30), NodeBlock("z", "P", "chr", 10, 20),
    )
    index = RefinedPieces(pieces, [{"original_block_id": name} for name in ("original",) * 3 + ("other",)])
    assert tuple(index.overlaps("original", "chr", 10, 20)) == pieces[1:2]
    assert tuple(index.overlaps("original", "chr", 9, 21)) == pieces[:3]
    assert tuple(index.overlaps("original", "chr", 15, 15)) == ()
    assert tuple(index.overlaps("original", "other", 0, 30)) == ()
    assert tuple(index.overlaps("other", "chr", 10, 20)) == pieces[3:]


def test_compact_closure_preserves_structural_and_eligibility_only_cuts():
    packages = {
        "C": SimpleNamespace(blocks=(NodeBlock("child", "C", "q", 0, 100),)),
        "P": SimpleNamespace(blocks=(
            NodeBlock("p1", "P", "p", 0, 50), NodeBlock("p2", "P", "p", 50, 100),
            NodeBlock("p3", "P", "p", 200, 300), NodeBlock("p4", "P", "p", 400, 500),
        )),
    }
    edges = {("P", "C"): (
        edge("C", "child", "P", 0, 100, 0, copy="known1", occurrence="track1"),
        edge("C", "child", "P", 0, 100, 200, strand="-", copy="known2", occurrence="track2"),
        edge("C", "child", "P", 0, 100, 400, copy="", status="ambiguous", hypothesis="unknown"),
    )}
    # Position 50 also arrives from a structural endpoint through the first copy.
    eligibility = (("child", "q", 25), ("child", "q", 50))
    cuts, origins = close_boundary_partitions(
        packages, edges, with_origins=True, eligibility_cuts={"C": iter(eligibility)},
    )
    compact, structural = _close_compact_boundary_partitions(packages, edges, {"C": iter(eligibility)})
    assert cuts == compact == {"C": {"child": {25, 50}}, "P": {"p1": {25}, "p3": {250, 275}}}
    assert structural == {"C": {"child": {50}}, "P": {"p3": {250}}}
    assert {node: {block: points for block, points in by_block.items() if points}
            for node, by_block in _structural_cuts(packages, cuts, origins).items()} == structural


@pytest.mark.parametrize("hypothesis", ["", "alternative"])
def test_multilevel_saved_coordinates_family_identity_and_compact_parity(tmp_path, hypothesis):
    tree, node_map = tmp_path / "tree", tmp_path / "nodes"
    tree.write_text("((A,B)N,C)P;\n")
    node_map.write_text("A\tA\nB\tB\nC\tC\nN\tN\nP\tP\n")
    seeds = tmp_path / "seeds"
    seeds.mkdir()
    (seeds / "leaf_blocks.tsv").write_text(
        "leaf\tblock_id\tchrom\tstart\tend\tstrand\tcopy_id\tstatus\tsource\n"
        "A\ta\tq\t0\t30\t+\t1\tunique\tseed\n"
        "B\tb\tq\t0\t30\t+\t1\tunique\tseed\n"
        "B\tb_local\tu\t100\t120\t+\t1\tunique\tseed\n"
        "C\tc\tq\t0\t28\t+\t1\tunique\tseed\n"
    )
    mappings = {
        ("A", "N"): [edge("A", "a", "N", 0, 10, 20, strand="-"), edge("A", "a", "N", 20, 30, 0, strand="-")],
        ("B", "N"): [edge("B", "b", "N", 0, 10, 0), edge("B", "b", "N", 20, 30, 20),
                     edge("B", "b_local", "N", 100, 120, 100, chrom="u", target="local")],
        ("N", "P"): [edge("N", "ignored_source_id", "P", 0, 8, 20, chrom="p", strand="-",
                          status="ambiguous", copy="" if hypothesis else "1", hypothesis=hypothesis),
                     edge("N", "ignored_source_id", "P", 20, 30, 0, chrom="p", strand="-")],
        ("C", "P"): [edge("C", "c", "P", 0, 28, 0)],
    }
    manifest = tmp_path / "edges.json"
    manifest.write_text(json.dumps({"edges": [
        {"child": a, "parent": b, "format": "edge-tsv", "path": f"{a}-{b}.tsv"} for a, b in mappings
    ]}))
    params = {
        "backend": "saved",
        "saved_edges": str(manifest),
        "reconciliation_policy": "block-aware",
        "max_merge_gap": 12,
        "max_child_gap": 12,
        "min_block_length": 50,
    }
    payloads, occurrences = [], []
    for compact in (False, True):
        for (a, b), runs in mappings.items():
            write_edge_mapping_runs(tmp_path / f"{a}-{b}.tsv", list(reversed(runs)) if compact else runs)
        out = tmp_path / ("compact" if compact else "explicit")
        config = RunTreeConfig(**params, compact_ancestry=compact)
        args = {
            "tree_path": tree,
            "node_map_path": node_map,
            "leaf_blocks": seeds,
            "output_dir": out,
        }
        run_tree(**args, config=config)
        downward = out / "downward"
        export = out / "descendants.tsv"
        export_descendants(out, export)
        snapshot = {name: (downward / name).read_bytes() for name in ("families.tsv", "pieces.tsv")}
        run_tree(**args, config=replace(config, resume=True))
        assert snapshot == {name: (downward / name).read_bytes() for name in snapshot}
        if compact:
            verbose = {"breakpoints.json", "manifest.json", "edge_support.tsv", "unresolved.tsv", "unmapped.tsv",
                       "parent_edge_runs.tsv"}
            exact = {path.relative_to(downward): path.read_bytes() for path in downward.rglob("*")
                     if path.is_file() and path.name not in verbose}
            refine_tree(**{key: args[key] for key in ("tree_path", "node_map_path", "output_dir")},
                        compact_output=True)
            assert not any(downward.rglob("breakpoints.json"))
            assert exact == {name: (downward / name).read_bytes() for name in exact}
            export_descendants(out, export)
        payloads.append((snapshot, export.read_bytes()))
        root = read_node_blocks(downward / "nodes/P/blocks.tsv")
        lazy = [r for block in root for r in get_descendant_occurrences(out, "P", block.block_id)]
        if not compact:
            explicit = read_leaf_occurrences(downward / "nodes/P/leaf_occurrences.tsv")
            assert {tuple(r.values()) for r in lazy} == {tuple(asdict(r).values()) for r in explicit}
        else:
            assert not read_leaf_occurrences(downward / "nodes/P/leaf_occurrences.tsv")
        occurrences.append(lazy)
        e = rows(export)
        assert any(r["leaf"] == "B" and r["chrom"] == "u" for r in e)
        assert any(r["leaf"] == "A" and r["strand"] == "+" for r in e if r["node"] == "P")
        assert any(r["leaf"] == "B" and r["strand"] == "-" for r in e if r["node"] == "P")
        assert Counter((r["leaf"], r["start"], r["end"], r["node_start"], r["node_end"])
                       for r in lazy if r["leaf"] == "A" and r["status"] == "ambiguous") == (
            Counter() if hypothesis else Counter({("A", 22, 30, 20, 28): 1})
        )
        anchored = rows(downward / "families.tsv")
        assert any(r["scope"] == "clade" and r["anchor_nodes"] == "N" for r in anchored)
        unmapped = downward / "unmapped.tsv"
        if compact:
            unmapped = out / "unmapped.tsv"
            export_finalized_evidence(out, unmapped, "unmapped")
        assert any(r["child_chrom"] == "local" for r in rows(unmapped))
    assert payloads[0] == payloads[1]
    assert occurrences[0] == occurrences[1]


def test_competing_source_subinterval_keeps_unique_flanks_and_exact_multiplicity():
    one = edge("C", "block", "P", 0, 10, 100)
    other = edge("C", "block", "P", 4, 7, 300, strand="-")
    records = normalize_edge_runs([one, other])

    def pairs(rows):
        return Counter((i, row.parent_start + (i - row.child_start if row.strand == "+"
                                               else row.child_end - 1 - i))
                       for row in rows for i in range(row.child_start, row.child_end))

    assert pairs(records) == pairs([one, other])
    assert {(r.child_start, r.child_end) for r in records if accepted_mapping(r)} == {(0, 4), (7, 10)}
    assert len({r.hypothesis_id for r in records if not accepted_mapping(r)}) == 2
    assert {r.copy_id for r in records} == {"1"}


def test_saved_leaf_initialization_preserves_original_block_membership(tmp_path):
    tree, node_map = tmp_path / "tree", tmp_path / "nodes"
    tree.write_text("(A,B)P;\n")
    node_map.write_text("A\tA\nB\tB\nP\tP\n")
    for child in ("A", "B"):
        (tmp_path / f"{child}.psl").write_text(psl(child, "ancestor"))
    manifest = tmp_path / "edges.json"
    manifest.write_text(json.dumps({"edges": [
        {"child": child, "parent": "P", "format": "psl", "path": f"{child}.psl"} for child in ("A", "B")
    ]}))
    out = tmp_path / "run"
    run_tree(tree_path=tree, node_map_path=node_map, leaf_blocks=None, output_dir=out,
             config=RunTreeConfig(backend="saved", saved_edges=str(manifest), leaf_init="saved",
                                  max_merge_gap=2, max_child_gap=2, reconciliation_policy="block-aware"))
    ab = read_node_blocks(out / "nodes/A/blocks.tsv")
    pb = read_node_blocks(out / "nodes/P/blocks.tsv")
    assert [(r.start, r.end) for r in ab] == [(0, 78)]
    assert len(pb) == 1 and (pb[0].start, pb[0].end) == (20, 98)
    support = rows(out / "downward/edge_support.tsv")
    assert len(support) == 20 and all(int(r["child_end"]) - int(r["child_start"]) == 6 for r in support)
    assert len({r["family_id"] for r in rows(out / "downward/pieces.tsv")}) == 1
    leaves = read_leaf_occurrences(out / "nodes/P/leaf_occurrences.tsv")
    assert len(leaves) == 20
    assert len({row.occurrence_id for row in leaves if row.leaf == "A"}) == 1
    assert len({row.occurrence_id for row in leaves}) == 2
