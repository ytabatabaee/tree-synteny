import json
from collections import Counter
from dataclasses import replace

import pytest
from test_block_aware import edge, occurrence_pairs, reconcile_tracks, rows, run_pairs, subdivide

from tree_synteny.ancestry import get_descendant_occurrences
from tree_synteny.io import read_edge_mapping_runs, read_node_blocks, write_edge_mapping_runs
from tree_synteny.local_evidence import LocalEvidence, apply_placement_conflicts
from tree_synteny.models import NodeBlock
from tree_synteny.projection import index_issues
from tree_synteny.runner import RunTreeConfig, run_tree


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


def test_return_still_splits_if_intervening_placement_has_a_different_hypothesis():
    left = [
        edge("A", "source", "P", 0, 10, 0),
        edge("A", "source", "P", 20, 30, 100, target="other", hypothesis="sampling-hypothesis"),
        edge("A", "source", "P", 40, 50, 40),
    ]
    result = reconcile_tracks(left, [])
    assert [(s.child_start, s.child_end) for s in result.projection_segments if s.parent_chrom == "p"] == [
        (0, 10), (40, 50),
    ]
    assert {row.child_block_id for row in result.projection_segments} == {"source"}


def test_order_reversal_is_local_to_the_implicated_projections():
    left = [edge("A", "a", "P", lo, lo + 10, p0)
            for lo, p0 in zip((0, 10, 20, 30), (0, 20, 10, 30), strict=True)]
    result = reconcile_tracks(left, [edge("B", "b", "P", 0, 40, 0)])
    assert [(i.start, i.end, i.kind) for i in result.projection_issues] == [(10, 30, "order_reversal")]
    assert {a.classification for a in result.atomic_intervals if a.parent_start in (0, 30)} == {"shared_consistent"}
    assert {a.classification for a in result.atomic_intervals if a.parent_start in (10, 20)} == {"order_conflict"}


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
