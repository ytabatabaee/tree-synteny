import csv
import json
from collections import Counter
from dataclasses import asdict, replace
from types import SimpleNamespace

import pytest

from tree_synteny.ancestry import get_descendant_occurrences
from tree_synteny.block_inputs import normalize_edge_runs, read_source
from tree_synteny.cli import main
from tree_synteny.downward import close_boundary_partitions
from tree_synteny.families import export_descendants
from tree_synteny.io import read_leaf_occurrences, read_node_blocks, write_edge_mapping_runs
from tree_synteny.models import EdgeMappingRun, NodeBlock
from tree_synteny.runner import RunTreeConfig, run_tree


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
        "chain 80 Q 1000 + 20 30 A 1000 - 950 960 2\n10\n"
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


def edge(child, block, parent, c0, c1, p0, *, chrom="q", target="p", strand="+",
         copy="1", status="unique", hypothesis="", occurrence=None):
    return EdgeMappingRun(child, block, occurrence or block, chrom, c0, c1, parent, target,
                          p0, p0 + c1 - c0, strand, copy, status,
                          f"{child}/{block}/{chrom}/{c0}/{target}/{p0}/{copy}",
                          hypothesis_id=hypothesis)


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
        assert any(r["child_chrom"] == "local" for r in rows(downward / "unmapped.tsv"))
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
    assert {(r.child_start, r.child_end) for r in records if r.status == "unique"} == {(0, 4), (7, 10)}
    assert len({r.hypothesis_id for r in records if r.status == "ambiguous"}) == 2
    assert all(not r.copy_id for r in records if r.status == "ambiguous")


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
