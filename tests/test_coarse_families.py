"""Block-aware structural identities survive exact eligibility refinement."""

import json
from collections import Counter
from dataclasses import replace

import pytest
from test_block_aware import edge, rows

from tree_synteny.families import export_descendants
from tree_synteny.io import read_edge_mapping_runs, read_node_blocks, write_edge_mapping_runs
from tree_synteny.runner import RunTreeConfig, run_tree


def paired_coverage(runs):
    """Run-length coordinate-pair multiplicity on each signed diagonal."""
    endpoints = Counter()
    for run in runs:
        offset = run.parent_start - (run.child_start if run.strand == "+" else -run.child_end)
        lane = (run.child_chrom, run.parent_chrom, run.strand, run.copy_id, offset)
        endpoints[lane, run.child_start] += 1
        endpoints[lane, run.child_end] -= 1
    return {key: count for key, count in endpoints.items() if count}


@pytest.mark.parametrize("middle", ["ambiguous", "inversion", "copy"])
def test_megabase_block_and_final_family_alphabet(tmp_path, middle):
    length = 1_000_000
    start, end = 400_000, 400_015
    three_parts = [(0, start), (start, end), (end, length)]
    tree, node_map = tmp_path / "tree.nwk", tmp_path / "nodes.tsv"
    tree.write_text("((A,B)N,C)P;\n")
    node_map.write_text("A\tA\nB\tB\nC\tC\nN\tN\nP\tP\n")
    seeds = tmp_path / "seeds"
    seeds.mkdir()
    (seeds / "leaf_blocks.tsv").write_text(
        "leaf\tblock_id\tchrom\tstart\tend\tstrand\tcopy_id\tstatus\tsource\n"
        + "".join(f"{leaf}\t{leaf.lower()}\tq\t0\t{length}\t+\t1\tunique\tfixture\n" for leaf in "ABC")
    )
    clean = [edge("A", "a", "N", lo, hi, lo, target="n") for lo, hi in three_parts]
    change = {
        "ambiguous": {"inherited_barrier_status": "ambiguous", "inherited_barrier_reason": "15 bp mask"},
        "inversion": {"strand": "-"},
        "copy": {"copy_id": "2"},
    }
    modified = [clean[0], replace(clean[1], **change[middle]), clean[2]]

    def replay(left, name):
        mappings = {
            ("A", "N"): left,
            ("B", "N"): [edge("B", "b", "N", 0, length, 0, target="n")],
            ("N", "P"): [edge("N", "saved-original", "P", 0, length, 0, chrom="n")],
            ("C", "P"): [edge("C", "c", "P", 0, length, 0)],
        }
        descriptors = []
        for (child, parent), runs in mappings.items():
            path = tmp_path / f"{name}-{child}-{parent}.tsv"
            write_edge_mapping_runs(path, runs)
            descriptors.append({"child": child, "parent": parent, "format": "edge-tsv", "path": path.name})
        manifest = tmp_path / f"{name}.json"
        manifest.write_text(json.dumps({"edges": descriptors}))
        output = tmp_path / name
        run_tree(tree_path=tree, node_map_path=node_map, leaf_blocks=seeds, output_dir=output,
                 config=RunTreeConfig(backend="saved", saved_edges=str(manifest), reconciliation_policy="block-aware"))
        for (child, _), original in mappings.items():
            finalized = read_edge_mapping_runs(output / "downward/nodes" / child / "parent_edge_runs.tsv")
            assert paired_coverage(finalized) == paired_coverage(original)
        return output

    output = replay(modified, middle)
    finalized = output / "downward"
    expected_blocks = [(0, length)] if middle == "ambiguous" else three_parts
    coarse = rows(finalized / "coarse_blocks.tsv")
    for node in ("N", "P"):
        upward = read_node_blocks(output / "nodes" / node / "blocks.tsv")
        assert [(b.start, b.end) for b in upward] == expected_blocks
        assert [(int(b["start"]), int(b["end"])) for b in coarse if b["node"] == node] == expected_blocks

    root_blocks = [b for b in coarse if b["node"] == "P"]
    if middle != "ambiguous":
        # All three N -> P images share their saved original ID, yet the
        # inversion or copy transition still produces distinct coarse IDs.
        assert len({r["coarse_family_id"] for r in root_blocks}) == 3
        accepted = [r for r in rows(finalized / "edge_support.tsv")
                    if r["child_node"] == "N" and r["coarse_family_link"] == "yes"]
        assert {r["source_block_id"] for r in accepted} == {"saved-original"}
        assert len({r["child_coarse_block_id"] for r in accepted}) == 3
        return

    family = root_blocks[0]["coarse_family_id"]
    assert {b["coarse_family_id"] for b in coarse} == {family}
    alphabet, = rows(finalized / "coarse_families.tsv")
    assert (alphabet["coarse_family_id"], alphabet["anchor_span_bp"], alphabet["coarse_blocks"]) == (
        family, "1000000", "5",
    )
    clean_coarse = rows(replay(clean, "clean") / "downward/coarse_blocks.tsv")
    assert [(r["node"], r["coarse_block_id"], r["coarse_family_id"]) for r in coarse] == [
        (r["node"], r["coarse_block_id"], r["coarse_family_id"]) for r in clean_coarse
    ]
    masks = rows(finalized / "uncertainty_masks.tsv")
    assert {(m["node"], int(m["start"]), int(m["end"]), m["coarse_family_id"]) for m in masks} == {
        ("N", start, end, family), ("P", start, end, family),
    }
    fine = sorted(
        (int(p["start"]), int(p["end"]), p["family_eligible"], p["coarse_family_id"])
        for p in rows(finalized / "pieces.tsv") if p["node"] == "P"
    )
    assert fine == [(0, start, "yes", family), (start, end, "no", family), (end, length, "yes", family)]
    upper = [r for r in rows(finalized / "edge_support.tsv") if r["parent_node"] == "P"]
    assert sum(int(r["parent_end"]) - int(r["parent_start"]) for r in upper
               if r["child_node"] == "N" and r["family_link"] == "yes") == length - 15
    assert all(r["family_link"] == r["coarse_family_link"] == "no"
               for r in upper if int(r["parent_start"]) < end and int(r["parent_end"]) > start)
    export = output / "descendants.tsv"
    export_descendants(output, export)
    root_export = [r for r in rows(export) if r["node"] == "P"]
    assert {r["leaf"] for r in root_export} == {"A", "B", "C"}
    assert all(int(r["node_end"]) <= start or end <= int(r["node_start"])
               for r in root_export)
