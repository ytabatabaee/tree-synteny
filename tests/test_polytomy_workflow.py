import csv
import json
from functools import partial

import pytest

from tree_synteny import polytomy as polytomy_module
from tree_synteny.checkpoints import checkpoint_output_path, compressed_path
from tree_synteny.downward import refine_tree
from tree_synteny.families import export_finalized_evidence
from tree_synteny.final_blocks import export_final_blocks
from tree_synteny.io import (
    write_edge_mapping_runs,
    write_leaf_occurrences,
    write_node_blocks,
    write_node_occurrences,
)
from tree_synteny.models import EdgeMappingRun, NodeBlock
from tree_synteny.polytomy_checkpoint import reconcile_checkpoint
from tree_synteny.reconcile_spill import SortedRuns
from tree_synteny.runner import (
    CHECKPOINT_SCHEMA_VERSION,
    RunTreeConfig,
    _run_identity,
    _write_checkpoint_files,
)
from tree_synteny.tree import build_traversal_plan


@pytest.mark.parametrize("backend", ["memory", "spill"])
def test_polytomy_checkpoint_runs_through_compact_downward_and_final_export(tmp_path, monkeypatch, backend):
    monkeypatch.setenv("TREE_SYNTENY_POLYTOMY_BACKEND", backend)
    tree, mapping = tmp_path / "hal-tree.nwk", tmp_path / "node-map.tsv"
    tree.write_text("(A,B,C)P;\n")
    mapping.write_text("A\tA\nB\tB\nC\tC\nP\tP\n")
    plan = build_traversal_plan(tree, mapping, allow_polytomy=True)
    config = RunTreeConfig(backend="hal-psl-piecewise", min_block_length=1,
                           reconciliation_policy="block-aware", compact_ancestry=True)
    identity = _run_identity(config, plan, None, None) | {"soft_polytomies": "simultaneous"}
    (tmp_path / "nodes").mkdir()
    for child in "ABC":
        ambiguous = child == "C"
        block = NodeBlock("seed", child, "chrQ", 100, 120)
        run = EdgeMappingRun(child, "seed", "occ", "chrQ", 100, 120, "P", "chrP", 10, 30,
                             "+", "" if ambiguous else "1", "ambiguous" if ambiguous else "unique", child,
                             hypothesis_id="unknown" if ambiguous else "",
                             current_edge_barrier_status="ambiguous" if ambiguous else "")
        _write_checkpoint_files(tmp_path / "nodes" / child, {
            "blocks.tsv": lambda path, block=block: write_node_blocks(path, [block]),
            "node_occurrences.tsv": lambda path: write_node_occurrences(path, ()),
            "leaf_occurrences.tsv": lambda path: write_leaf_occurrences(path, ()),
            "parent_edge_runs.tsv": lambda path, run=run, packed=child == "A":
                write_edge_mapping_runs(compressed_path(path) if packed else path, [run]),
        }, {"kind": "leaf", "run_identity": identity, "schema_version": CHECKPOINT_SCHEMA_VERSION, "parent_node": "P"})
    step, = plan.steps
    reconcile_checkpoint(tmp_path, step, plan, config, identity)
    polytomy = tmp_path / "nodes" / "P"
    edge = checkpoint_output_path(polytomy, "child_0_edge_runs.tsv")
    assert edge.samefile(tmp_path / "nodes" / "A" / "parent_edge_runs.tsv.gz")
    row = json.loads((polytomy / "polytomy_children.jsonl").read_text())
    assert row["child_support"]["C"]["state"] == "uncertain"
    assert row["child_support"]["A"]["aligned_bp"] == row["child_support"]["B"]["aligned_bp"] == 20
    assert "polytomy_conflict" in (polytomy / "projection_issues.tsv").read_text()
    stats = refine_tree(tree_path=tree, node_map_path=mapping, output_dir=tmp_path, compact_output=True,
                        allow_polytomy=True)
    assert len(stats) == 4
    assert all(row["covered_length_conserved"] for row in stats)
    export_final_blocks(tmp_path, plan, identity, {"min_anchor_span_bp": 1, "min_leaf_aligned_bp": 1, "min_species": 1})
    final = tmp_path / "final"
    for leaf in "ABC":
        with (final / f"{leaf}.blocks.tsv").open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        assert len(rows) == (0 if leaf == "C" else 1)
    export_finalized_evidence(tmp_path, tmp_path / "c-edge.tsv", "edge-runs", child="C")
    assert "polytomy_conflict" in (tmp_path / "c-edge.tsv").read_text()


def test_spilled_polytomy_matches_checkpoint_with_switches_and_competing_placements(tmp_path, monkeypatch):
    parent = "P"
    tree, mapping = tmp_path / "tree.nwk", tmp_path / "nodes.tsv"
    tree.write_text("(A,B,C)P;\n")
    mapping.write_text("A\tA\nB\tB\nC\tC\nP\tP\n")
    plan = build_traversal_plan(tree, mapping, allow_polytomy=True)
    step, = plan.steps
    config = RunTreeConfig(backend="hal-psl-piecewise", min_block_length=1,
                           reconciliation_policy="block-aware", compact_ancestry=True)
    identity = _run_identity(config, plan, None, None) | {"soft_polytomies": "simultaneous"}

    def run(child, block, start, end, chrom, position, anchor, strand="+"):
        return EdgeMappingRun(child, block, block, "q", start, end, parent, chrom,
                              position, position + end - start, strand, "1", "unique", anchor)

    data = {
        "A": [run("A", "block1", 0, 25, "p1", 10, "A1"),
              run("A", "block1", 10, 20, "p2", 20, "A3", "-"),
              run("A", "block1", 30, 40, "p1", 40, "A4"),
              run("A", "block2", 70, 90, "p1", 42, "A2")],
        "B": [run("B", "block1", 0, 50, "p1", 5, "B1", "-"),
              run("B", "block1", 55, 65, "p1", 0, "B2", "-")],
        "C": [run("C", "block1", 0, 25, "p1", 10, "C1"),
              run("C", "block2", 40, 60, "p2", 10, "C2"),
              run("C", "block3", 70, 80, "p2", 10, "C3")],
    }
    nodes = tmp_path / "memory" / "nodes"
    nodes.mkdir(parents=True)
    for child, rows in data.items():
        _write_checkpoint_files(nodes / child, {
            "parent_edge_runs.tsv": lambda path, rows=rows: write_edge_mapping_runs(path, reversed(rows)),
        }, {"kind": "leaf", "run_identity": identity, "schema_version": CHECKPOINT_SCHEMA_VERSION,
            "parent_node": parent})
    spill_nodes = tmp_path / "spill" / "nodes"
    spill_nodes.mkdir(parents=True)
    for child in data:
        (spill_nodes / child).symlink_to(nodes / child, target_is_directory=True)

    monkeypatch.setattr(polytomy_module, "SortedRuns", partial(SortedRuns, batch_size=2, fan_in=2))
    for backend in ("memory", "spill"):
        monkeypatch.setenv("TREE_SYNTENY_POLYTOMY_BACKEND", backend)
        reconcile_checkpoint(tmp_path / backend, step, plan, config, identity)
    baseline, spilled = nodes / parent, spill_nodes / parent
    manifest = json.loads((baseline / "manifest.json").read_text())
    assert manifest["warning_count"] > 0
    assert "competing_placement" in (baseline / "polytomy_children.jsonl").read_text()
    for name in [*manifest["output_checksums"], "manifest.json"]:
        assert (baseline / name).read_bytes() == (spilled / name).read_bytes(), name
