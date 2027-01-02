import shutil
import sqlite3
from contextlib import closing
from dataclasses import replace

import pytest
from test_tree_runner import write_pilot_inputs

from tree_synteny import downward, families, runner
from tree_synteny.checkpoints import CheckpointError, read_checkpoint_manifest
from tree_synteny.final_blocks import export_final_blocks
from tree_synteny.finalization_edges import pack_edge
from tree_synteny.models import EdgeMappingRun, NodeBlock
from tree_synteny.tree import build_traversal_plan


@pytest.mark.parametrize("count", [0, 4100])
def test_compact_lineage_streams_canonical_json(tmp_path, count):
    originals = (NodeBlock("original", "parent", "chr-é", 0, count),) if count else ()
    cuts = {"original": range(1, count)}
    ambiguous = {("original", 27)}
    pieces, lineage = downward._refine_ordered(originals, cuts, ambiguous)
    rows = [{
        "block_id": f"original.down.{index}-{index + 1}",
        "original_block_id": "original",
        "original_start": 0,
        "original_end": count,
        "original_mapping_status": "unique",
        "original_classification": "leaf_seed",
        "ambiguous_breakpoint": index in {26, 27},
    } for index in range(count)]
    assert len(pieces) == count
    assert list(lineage.original_ids()) == ["original"] * count
    legacy, compact = tmp_path / "legacy.json", tmp_path / "compact.json"
    assert downward._write_lineage(compact, lineage) == downward._write_json(legacy, rows)
    assert compact.read_bytes() == legacy.read_bytes()


@pytest.mark.parametrize("second_start,expected", [(9, {(0, 1), (0, 2), (3, 4)}), (10, {(3, 4)})])
def test_coarse_incidence_keeps_positive_overlap_and_skips_degree_one(second_start, expected):
    blocks = [NodeBlock(name, node, "chr1", 0, 10) for node, name in
              (("parent", "p"), ("a", "a"), ("b", "b"), ("parent", "other"), ("a", "other-a"))]
    with closing(sqlite3.connect(":memory:")) as connection:
        connection.execute("CREATE TABLE support (parent, child, p0, p1, q0, q1, eligible)")
        connection.executemany("INSERT INTO support VALUES (?, ?, ?, ?, ?, ?, ?)", [
            (0, 1, 0, 10, 50, 60, 1), (0, 2, second_start, 20, 100, 110, 1), (3, 4, 32, 41, 0, 9, 1),
        ])
        statements = []
        connection.set_trace_callback(statements.append)
        assert families._accepted_coarse_links(connection, blocks, range(5), set()) == expected
    incident = [sql for sql in statements if sql.startswith("INSERT OR IGNORE INTO incident")]
    assert len(incident) == 2
    assert all("VALUES (0," in sql for sql in incident)


def test_packed_geometry_preserves_invalid_ordinals_and_direction(tmp_path):
    reverse = EdgeMappingRun("q", "block", "occ", "chr1", 0, 10, "p", "chrP", 30, 40,
                             "-", "1", "unique", "anchor")
    ambiguous = replace(reverse, child_start=10, child_end=20, inherited_barrier_status="ambiguous")
    edge = pack_edge(tmp_path, "edge", "p", "q", [reverse, ambiguous, reverse])
    raw = list(edge)
    assert [(run.child_start, run.strand, run.accepted, run.ambiguous_barrier) for run in raw] == [
        (0, "-", True, False), (10, "-", False, True), (0, "-", True, False),
    ]
    assert list(downward._accepted_boundary_mappings({("p", "q"): edge})) == list(
        downward._accepted_boundary_mappings({("p", "q"): [reverse, ambiguous, reverse]}),
    )

    def unopened():
        pytest.fail("a completed edge was decoded again")
        yield

    assert list(pack_edge(tmp_path, "edge", "p", "q", unopened())) == raw
    packed = tmp_path / "edge" / "rows.bin"
    data = packed.read_bytes()
    packed.write_bytes(data[:-1] + bytes([data[-1] ^ 1]))
    with pytest.raises(CheckpointError, match="checksum mismatch"):
        list(pack_edge(tmp_path, "edge", "p", "q", unopened()))


def test_compact_retry_reuses_completed_stages_and_matches_legacy_output(tmp_path, monkeypatch):
    tree, mapping, leaves, mappings = write_pilot_inputs(tmp_path)
    plan = build_traversal_plan(tree, mapping)
    baseline, candidate = tmp_path / "baseline", tmp_path / "candidate"
    args = {"tree_path": tree, "node_map_path": mapping}
    runner.run_tree(**args, output_dir=baseline, leaf_blocks=leaves, config=runner.RunTreeConfig(
        min_block_length=1, fake_mappings=str(mappings), reconciliation_policy="block-aware",
    ))
    shutil.copytree(baseline / "nodes", candidate / "nodes")
    kwargs = args | {"output_dir": candidate, "resume": True, "compact_output": True}
    write_checkpoint = runner._write_checkpoint_files

    def interrupted(path, writers, manifest):
        if path == candidate / "downward":
            def fail(_):
                assert (candidate / "downward.tmp" / "exact_support.sqlite").is_file()
                raise InterruptedError("simulated failure after writing output tables")

            writers = writers | {"interrupted": fail}
        return write_checkpoint(path, writers, manifest)

    with monkeypatch.context() as patch:
        patch.setattr(runner, "_write_checkpoint_files", interrupted)
        with pytest.raises(InterruptedError, match="simulated failure"):
            downward.refine_tree(**kwargs)

    assert not (candidate / "downward" / "COMPLETE").exists()
    phase, = (candidate / ".downward-stages").iterdir()
    for name in ("family-support.sqlite", "fine-links.sqlite", "coarse-links.sqlite", "boundary-cuts/COMPLETE",
                 "breakpoint-counts/COMPLETE"):
        assert (phase / name).is_file()
    assert (phase / "family-support.sqlite").samefile(candidate / "downward.tmp" / "exact_support.sqlite")

    def no_repeat(*_args, **_kwargs):
        pytest.fail("a published finalization stage was recomputed")

    with monkeypatch.context() as patch:
        for name in ("_close_compact_boundary_partitions", "iter_edge_mapping_runs", "_summarize_breakpoints"):
            patch.setattr(downward, name, no_repeat)
        for name in ("_spool_exact_support", "_fine_links", "_accepted_coarse_links", "save_index"):
            patch.setattr(families, name, no_repeat)
        assert all(row["covered_length_conserved"] for row in downward.refine_tree(**kwargs))
    assert list((candidate / ".downward-stages").iterdir()) == []
    for name in ("coarse_families.tsv", "coarse_blocks.tsv", "uncertainty_masks.tsv", "families.tsv", "pieces.tsv"):
        assert (candidate / "downward" / name).read_bytes() == (baseline / "downward" / name).read_bytes()
    support = tmp_path / "edge-support.tsv"
    families.export_finalized_evidence(candidate, support, "edge-support")
    assert support.read_bytes() == (baseline / "downward" / "edge_support.tsv").read_bytes()
    manifest, _ = read_checkpoint_manifest(baseline / "nodes" / "root")
    for run in (baseline, candidate):
        export_final_blocks(run, plan, manifest["run_identity"], {
            "min_anchor_span_bp": 1, "min_leaf_aligned_bp": 1, "min_species": 1,
        })
    for table in (baseline / "final").glob("*.tsv"):
        assert (candidate / "final" / table.name).read_bytes() == table.read_bytes()

    # A subsequent retry honors the existing completed checkpoint's input hashes.
    changed = candidate / "nodes/root/left_edge_runs.tsv"
    changed.write_bytes(changed.read_bytes() + b"changed")
    with pytest.raises(CheckpointError, match="checksum mismatch.*left_edge_runs.tsv"):
        downward.refine_tree(**kwargs)
