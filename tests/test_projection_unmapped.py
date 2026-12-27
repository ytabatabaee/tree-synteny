"""Verify native and recovered projection evidence against the legacy checkpoint reader."""

import json
from dataclasses import asdict
from types import SimpleNamespace

import pytest

from tree_synteny import workflow
from tree_synteny.checkpoints import CheckpointError, checkpoint_checksum, read_checkpoint_manifest
from tree_synteny.extract import EdgeExtractionResult
from tree_synteny.io import PROJECTION_UNMAPPED_TABLE, iter_unmapped_edge_evidence
from tree_synteny.models import UnmappedEdgeEvidence
from tree_synteny.polytomy_checkpoint import _read_edges
from tree_synteny.psl_extract import PIECEWISE_STATUS_POLICY_VERSION
from tree_synteny.runner import _write_checkpoint_files


def inputs(root):
    identity = {"projection_status_policy": PIECEWISE_STATUS_POLICY_VERSION, "hal_sha256": "fixture"}
    node = root / "nodes" / "child"
    _write_checkpoint_files(node, {"blocks.tsv": lambda p: p.write_text("header\n")},
                            {"node_id": "child", "run_identity": identity})
    _, digest = read_checkpoint_manifest(node)
    package = SimpleNamespace(node_id="child", hal_genome="child", path=node, blocks=(),
                              manifest={"run_identity": identity})
    evidence = UnmappedEdgeEvidence("child", "parent", "b", "chr", 4, 11, "unaligned",
                                    "no mapping", "b")
    return identity, digest, package, evidence


def test_new_projection_publishes_separate_unmapped_evidence(tmp_path, monkeypatch):
    identity, digest, package, evidence = inputs(tmp_path)
    extracted = EdgeExtractionResult((), (evidence,), "hal-psl-piecewise", {}, ())
    monkeypatch.setattr(workflow, "HalPslPiecewiseExtractor", lambda *a, **k: object())
    monkeypatch.setattr(workflow, "_extract_child_edge", lambda *a, **k: extracted)
    description = {"hal": "fixture.hal", "tools": {"halLiftover": "fixture", "halStats": "fixture"}}
    workflow._save_project(tmp_path, identity, description, package, "parent", compact_output=True)

    projection = tmp_path / "projections" / "child"
    assert "unmapped" not in json.loads((projection / "extraction.json").read_text())
    assert (projection / f"{PROJECTION_UNMAPPED_TABLE}.gz").is_file()
    outgoing, _ = workflow._outgoing(tmp_path, package, "parent")
    assert outgoing.unmapped == (evidence,)
    step = SimpleNamespace(node_id="parent", child_ids=("child",))
    _, inputs_used = _read_edges(tmp_path, step, identity, {"child": digest}, tmp_path)
    table = inputs_used["child_0_unmapped_edge_evidence.tsv"]
    assert table == projection / f"{PROJECTION_UNMAPPED_TABLE}.gz"
    assert tuple(iter_unmapped_edge_evidence(table)) == (evidence,)


def test_polytomy_reads_checksum_bound_recovered_evidence(tmp_path, monkeypatch):
    identity, digest, _, evidence = inputs(tmp_path)
    projection = tmp_path / "projections" / "child"
    _write_checkpoint_files(projection, {
        "runs.tsv": lambda p: p.write_text("header\n"),
        "extraction.json": lambda p: p.write_text(json.dumps({"unmapped": [asdict(evidence)]})),
    }, {"run_identity": identity, "parameters": {"child_manifest": digest, "parent": "parent"}})
    step = SimpleNamespace(node_id="parent", child_ids=("child",))
    work = tmp_path / "legacy"
    work.mkdir()
    _, legacy = _read_edges(tmp_path, step, identity, {"child": digest}, work)
    name = "child_0_unmapped_edge_evidence.tsv"
    recovered = tmp_path / "cache" / "child"
    recovered.mkdir(parents=True)
    table = recovered / PROJECTION_UNMAPPED_TABLE
    table.write_bytes(legacy[name].read_bytes())
    (recovered / "COMPLETE").touch()
    manifest, projection_digest = read_checkpoint_manifest(projection)
    receipt = {"projection_manifest_sha256": projection_digest,
               "extraction_sha256": manifest["output_checksums"]["extraction.json"],
               "table_sha256": checkpoint_checksum(table)}
    (recovered / "receipt.json").write_text(json.dumps(receipt))
    monkeypatch.setenv("TREE_SYNTENY_RECOVERED_UNMAPPED", str(recovered.parent))
    _, actual = _read_edges(tmp_path, step, identity, {"child": digest}, work)
    assert actual[name] == table
    assert tuple(iter_unmapped_edge_evidence(actual[name])) == (evidence,)
    table.write_text("tampered")
    with pytest.raises(CheckpointError, match="checksum mismatch"):
        _read_edges(tmp_path, step, identity, {"child": digest}, work)
