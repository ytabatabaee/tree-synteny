import gzip
import json

import pytest

from tree_synteny.checkpoints import (
    POLYTOMY_AUDIT_FILES,
    CheckpointError,
    checkpoint_table,
    compressed_path,
)
from tree_synteny.cli import main
from tree_synteny.io import read_edge_mapping_runs, write_edge_mapping_runs
from tree_synteny.models import EdgeMappingRun
from tree_synteny.runner import _write_checkpoint_files, audit_checkpoint


def _saved_edges(root):
    a, p = root / "nodes" / "A", root / "nodes" / "P"
    run = EdgeMappingRun("A", "block", "occ", "q", 10, 20, "P", "t", 15, 25, "+", "1", "unique", "anchor",
                         tool="test", command="tool " + "long-argument " * 400)
    _write_checkpoint_files(a, {"parent_edge_runs.tsv": lambda path: write_edge_mapping_runs(path, [run] * 100)}, {})
    source = a / "parent_edge_runs.tsv"
    _write_checkpoint_files(p, {"left_edge_runs.tsv": lambda path: path.hardlink_to(source)}, {})
    return source, p / "left_edge_runs.tsv", run


def test_compress_old_checkpoint_preserves_sha256_and_hardlinks(tmp_path, capsys):
    source, link, run = _saved_edges(tmp_path)
    original = source.read_bytes()
    manifests = [(path.parent / "manifest.json").read_bytes() for path in (source, link)]
    assert main(["compress-mappings", str(tmp_path)]) == 0
    assert json.loads(capsys.readouterr().out)["eligible_bytes"] == len(original)
    assert source.samefile(link)

    assert main(["compress-mappings", str(tmp_path), "--apply"]) == 0
    summary = json.loads(capsys.readouterr().out)
    assert summary["saved_bytes"] > 0 and summary["compressed_tables"] == 2
    assert not source.exists() and not link.exists()
    assert compressed_path(source).samefile(compressed_path(link))
    for path, manifest_bytes in zip((source, link), manifests, strict=True):
        assert (path.parent / "manifest.json").read_bytes() == manifest_bytes
        table = checkpoint_table(path.parent, json.loads(manifest_bytes), path.name)
        assert gzip.decompress(table.path.read_bytes()) == original
        assert read_edge_mapping_runs(table) == [run] * 100
        audit_checkpoint(path.parent)
    assert main(["compress-mappings", str(tmp_path), "--apply"]) == 0
    assert json.loads(capsys.readouterr().out)["compressed_tables"] == 0


def test_compaction_skips_unaccounted_links_and_preserves_corrupt_inputs(tmp_path, capsys):
    source, link, _ = _saved_edges(tmp_path)
    outside = tmp_path / "outside.tsv"
    outside.hardlink_to(source)
    assert main(["compress-mappings", str(tmp_path), "--apply"]) == 0
    assert json.loads(capsys.readouterr().out)["skipped_shared_tables"] == 2
    assert source.samefile(outside)

    outside.unlink()
    source.write_text("damaged input\n")
    from tree_synteny.mapping_compaction import compress_saved_mappings

    with pytest.raises(CheckpointError, match="checksum mismatch"):
        compress_saved_mappings([tmp_path], apply=True)
    assert source.samefile(link)
    assert not compressed_path(source).exists()


def test_old_run_length_encoded_commands_are_still_readable(tmp_path):
    source, _, run = _saved_edges(tmp_path)
    lines = source.read_text().splitlines()[:3]
    fields = lines[0].split("\t")
    index = fields.index("command")
    fields[index] = "command_rle"
    records = [line.split("\t") for line in lines[1:]]
    records[0][index] = "=" + records[0][index]
    records[1][index] = ""
    path = tmp_path / "rle.tsv"
    path.write_text("\n".join("\t".join(row) for row in [fields, *records]) + "\n")
    assert read_edge_mapping_runs(path) == [run, run]


def test_prune_polytomy_audits_preserves_checkpoint_manifest_and_required_tables(tmp_path, capsys):
    root = tmp_path / "nodes"
    core = ("blocks.tsv", "local_evidence.tsv", "node_occurrences.tsv", "ancestry_links.tsv", "projection_issues.tsv")
    writers = {name: lambda path: path.write_text("test\n") for name in (*core, *POLYTOMY_AUDIT_FILES)}
    _write_checkpoint_files(root / "P", writers, {"polytomy": True})
    _write_checkpoint_files(root / "Q", writers, {"polytomy": False})
    _write_checkpoint_files(root / "R", writers, {"polytomy": True})
    (root / "R/COMPLETE").unlink()
    checkpoint = root / "P"
    saved = (checkpoint / "manifest.json").read_bytes()
    assert main(["prune-polytomy-audits", str(tmp_path)]) == 0
    assert len(json.loads(capsys.readouterr().out)["files"]) == 2
    assert (checkpoint / POLYTOMY_AUDIT_FILES[0]).is_file()
    assert main(["prune-polytomy-audits", str(tmp_path), "--apply"]) == 0
    assert json.loads(capsys.readouterr().out)["unshared_bytes"] == 10
    assert all(not (checkpoint / name).exists() for name in POLYTOMY_AUDIT_FILES)
    assert (checkpoint / "manifest.json").read_bytes() == saved
    assert (root / "Q" / POLYTOMY_AUDIT_FILES[0]).is_file()
    assert (root / "R" / POLYTOMY_AUDIT_FILES[0]).is_file()
    audit_checkpoint(checkpoint)
    (checkpoint / "projection_issues.tsv").unlink()
    with pytest.raises(CheckpointError, match="projection_issues"):
        audit_checkpoint(checkpoint)
