"""Exercise the workflow dependencies and exact root-anchored export."""

import json
from concurrent.futures import ThreadPoolExecutor
from threading import Barrier, Lock
from types import SimpleNamespace

import pytest

from tree_synteny import runner, terminal_edges, workflow
from tree_synteny.checkpoints import checkpoint_output_path, checkpoint_table
from tree_synteny.cli import main
from tree_synteny.extract import EdgeExtractionResult, ExtractionError
from tree_synteny.families import export_descendants, export_finalized_evidence
from tree_synteny.final_blocks import _rows, _table, export_final_blocks
from tree_synteny.io import read_edge_mapping_runs, write_edge_mapping_runs, write_node_blocks
from tree_synteny.models import EdgeMappingRun
from tree_synteny.tree import build_traversal_plan
from tree_synteny.workflow_config import Resource, Slurm, load_config


def make_plan(tmp_path):
    tree, mapping = tmp_path / "tree.nwk", tmp_path / "nodes.tsv"
    tree.write_text("((A:1,B:1)inner:1,C:1)root;\n")
    mapping.write_text("".join(f"{node}\t{node}\n" for node in ("A", "B", "C", "inner", "root")))
    return build_traversal_plan(tree, mapping)


def test_terminal_and_ancestral_dependencies(tmp_path):
    plan = make_plan(tmp_path)
    native = {task.key: task.depends for task in workflow.task_graph(plan, "halsynteny")}
    assert native == {
        "terminal-A": (), "terminal-B": (), "terminal-C": (),
        "reconcile-inner": ("terminal-A", "terminal-B"),
        "project-inner": ("reconcile-inner",),
        "reconcile-root": ("project-inner", "terminal-C"), "finalize-root": ("reconcile-root",),
    }
    chain = {task.key: task.depends for task in workflow.task_graph(plan, "chain-net")}
    assert chain["terminal-A"] == ("sequence-A", "sequence-inner")
    assert chain["terminal-B"] == ("sequence-B", "sequence-inner")
    assert chain["sequence-inner"] == ()
    assert chain["project-inner"] == ("reconcile-inner",)


def test_queued_projection_rejects_a_workflow_prepared_with_the_old_policy(tmp_path, monkeypatch):
    monkeypatch.setattr(workflow, "_dependency", lambda _: "child checksum")
    with pytest.raises(workflow.CheckpointError, match="ancestral projection policy changed"):
        workflow._save_project(tmp_path, {}, {}, SimpleNamespace(node_id="inner"), "root")


def test_compact_workflow_loads_only_required_checkpoint_tables(tmp_path, monkeypatch):
    identity = {"test_run": True}
    folder = tmp_path / "nodes" / "A"
    edge = EdgeMappingRun("A", "block", "copy", "chr", 0, 10, "inner", "chr", 10, 20,
                          "+", "1", "unique", "anchor")
    runner._write_checkpoint_files(folder, {
        "blocks.tsv": lambda dest: write_node_blocks(dest, ()),
        "parent_edge_runs.tsv": lambda dest: write_edge_mapping_runs(dest, (edge,)),
        "node_occurrences.tsv": lambda dest: dest.write_text("already validated\n"),
        "leaf_occurrences.tsv": lambda dest: dest.write_text("already validated\n"),
    }, {"run_identity": identity})

    def unnecessary_reader(_):
        pytest.fail("compact workflow decoded an unused occurrence table")

    monkeypatch.setattr(runner, "iter_node_occurrences", unnecessary_reader)
    monkeypatch.setattr(runner, "iter_leaf_occurrences", unnecessary_reader)
    assert workflow._load_node(tmp_path, "A", identity, terminal_runs=True).parent_edge_runs == (edge,)
    assert workflow._load_node(tmp_path, "A", identity).parent_edge_runs == ()
    (folder / "leaf_occurrences.tsv").write_text("changed\n")
    with pytest.raises(runner.CheckpointError, match="checksum mismatch"):
        workflow._load_node(tmp_path, "A", identity, terminal_runs=True)


@pytest.mark.parametrize("boundary_backend", ["memory", "sqlite"])
def test_compact_output_preserves_finalized_blocks_and_reuses_exact_edges(tmp_path, monkeypatch, boundary_backend):
    monkeypatch.setenv("TREE_SYNTENY_BOUNDARY_BACKEND", boundary_backend)
    hal = tmp_path / "test.hal"
    hal.write_text("saved mappings fixture")
    monkeypatch.setattr(workflow, "_tools", lambda names: {name: str(hal) for name in names})
    monkeypatch.setattr(workflow, "_read_hal_tree", lambda *_: (
        "((A:1,B:1)inner:1,C:1)root;", "A\tA\nB\tB\nC\tC\ninner\tinner\nroot\troot\n",
    ))

    def run_serial(output, tasks, _workers):
        for task in tasks:
            workflow.run_task(output, task.key)

    def saved_terminal(work, _tools, _hal, leaf, _parent, _method, _cache, *, lock_fd=None):
        source = tmp_path / f"{leaf}.psl"
        fields = (100, 0, 0, 0, 0, 0, 0, 0, "++", f"{leaf}q", 1000, 10, 110,
                  "p", 1000, 20, 120, 1, "100,", "10,", "20,")
        source.write_text("\t".join(map(str, fields)) + "\n")
        (work / "commands.jsonl").write_text("[]\n")
        return {"format": "psl", "path": str(source)}

    def saved_projection(_extractor, _package, child, parent, _child_genome, _parent_genome, blocks,
                         *, block_aware, detailed_audit, allow_ancestor_path):
        assert block_aware and not allow_ancestor_path
        rows = tuple(EdgeMappingRun(child, block.block_id, block.block_id, block.chrom,
                                    block.start, block.end, parent, "p", block.start + 10, block.end + 10,
                                    "+", "1", "unique", block.block_id) for block in blocks)
        artifacts = (("raw.psl", "stored source mapping\n"),)
        if detailed_audit:
            artifacts += (("psl_provenance.json", "{}\n"), ("piecewise_statistics.json", "{}\n"))
        return EdgeExtractionResult(rows, (), "hal-psl-piecewise", {}, (), (), artifacts)

    monkeypatch.setattr(workflow, "run_local", run_serial)
    monkeypatch.setattr(workflow, "extract_terminal", saved_terminal)
    monkeypatch.setattr(workflow, "HalPslPiecewiseExtractor", lambda *_a, **_kw: None)
    monkeypatch.setattr(workflow, "_extract_child_edge", saved_projection)

    full, compact = tmp_path / "full", tmp_path / "compact"
    for output in (full, compact):
        settings = tmp_path / f"{output.name}.json"
        settings.write_text(json.dumps({"output": {"mode": output.name}}))
        cfg = load_config(settings)
        workflow.run_hal(hal, output, cfg)
        workflow.run_hal(hal, output, cfg, resume=True)

    generated = {"edge_support.tsv": "edge-support", "unresolved.tsv": "unresolved", "unmapped.tsv": "unmapped"}
    assert (compact / "downward/exact_support.sqlite").is_file()
    for package in ("downward", "final"):
        assert (compact / package / "COMPLETE").is_file()
        for path in (full / package).rglob("*"):
            if path.is_file() and path.name not in {"breakpoints.json", "manifest.json"}:
                other = compact / path.relative_to(full)
                if path.name in generated or path.name == "parent_edge_runs.tsv":
                    assert not other.exists()
                    if path.name == "parent_edge_runs.tsv":
                        other = tmp_path / "audits" / f"{path.parent.name}.tsv"
                        export_finalized_evidence(compact, other, "edge-runs", child=path.parent.name)
                    else:
                        other = tmp_path / "audits" / path.name
                        assert main(["export-finalized-evidence", "--run-dir", str(compact), "--table",
                                     generated[path.name], "--output", str(other)]) == 0
                assert other.read_bytes() == path.read_bytes()
    export_descendants(full, tmp_path / "full-descendants.tsv")
    export_descendants(compact, tmp_path / "compact-descendants.tsv")
    assert (tmp_path / "full-descendants.tsv").read_bytes() == (tmp_path / "compact-descendants.tsv").read_bytes()
    assert any((full / "downward").rglob("breakpoints.json"))
    assert not any((compact / "downward").rglob("breakpoints.json"))
    assert not (compact / "nodes/inner/atomic_intervals.tsv").exists()
    assert not (compact / "nodes/root/merge_decisions.tsv").exists()
    assert not (compact / "projections/inner/psl_provenance.json").exists()
    assert (compact / "projections/inner/raw.psl").is_file()
    for node in ("inner", "root"):
        original, lean = (output / "nodes" / node for output in (full, compact))
        assert (lean / "summary.json").read_bytes() == (original / "summary.json").read_bytes()
        old_manifest, new_manifest = (
            json.loads((path / "manifest.json").read_text()) for path in (original, lean)
        )
        for field in ("unresolved_conflicts", "edge_run_counts"):
            assert new_manifest[field] == old_manifest[field]
        for name in new_manifest["output_checksums"].keys() & old_manifest["output_checksums"].keys():
            if name.endswith("_edge_runs.tsv"):
                compact_table = checkpoint_table(lean, new_manifest, name)
                assert compact_table.path.suffix == ".gz"
                assert read_edge_mapping_runs(compact_table) == read_edge_mapping_runs(original / name)
            else:
                assert new_manifest["output_checksums"][name] == old_manifest["output_checksums"][name], name
    for source, dest in (("nodes/A/parent_edge_runs.tsv", "nodes/inner/left_edge_runs.tsv"),
                         ("projections/inner/runs.tsv", "nodes/root/left_edge_runs.tsv")):
        source_path = checkpoint_output_path(compact, source)
        destination_path = checkpoint_output_path(compact, dest)
        assert source_path.samefile(destination_path)
        assert read_edge_mapping_runs(destination_path) == read_edge_mapping_runs(full / dest)


def test_chain_net_terminal_resumes_verified_stages_and_writes_compact_evidence(tmp_path, monkeypatch):
    hal = tmp_path / "test.hal"
    hal.touch()
    tools_dir = tmp_path / "tools"
    tools_dir.mkdir()
    tools = {}
    for name in terminal_edges.CHAIN_TOOLS:
        path = tools_dir / name
        path.touch()
        tools[name] = str(path)
    monkeypatch.setattr(workflow, "_tools", lambda names: {name: tools[name] for name in names})
    monkeypatch.setattr(workflow, "_read_hal_tree", lambda *_: ("(A:1,B:1)root;", "A\tA\nB\tB\nroot\troot\n"))
    monkeypatch.setattr(workflow, "run_local", lambda *_: None)

    def make_twobit(directory, _tools, _hal, genome):
        (directory / "genome.sizes").write_text(f"{genome}q\t1000\n")
        (directory / "genome.2bit").write_bytes(b"mock twoBit")

    monkeypatch.setattr(workflow, "make_twobit", make_twobit)
    output = tmp_path / "workflow"
    settings = tmp_path / "settings.json"
    settings.write_text(json.dumps({
        "terminal": {"method": "chain-net", "linear_gap": "medium"},
        "output": {"mode": "compact"},
    }))
    # Only stage the workflow, then drive each task explicitly to inject failures.
    hal.write_bytes(b"mock HAL")
    workflow.run_hal(hal, output, load_config(settings))
    for key in ("sequence-A", "sequence-root"):
        workflow.run_task(output, key)

    chain = "chain 100 rootq 1000 + 100 160 Aq 1000 + 10 70 1\n20 20 20\n20\n"
    net = "net Aq 1000\n fill 10 60 rootq + 100 60 id 1 ali 40 type top\n"
    calls = []
    fail_chain = True

    def native_command(self, tool, *_args, stdout="stdout.log"):
        nonlocal fail_chain
        directory = self.directory
        calls.append(tool)
        if tool == "axtChain" and fail_chain:
            fail_chain = False
            (directory / "unsorted.chain").write_text("aborted")
            raise ExtractionError("interrupted chain")
        if tool == "axtChain":
            assert not (directory / "unsorted.chain").exists()
        files = {
            "halLiftover": {"raw.psl": "mapping"},
            "pslPosTarget": {"positive-target.psl": "normalized mapping"},
            "axtChain": {"unsorted.chain": chain},
            "chainSort": {"score-sorted.chain": chain},
            "chainNet": {"target.net": "", "query.net": net},
            "netSyntenic": {"query.syntenic.net": net},
        }
        for filename, contents in files[tool].items():
            (directory / filename).write_text(contents)

    monkeypatch.setattr(terminal_edges.Commands, "run", native_command)
    path = output / "nodes" / "A"
    work = output / "work" / "terminal-A" / "chain-net"
    with pytest.raises(ExtractionError, match="interrupted chain"):
        workflow.run_task(output, "terminal-A")
    assert calls == ["halLiftover", "pslPosTarget", "axtChain"]
    state = json.loads((work / "chain-net-stages.json").read_text())
    assert len(state["stages"]) == 2
    assert not path.exists()

    import_terminal = workflow._import_terminal

    def interrupted_import(*_args, **_kwargs):
        raise RuntimeError("interrupted import")

    monkeypatch.setattr(workflow, "_import_terminal", interrupted_import)
    with pytest.raises(RuntimeError, match="interrupted import"):
        workflow.run_task(output, "terminal-A")
    assert calls[3:] == ["axtChain", "chainSort", "chainNet", "netSyntenic"]

    command_count = len(calls)
    with pytest.raises(RuntimeError, match="interrupted import"):
        workflow.run_task(output, "terminal-A")
    assert len(calls) == command_count

    # An altered intermediate invalidates that stage and the dependent steps.
    (work / "score-sorted.chain").write_text("damaged")
    monkeypatch.setattr(workflow, "_import_terminal", import_terminal)
    workflow.run_task(output, "terminal-A")
    assert calls[command_count:] == ["chainSort", "chainNet", "netSyntenic"]
    assert not (work / "positive-target.psl").exists()
    assert not (work / "unsorted.chain").exists()
    runner.audit_checkpoint(path)

    manifest = json.loads((path / "manifest.json").read_text())
    description = json.loads((output / "workflow.json").read_text())
    plan = build_traversal_plan(output / "hal-tree.nwk", output / "node-map.tsv")
    expected_tools = ["halLiftover", "pslPosTarget", "axtChain", "chainSort", "chainNet", "netSyntenic"]
    assert [tool.rsplit("/", 1)[1] for tool, *_ in manifest["commands"]] == expected_tools

    full = tmp_path / "full-package"
    import_terminal(full, work, {"format": "chain-net", "path": "query.syntenic.net",
                                "chains": "score-sorted.chain"}, plan, description["identity"], "A", "root")
    compact, detailed = (checkpoint_output_path(directory, "parent_edge_runs.tsv") for directory in (path, full))
    assert compact.stat().st_size < detailed.stat().st_size
    exact = read_edge_mapping_runs(detailed)
    assert len(exact) == 2 and exact[0].command == exact[1].command
    assert read_edge_mapping_runs(compact) == exact
    assert workflow._load_node(output, "A", description["identity"], terminal_runs=True).parent_edge_runs == tuple(exact)
    for filename in ("blocks.tsv", "node_occurrences.tsv", "leaf_occurrences.tsv"):
        assert (path / filename).read_bytes() == (full / filename).read_bytes()

    # A run can reconcile a compact terminal together with a full TSV checkpoint.
    other_work = tmp_path / "B-work"
    other_work.mkdir()
    (other_work / "commands.jsonl").write_text("[]\n")
    (other_work / "score-sorted.chain").write_text(chain.replace("Aq", "Bq"))
    (other_work / "query.syntenic.net").write_text(net.replace("Aq", "Bq"))
    descriptor = {"format": "chain-net", "path": "query.syntenic.net", "chains": "score-sorted.chain"}
    import_terminal(output / "nodes" / "B", other_work, descriptor, plan,
                    description["identity"], "B", "root")
    workflow.run_task(output, "reconcile-root")
    workflow.run_task(output, "finalize-root")
    audited = tmp_path / "audited.tsv"
    export_finalized_evidence(output, audited, "edge-runs", child="A")
    assert "command_rle" not in audited.read_text().splitlines()[0]
    assert [(run.child_start, run.child_end) for run in read_edge_mapping_runs(audited)] == [
        (10, 30), (50, 70),
    ]


def test_local_starts_independent_jobs_and_waits_for_dependencies(tmp_path, monkeypatch):
    tasks = workflow.task_graph(make_plan(tmp_path), "halsynteny")
    dependencies = {task.key: set(task.depends) for task in tasks}
    finished = set()
    barrier, lock = Barrier(2), Lock()

    def worker(_output, key):
        if key in {"terminal-A", "terminal-B"}:
            barrier.wait(timeout=5)
        with lock:
            assert dependencies[key] <= finished
            finished.add(key)

    monkeypatch.setattr(workflow, "ProcessPoolExecutor", ThreadPoolExecutor)
    monkeypatch.setattr(workflow, "run_task", worker)
    workflow.run_local(tmp_path, tasks, 2)
    assert finished == dependencies.keys()

    def failing_worker(_output, key):
        assert key != "reconcile-inner"
        if key == "terminal-A":
            raise RuntimeError("intentional failure")

    monkeypatch.setattr(workflow, "run_task", failing_worker)
    with pytest.raises(workflow.CheckpointError, match="terminal-A failed"):
        workflow.run_local(tmp_path, tasks, 2)


def test_slurm_passes_afterok_and_stage_overrides(tmp_path, monkeypatch):
    tasks = workflow.task_graph(make_plan(tmp_path), "halsynteny")
    invocations = {}

    def submit(cmd, **_):
        from subprocess import CompletedProcess
        key = next(arg.removeprefix("--job-name=ts-") for arg in cmd if arg.startswith("--job-name="))
        invocations[key] = cmd
        return CompletedProcess(cmd, 0, f"{len(invocations)};cluster\n", "")

    monkeypatch.setattr(workflow, "_tools", lambda _: {"sbatch": "/mock/sbatch"})
    monkeypatch.setattr(workflow.subprocess, "run", submit)
    result = workflow.submit_slurm(tmp_path, tasks, Slurm(
        partition="compute", default=Resource(cpus=2, memory="16G", time="01:00:00"),
        finalize=Resource(memory="64G"),
    ))
    for task in tasks:
        command = invocations[task.key]
        assert "--kill-on-invalid-dep=yes" in command
        assert "--partition=compute" in command
        deps = [arg for arg in command if arg.startswith("--dependency=")]
        assert deps == (["--dependency=afterok:" + ":".join(result["jobs"][key] for key in task.depends)]
                        if task.depends else [])
    assert {"--cpus-per-task=2", "--mem=64G", "--time=01:00:00"} <= set(invocations["finalize-root"])
    assert result["final_job"] == result["jobs"]["finalize-root"]


def test_export_projects_only_reached_bases_and_applies_final_filters(tmp_path):
    plan = make_plan(tmp_path)
    downward = tmp_path / "downward"
    downward.mkdir()
    (downward / "manifest.json").write_text("{}\n")
    block_fields = ("node", "coarse_block_id", "coarse_family_id", "chrom", "start", "end", "anchor")
    _table(downward / "coarse_blocks.tsv", block_fields,
           [dict(zip(block_fields, (node, node, "f", "chr1", start, end,
                                    "yes" if node == "root" else "no"), strict=True))
            for node, start, end in (("root", 0, 100), ("inner", 100, 140), ("A", 190, 220),
                                     ("B", 30, 40), ("C", 50, 60))])
    edge_fields = ("parent_node", "child_node", "parent_coarse_block_id", "child_coarse_block_id",
                   "parent_start", "parent_end", "child_start", "child_end", "strand", "coarse_family_link")
    _table(downward / "edge_support.tsv", edge_fields,
           [dict(zip(edge_fields, (parent, child, parent, child, p0, p1, c0, c1, strand, "yes"), strict=True))
            for parent, child, p0, p1, c0, c1, strand in (
                ("root", "inner", 0, 20, 100, 120, "+"),
                ("inner", "A", 110, 130, 190, 210, "-"),
                ("inner", "B", 125, 135, 30, 40, "+"),
                ("root", "C", 70, 80, 50, 60, "+"),
            )])
    filters = {"min_anchor_span_bp": 100, "min_leaf_aligned_bp": 10, "min_species": 2}
    export_final_blocks(tmp_path, plan, {}, filters)
    result = tmp_path / "final"
    assert (result / "COMPLETE").is_file()
    assert [(row["leaf_start"], row["leaf_end"], row["aligned_bp"])
            for row in _rows(result / "A.blocks.tsv")] == [("200", "210", "10")]
    assert list(_rows(result / "B.blocks.tsv")) == []
    assert [row["anchor_id"] for row in _rows(result / "C.blocks.tsv")] == ["root"]
    checkpoint = (result / "manifest.json").read_bytes()
    export_final_blocks(tmp_path, plan, {}, filters)
    assert (result / "manifest.json").read_bytes() == checkpoint
