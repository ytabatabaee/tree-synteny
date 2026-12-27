"""Run a HAL tree as dependent terminal, projection, reconciliation and export jobs."""

from __future__ import annotations

import fcntl
import json
import re
import shlex
import shutil
import subprocess
import sys
from collections import defaultdict
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from contextlib import contextmanager
from dataclasses import asdict, dataclass
from pathlib import Path
from tempfile import mkdtemp
from time import perf_counter

from .block_inputs import block_runs, read_block_source
from .checkpoints import checkpoint_output_path, checkpoint_table, compressed_path
from .extract import EdgeExtractionResult
from .hal import _run_hal_stats
from .io import (
    PROJECTION_UNMAPPED_TABLE,
    iter_edge_mapping_runs,
    iter_unmapped_edge_evidence,
    write_edge_mapping_runs,
    write_leaf_occurrences,
    write_node_blocks,
    write_node_occurrences,
    write_unmapped_edge_evidence,
)
from .models import (
    EdgeBlockState,
    LeafOccurrence,
    NodeBlock,
    NodeBlockOccurrence,
    UnmappedEdgeEvidence,
)
from .psl_extract import PIECEWISE_STATUS_POLICY_VERSION, HalPslPiecewiseExtractor
from .runner import (
    CHECKPOINT_SCHEMA_VERSION,
    CheckpointError,
    RunTreeConfig,
    _can_reuse,
    _child_manifest_checksums,
    _extract_child_edge,
    _leaf_parameters,
    _parameters,
    _reconcile_checkpoint,
    _run_identity,
    _write_checkpoint_files,
    _write_json_atomic,
    _write_tree_statistics,
    load_package,
)
from .terminal_edges import CHAIN_TOOLS, extract_terminal, make_twobit
from .tree import build_traversal_plan, parse_newick
from .utils import log_memory_phase, sha256_file
from .workflow_config import WorkflowConfig


@dataclass(frozen=True)
class Task:
    kind: str
    node: str
    depends: tuple[str, ...] = ()

    @property
    def key(self):
        return f"{self.kind}-{self.node}"


def task_graph(plan, method):
    by_node = {step.node_id: step for step in plan.steps}
    if not by_node:
        raise ValueError("run-hal needs a rooted HAL tree with at least two leaves")
    tasks = []
    sequence_genomes = set()
    for step in plan.steps:
        incoming = []
        for child in step.child_ids:
            if child in by_node:
                task = Task("project", child, (f"reconcile-{child}",))
            else:
                prereqs = ()
                if method == "chain-net":
                    genomes = (plan.node_to_hal[child], step.hal_genome)
                    sequence_genomes.update(genomes)
                    prereqs = tuple(f"sequence-{genome}" for genome in genomes)
                task = Task("terminal", child, prereqs)
            tasks.append(task)
            incoming.append(task.key)
        tasks.append(Task("reconcile", step.node_id, tuple(incoming)))
    tasks.append(Task("finalize", plan.root.node_id, (f"reconcile-{plan.root.node_id}",)))
    return [*(Task("sequence", genome) for genome in sorted(sequence_genomes)), *tasks]


@contextmanager
def _lock(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        yield lock.fileno()


def _read_json(path):
    return json.loads(path.read_text())


def _file_stamp(path):
    stat = path.stat()
    return {"size": stat.st_size, "mtime_ns": stat.st_mtime_ns}


def _tools(names):
    tools = {}
    for name in sorted(set(names)):
        executable = shutil.which(name)
        if not executable:
            raise ValueError(f"missing required tool on PATH: {name}")
        tools[name] = str(Path(executable).resolve())
    return tools


def _read_hal_tree(hal, hal_stats):
    text = _run_hal_stats(hal_stats, hal, "--tree")
    tree_lines = [line.strip() for line in text.splitlines() if line.strip().endswith(";")]
    if len(tree_lines) != 1:
        raise ValueError("halStats --tree must return one named binary Newick tree")
    newick = tree_lines[0]
    pending = [parse_newick(newick)]
    nodes = []
    while pending:
        node = pending.pop()
        if node.label is None or not re.fullmatch(r"[A-Za-z0-9_.-]+", node.label) or node.label in {".", ".."}:
            raise ValueError("run-hal requires named HAL nodes with filesystem-safe genome IDs")
        nodes.append(node.node_id)
        pending.extend(node.children)
    return newick, "".join(f"{node}\t{node}\n" for node in sorted(nodes))


def _inputs(output):
    return output / "hal-tree.nwk", output / "node-map.tsv"


def _runtime(hal, science):
    return RunTreeConfig(
        hal=str(hal), backend="hal-psl-piecewise", reconciliation_policy="block-aware",
        min_block_length=1, compact_ancestry=True, leaf_init=science["terminal"]["method"],
        hal_synteny_min_block_size=science["terminal"]["min_block_size"],
        hal_synteny_max_anchor_distance=science["terminal"]["max_anchor_distance"],
        **science["reconciliation"],
    )


def run_hal(hal, output_dir, config: WorkflowConfig, *, executor="local", resume=False, dry_run=False):
    hal, output = Path(hal).resolve(), Path(output_dir).resolve()
    if not hal.is_file() or not hal.stat().st_size or hal.suffix == ".gz":
        raise ValueError("run-hal needs a nonempty decompressed HAL file")
    output.mkdir(parents=True, exist_ok=True)
    with _lock(output / ".locks" / "prepare.lock"):
        tree, node_map = _inputs(output)
        manifest = output / "workflow.json"
        if manifest.exists() and not (resume or dry_run):
            raise CheckpointError("workflow already exists; use --resume or select a fresh output directory")
        old = _read_json(manifest) if manifest.exists() else None
        stamp = _file_stamp(hal)
        if old is not None and (old["hal"] != str(hal) or old["hal_stamp"] != stamp):
            raise CheckpointError("HAL file changed since this workflow was prepared")
        if old is None and any((output / name).exists()
                               for name in ("nodes", "downward", "final", "projections", "sequences")):
            raise CheckpointError("output directory already has checkpoints; select a fresh directory")
        stats = _tools(("halStats",))["halStats"]
        newick, mapping = _read_hal_tree(hal, stats)
        if old is None:
            tree.write_text(newick + "\n")
            node_map.write_text(mapping)
        elif tree.read_text() != newick + "\n" or node_map.read_text() != mapping:
            raise CheckpointError("saved HAL tree or node map changed")
        plan = build_traversal_plan(tree, node_map)
        tasks = task_graph(plan, config.terminal.method)
        plan_payload = {"root": plan.root.node_id, "tasks": [asdict(task) | {"key": task.key} for task in tasks]}
        if config.output.mode == "compact":
            plan_payload["output"] = asdict(config.output)
        if dry_run:
            _write_json_atomic(output / "dry-run-plan.json", plan_payload)
            return plan_payload

        tools = _tools(("halStats", "halLiftover", "halSynteny") if config.terminal.method == "halsynteny"
                       else CHAIN_TOOLS)
        science = config.science()
        hal_checksum = old["identity"]["hal_sha256"] if old is not None else sha256_file(hal)
        if _file_stamp(hal) != stamp:
            raise CheckpointError("HAL file changed during preparation")
        identity = _run_identity(_runtime(hal, science), plan, None, {
            "hal_path": str(hal),
            "hal_sha256": hal_checksum,
            "tools": {name: {"path": path, "sha256": sha256_file(path)} for name, path in tools.items()},
        }) | {"workflow_schema": 1, "science": science,
              "projection_status_policy": PIECEWISE_STATUS_POLICY_VERSION}
        payload = plan_payload | {"hal": str(hal), "hal_stamp": stamp, "identity": identity, "tools": tools}
        if old is not None:
            # Normalize tuple dependencies exactly as persisted by the manifest.
            if json.loads(json.dumps(payload)) != old:
                raise CheckpointError("workflow inputs, tools or parameters changed; use a fresh output directory")
        else:
            _write_json_atomic(manifest, payload)

    if executor == "slurm":
        with _lock(output / ".locks" / "submission.lock"):
            return submit_slurm(output, tasks, config.execution.slurm)
    if executor != "local":
        raise ValueError(f"unknown executor: {executor}")
    run_local(output, tasks, config.execution.workers)
    return plan_payload


def run_local(output, tasks, workers):
    ready = set()
    pending = {task.key: task for task in tasks}
    running = {}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        while pending or running:
            for key, task in list(pending.items()):
                if len(running) >= workers:
                    break
                if set(task.depends) <= ready:
                    running[pool.submit(run_task, output, key)] = key
                    del pending[key]
            if not running:
                raise CheckpointError("invalid workflow dependency graph")
            done, _ = wait(running, return_when=FIRST_COMPLETED)
            for future in done:
                key = running.pop(future)
                try:
                    future.result()
                except Exception as exc:
                    for other in running:
                        other.cancel()
                    raise CheckpointError(f"task {key} failed: {exc}") from exc
                ready.add(key)


def submit_slurm(output, tasks, settings):
    sbatch = _tools(("sbatch",))["sbatch"]
    logs = output / "slurm"
    logs.mkdir(exist_ok=True)
    result = {"jobs": {}, "final_job": None}
    ledger = logs / "jobs.json"
    if ledger.exists():
        # Preserve the most recent previous submission while logging this one.
        ledger.replace(logs / "previous-jobs.json")
    for task in tasks:
        resource = settings.resources(task.kind)
        command = [
            sbatch, "--parsable", "--kill-on-invalid-dep=yes", f"--job-name=ts-{task.key}",
            f"--cpus-per-task={resource.cpus}", f"--output={logs / '%x-%j.log'}",
            f"--chdir={output}",
        ]
        for flag, value in (("mem", resource.memory), ("time", resource.time),
                            ("partition", settings.partition), ("account", settings.account)):
            if value is not None:
                command.append(f"--{flag}={value}")
        if task.depends:
            ids = ":".join(result["jobs"][key] for key in task.depends)
            command.append(f"--dependency=afterok:{ids}")
        worker = [sys.executable, "-m", "tree_synteny.cli", "_hal-task", str(output), task.key]
        command.append("--wrap=" + shlex.join(worker))
        submitted = subprocess.run(command, check=False, capture_output=True, text=True)
        if submitted.returncode:
            raise CheckpointError(f"sbatch failed for {task.key}: {submitted.stderr.strip()}")
        job_id = submitted.stdout.strip().partition(";")[0]
        if not job_id.isdecimal():
            raise CheckpointError(f"unexpected sbatch response for {task.key}: {submitted.stdout.strip()}")
        result["jobs"][task.key] = job_id
        if task.kind == "finalize":
            result["final_job"] = job_id
        _write_json_atomic(ledger, result)
    return result


def _outgoing(output, package, parent, *, load_runs=True):
    if package.manifest.get("kind") == "leaf":
        manifest, method = package.manifest, package.manifest["terminal_method"]
        if manifest["parent_node"] != parent:
            raise CheckpointError(f"terminal mapping targets a different parent: {package.node_id}")
        return (EdgeExtractionResult(package.parent_edge_runs, (), method, {},
                                     tuple(map(tuple, manifest["commands"]))),
                checkpoint_output_path(package.path, "parent_edge_runs.tsv"))
    path = output / "projections" / package.node_id
    if not (path / "COMPLETE").is_file():
        raise CheckpointError(f"incomplete projection checkpoint: {path}")
    metadata = _read_json(path / "manifest.json")
    expected = _dependency(package)
    if metadata["parameters"] != {"child_manifest": expected, "parent": parent}:
        raise CheckpointError(f"projection is stale: {path}")
    _can_reuse(path, metadata["parameters"], {}, package.manifest["run_identity"])
    payload = _read_json(path / "extraction.json")
    unmapped_table = checkpoint_table(path, metadata, PROJECTION_UNMAPPED_TABLE, required=False)
    if unmapped_table is None:
        unmapped = tuple(UnmappedEdgeEvidence(**row) for row in payload.pop("unmapped"))
    else:
        unmapped = tuple(iter_unmapped_edge_evidence(unmapped_table))
    block_states = payload.pop("block_states")
    if block_states is not None:
        block_states = tuple(EdgeBlockState(**row) for row in block_states)
    source = checkpoint_output_path(path, "runs.tsv")
    return EdgeExtractionResult(
        tuple(iter_edge_mapping_runs(source)) if load_runs else (), unmapped,
        payload["backend"], payload["tool_versions"], tuple(map(tuple, payload["commands"])),
        tuple(payload["warnings"]), (), block_states,
        payload["edge_statistics"],
    ), source


def _dependency(package):
    return sha256_file(package.path / "manifest.json")


def _load_node(output, node, identity, *, terminal_runs=False):
    package = load_package(output / "nodes" / node, node, node, blocks_only=not terminal_runs,
                           include_occurrences=False)
    if package.manifest.get("run_identity") != identity:
        raise CheckpointError(f"node checkpoint belongs to a different workflow: {node}")
    return package


def _save_project(output, identity, description, package, parent, *, compact_output=False):
    path = output / "projections" / package.node_id
    parameters = {"child_manifest": _dependency(package), "parent": parent}
    if _can_reuse(path, parameters, {}, identity):
        return
    if identity.get("projection_status_policy") != PIECEWISE_STATUS_POLICY_VERSION:
        raise CheckpointError("ancestral projection policy changed; use a fresh workflow directory")
    tools = description["tools"]
    extractor = HalPslPiecewiseExtractor(
        description["hal"], hal_checksum=identity["hal_sha256"],
        hal_liftover=tools["halLiftover"], hal_stats=tools["halStats"],
    )
    extracted = _extract_child_edge(
        extractor, package, package.node_id, parent, package.hal_genome, parent, package.blocks,
        block_aware=True, detailed_audit=not compact_output,
        allow_ancestor_path=bool(identity.get("soft_polytomies")),
    )
    payload = {name: getattr(extracted, name) for name in
               ("backend", "tool_versions", "commands", "warnings", "edge_statistics")}
    payload["block_states"] = (None if extracted.block_states is None else
                               [asdict(row) for row in extracted.block_states])
    writers = {name: (lambda dest, value=value: dest.write_text(value))
               for name, value in extracted.artifacts}
    writers.update({
        "runs.tsv": lambda dest: _write_workflow_edge(dest, extracted.runs, compact_output),
        "extraction.json": lambda dest: _write_json_atomic(dest, payload),
        PROJECTION_UNMAPPED_TABLE: lambda dest: write_unmapped_edge_evidence(
            compressed_path(dest) if compact_output else dest, extracted.unmapped, checksum=True,
        ),
    })
    manifest = _manifest_parameters(identity, parameters)
    if compact_output:
        manifest["output_mode"] = "compact"
    log_memory_phase("projection", f"writing checkpoint with {len(extracted.runs):,} runs")
    started = perf_counter()
    _write_checkpoint_files(path, writers, manifest)
    log_memory_phase("projection", "published projection checkpoint", started=started)


def _manifest_parameters(identity, parameters):
    return {"schema_version": CHECKPOINT_SCHEMA_VERSION, "parameters": parameters, "run_identity": identity}


def _write_workflow_edge(dest, runs, compact):
    return write_edge_mapping_runs(compressed_path(dest) if compact else dest, runs,
                                   checksum=True, compact=compact)


def _attempt(output, task):
    path = output / "work" / task.key
    path.mkdir(parents=True, exist_ok=True)
    return Path(mkdtemp(prefix="attempt-", dir=path))


def _sequence(output, task, description):
    path = output / "sequences" / task.node
    identity = description["identity"]
    parameters = {"genome": task.node}
    if _can_reuse(path, parameters, {}, identity):
        return
    work = _attempt(output, task)
    make_twobit(work, description["tools"], description["hal"], task.node)
    writers = {file.name: (lambda dest, src=file: shutil.move(src, dest))
               for file in work.iterdir() if file.name in {"genome.2bit", "genome.sizes"}}
    _write_checkpoint_files(path, writers, _manifest_parameters(identity, parameters))


def _terminal(output, task, plan, description, parent, *, compact_output=False, lock_fd=None):
    leaf = task.node
    identity = description["identity"]
    path = output / "nodes" / leaf
    parameters = _leaf_parameters(plan, identity, leaf) | {"parent": parent}
    if _can_reuse(path, parameters, {}, identity):
        return
    method = identity["science"]["terminal"]
    chain_net = method["method"] == "chain-net"
    if chain_net:
        for genome in (leaf, parent):
            if not _can_reuse(output / "sequences" / genome, {"genome": genome}, {}, identity):
                raise CheckpointError(f"incomplete sequence cache: {genome}")
        work = output / "work" / task.key / "chain-net"
        work.mkdir(parents=True, exist_ok=True)
    else:
        work = _attempt(output, task)
    # A running native tool also keeps the lock if its Python worker is killed.
    descriptor = extract_terminal(work, description["tools"], description["hal"], leaf, parent,
                                  method, output / "sequences", lock_fd=lock_fd)
    _import_terminal(path, work, descriptor, plan, identity, leaf, parent,
                     compact_output=compact_output)
    if chain_net:
        for name in ("positive-target.psl", "unsorted.chain"):
            (work / name).unlink(missing_ok=True)


def _import_terminal(path, work, descriptor, plan, identity, leaf, parent, *, compact_output=False):
    method = identity["science"]["terminal"]
    parameters = _leaf_parameters(plan, identity, leaf) | {"parent": parent}
    groups, inputs = read_block_source(descriptor, work)
    seeds, occurrences = [], []
    for group in groups:
        pairs = group.placements[0].components
        chrom = pairs[0].child_chrom
        start, end = min(pair.child_start for pair in pairs), max(pair.child_end for pair in pairs)
        block, occurrence = group.block_id, group.occurrence_id
        seeds.append(NodeBlock(block, leaf, chrom, start, end, "leaf_seed", "unique"))
        occurrences.append(NodeBlockOccurrence(
            block, leaf, chrom, start, end, occurrence, group.copy_id, "unique", block,
        ))

    def descendant_rows():
        for group in groups:
            for pair in group.placements[0].components:
                yield LeafOccurrence(
                    group.block_id, group.occurrence_id, leaf, pair.child_chrom,
                    pair.child_start, pair.child_end, "+", group.copy_id, "unique", method["method"],
                    leaf, pair.child_chrom, pair.child_start, pair.child_end,
                )
    manifest = _manifest_parameters(identity, parameters) | {
        "kind": "leaf", "node_id": leaf, "hal_genome": leaf, "parent_node": parent,
        "tree_sha256": plan.tree_sha256, "node_map_sha256": plan.node_map_sha256,
        "terminal_method": method["method"], "work_dir": str(work),
        "source_files": {file.name: sha256_file(file) for file in inputs},
        "commands": [json.loads(line) for line in (work / "commands.jsonl").read_text().splitlines()],
    }
    started = perf_counter()
    _write_checkpoint_files(path, {
        "blocks.tsv": lambda dest: write_node_blocks(dest, seeds, checksum=True),
        "node_occurrences.tsv": lambda dest: write_node_occurrences(dest, occurrences, checksum=True),
        "leaf_occurrences.tsv": lambda dest: write_leaf_occurrences(
            dest, descendant_rows(), checksum=True,
        ),
        "parent_edge_runs.tsv": lambda dest: _write_workflow_edge(
            dest, block_runs(groups, leaf, parent), compact_output,
        ),
        "summary.json": lambda dest: _write_json_atomic(dest, {"blocks": len(seeds)}),
    }, manifest)
    log_memory_phase("terminal", f"published {leaf} checkpoint", started=started)


def run_task(directory, key):
    output = Path(directory)
    description = _read_json(output / "workflow.json")
    kind, node = next(((item["kind"], item["node"]) for item in description["tasks"]
                       if item["key"] == key), (None, None))
    if kind is None:
        raise ValueError(f"unknown workflow task: {key}")
    with _lock(output / ".locks" / f"{key}.lock") as lock_fd:
        if _file_stamp(Path(description["hal"])) != description["hal_stamp"]:
            raise CheckpointError("HAL file changed since workflow preparation")
        tree, node_map = _inputs(output)
        identity = description["identity"]
        soft_polytomies = bool(identity.get("soft_polytomies"))
        plan = build_traversal_plan(tree, node_map, allow_polytomy=soft_polytomies)
        parents = {child: step.node_id for step in plan.steps for child in step.child_ids}
        if (plan.tree_sha256, plan.node_map_sha256) != (identity["tree_sha256"], identity["node_map_sha256"]):
            raise CheckpointError("workflow tree or node map changed")
        config = _runtime(description["hal"], identity["science"])
        compact_output = description.get("output", {}).get("mode") == "compact"
        if kind == "sequence":
            _sequence(output, Task(kind, node), description)
        elif kind == "terminal":
            _terminal(output, Task(kind, node), plan, description, parents[node],
                      compact_output=compact_output, lock_fd=lock_fd)
        elif kind == "project":
            log_memory_phase("projection", f"validating saved input for {node}")
            started = perf_counter()
            package = _load_node(output, node, identity)
            log_memory_phase("projection", f"loaded {len(package.blocks):,} saved blocks", started=started)
            _save_project(output, identity, description, package, parents[node], compact_output=compact_output)
        elif kind == "reconcile":
            step = next(step for step in plan.steps if step.node_id == node)
            if len(step.child_ids) > 2:
                from .polytomy_checkpoint import reconcile_checkpoint

                reconcile_checkpoint(output, step, plan, config, identity)
                return
            ancestors = {item.node_id for item in plan.steps}
            log_memory_phase("reconciliation", f"{node}: validating child checkpoints")
            left, right = (
                _load_node(output, child, identity, terminal_runs=not compact_output and child not in ancestors)
                for child in (step.left_child, step.right_child)
            )
            path = output / "nodes" / node
            if not _can_reuse(path, _parameters(config, plan, identity),
                              _child_manifest_checksums(step, left, right), identity):
                left_result, left_source = _outgoing(output, left, node, load_runs=not compact_output)
                right_result, right_source = _outgoing(output, right, node, load_runs=not compact_output)
                _reconcile_checkpoint(
                    step, plan, config, identity, path, left, right,
                    left_result, right_result, defaultdict(float),
                    compact_output=compact_output, edge_sources=(left_source, right_source),
                )
        elif kind == "finalize":
            from .downward import refine_tree
            from .final_blocks import export_final_blocks

            refine_tree(tree_path=tree, node_map_path=node_map, output_dir=output, resume=True,
                        compact_output=compact_output, allow_polytomy=soft_polytomies)
            _write_tree_statistics(output, plan)
            export_final_blocks(output, plan, identity, identity["science"]["filters"])
        else:
            raise CheckpointError(f"unknown workflow task type: {kind}")
