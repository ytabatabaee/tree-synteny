"""Bottom-up checkpointed tree runner."""

from __future__ import annotations

import hashlib
import json
import platform
import resource
import shutil
import subprocess
import time
from collections import defaultdict
from collections.abc import Iterable
from dataclasses import asdict, dataclass, replace
from errno import EACCES, EMLINK, ENOSYS, EOPNOTSUPP, EPERM, EXDEV
from pathlib import Path

from . import __version__
from .checkpoints import (
    CheckpointError,
    checkpoint_checksum,
    checkpoint_output_path,
    checkpoint_table,
    compressed_path,
    optional_polytomy_audit,
    read_checkpoint_manifest,
)
from .extract import (
    EdgeExtractionResult,
    EdgeExtractor,
    FakeEdgeExtractor,
    HalEdgeExtractor,
    HalSyntenyLeafInitializer,
    NativeSegmentExtractor,
    is_hal_backend,
)
from .hal import inspect_hal
from .io import (
    LEAF_SEED_FIELDS,
    iter_edge_mapping_runs,
    iter_leaf_occurrences,
    iter_node_blocks,
    iter_node_occurrences,
    read_leaf_seed_blocks,
    write_atomic_intervals,
    write_conflicts,
    write_edge_mapping_runs,
    write_leaf_occurrences,
    write_merge_decisions,
    write_node_blocks,
    write_node_occurrences,
    write_node_statistics,
    write_parent_blocks,
    write_parent_gaps,
    write_projection_issues,
    write_projection_segments,
    write_provenance,
    write_reconciled_occurrences,
    write_summary,
    write_unmapped_edge_evidence,
)
from .models import (
    EdgeMappingRun,
    LeafOccurrence,
    NodeBlock,
    NodeBlockOccurrence,
    UnmappedEdgeEvidence,
)
from .reconcile import (
    BLOCK_AWARE_SEMANTICS,
    BLOCK_GAP_POLICIES,
    ReconcileConfig,
    ReconciledOccurrence,
    reconcile_node,
)
from .tree import TraversalPlan, build_traversal_plan
from .utils import WrittenDigest, effective_status, log_memory_phase, sha256_file

CHECKPOINT_SCHEMA_VERSION = "0.14.0"


@dataclass(frozen=True, slots=True)
class NodePackage:
    node_id: str
    hal_genome: str
    path: Path
    blocks: tuple[NodeBlock, ...]
    node_occurrences: tuple[NodeBlockOccurrence, ...]
    leaf_occurrences: tuple[LeafOccurrence, ...]
    manifest: dict[str, object]
    parent_edge_runs: tuple[EdgeMappingRun, ...] = ()


@dataclass(frozen=True, slots=True)
class RunTreeConfig:
    min_block_length: int = 50
    boundary_tolerance: int = 1
    max_merge_gap: int = 0
    copy_id_scope: str = "local"
    resume: bool = False
    force_node: str | None = None
    dry_run: bool = False
    backend: str = "fake"
    leaf_init: str = "supplied"
    hal_synteny_min_block_size: int | None = 50
    hal_synteny_max_anchor_distance: int | None = 1000
    close_unmerged_threshold: int = 1000
    fake_mappings: str | None = None
    saved_edges: str | None = None
    hal: str | None = None
    downward_refinement: bool = False
    reconciliation_policy: str = "common-refinement"
    native_index_dir: str | None = None
    region_chrom: str | None = None
    region_start: int | None = None
    region_end: int | None = None
    region_node: str | None = None
    max_child_gap: int = 0
    gap_tolerant: bool = False
    profile: bool = False
    profile_output: str | None = None
    compact_ancestry: bool = False
    block_gap_policy: str = "inherited"

    def __post_init__(self):
        if self.reconciliation_policy not in {"block-aware", "common-refinement", "segment-chaining", "anchor-chaining"}:
            raise ValueError("reconciliation_policy must be block-aware, common-refinement, segment-chaining, or anchor-chaining")
        if self.block_gap_policy not in BLOCK_GAP_POLICIES:
            raise ValueError(f"block_gap_policy must be one of {list(BLOCK_GAP_POLICIES)}")
        if self.block_gap_policy == "bounded" and self.reconciliation_policy != "block-aware":
            raise ValueError("bounded block gap policy requires block-aware reconciliation")
        region = (self.region_chrom, self.region_start, self.region_end)
        if any(value is not None for value in region) and not (
            self.region_chrom and self.region_start is not None and self.region_end is not None and
            0 <= self.region_start < self.region_end
        ):
            raise ValueError("region requires chrom, non-negative start, and end greater than start")


def init_leaf_packages(
    tree_path: str | Path, node_map_path: str | Path, leaf_blocks: str | Path, output_dir: str | Path
) -> None:
    plan = build_traversal_plan(tree_path, node_map_path)
    identity = {
        "version": __version__,
        "schema_version": CHECKPOINT_SCHEMA_VERSION,
        "tree_sha256": plan.tree_sha256,
        "node_map_sha256": plan.node_map_sha256,
        "leaf_seed_sha256": sha256_file(Path(leaf_blocks) / "leaf_blocks.tsv"),
        "backend": "leaf-init",
    }
    _init_leaf_packages_from_plan(plan, leaf_blocks, output_dir, False, identity, RunTreeConfig(leaf_init="supplied"))


def run_tree(
    *,
    tree_path: str | Path,
    node_map_path: str | Path,
    leaf_blocks: str | Path | None,
    output_dir: str | Path,
    config: RunTreeConfig,
) -> dict[str, object]:
    profile_started = time.perf_counter()
    profile_stages: dict[str, float] = defaultdict(float)
    profile_peak_rss = lambda: _peak_rss_bytes()
    hal_info: dict[str, object] | None = None
    stage_start = time.perf_counter()
    if is_hal_backend(config.backend) and not config.dry_run:
        provisional_plan = build_traversal_plan(tree_path, node_map_path)
        required = sorted(set(provisional_plan.node_to_hal.values()))
        hal_info = inspect_hal(config.hal or "", required_genomes=required, metadata_level="basic",
                               **({"require_liftover": False} if config.backend == "hal-synteny-overlay" else {}))
        plan = build_traversal_plan(tree_path, node_map_path, hal_info["parent_map"])
    else:
        plan = build_traversal_plan(tree_path, node_map_path)
    profile_stages["hal_index_initialization_and_validation"] += time.perf_counter() - stage_start
    output = Path(output_dir)
    if config.region_chrom is not None and config.region_node not in {None, plan.root.node_id}:
        raise CheckpointError("bounded native regions currently require the selected node to be the guide-tree root")
    nodes_dir = output / "nodes"
    if config.dry_run:
        extractor = None
    elif config.backend == "hal-native-segments":
        extractor = _build_extractor(config, output / ".native-cache")
    else:
        extractor = _build_extractor(config)
    identity = _run_identity(config, plan, leaf_blocks, hal_info)
    if config.backend == "saved" and extractor is not None:
        identity["saved_edges"] = extractor.identity
    if config.backend in {"hal-psl-conservative", "hal-psl-piecewise", "hal-synteny-overlay"} and extractor is not None:
        identity["psl_extractor"] = extractor.identity()
    plan_payload = {
        "tree_sha256": plan.tree_sha256,
        "node_map_sha256": plan.node_map_sha256,
        "steps": [asdict(step) for step in plan.steps],
        "output_dir": str(output),
        "backend": config.backend,
        "identity": identity,
    }
    if config.dry_run:
        output.mkdir(parents=True, exist_ok=True)
        _write_json_atomic(output / "dry-run-plan.json", plan_payload)
        return plan_payload

    stage_start = time.perf_counter()
    _init_leaf_packages_from_plan(plan, leaf_blocks, output, config.resume, identity, config, extractor)
    profile_stages["leaf_block_construction"] += time.perf_counter() - stage_start
    internal_extractor = extractor
    if config.reconciliation_policy == "block-aware" and config.backend == "hal-synteny-overlay":
        from .psl_extract import HalPslPiecewiseExtractor
        internal_extractor = HalPslPiecewiseExtractor(config.hal)
    forced = _forced_nodes(plan, config.force_node)
    for_block_aware = config.reconciliation_policy == "block-aware"
    reused: list[str] = []
    recomputed: list[str] = []

    for step in plan.steps:
        node_path = nodes_dir / step.node_id
        left_package, right_package = (
            load_package(nodes_dir / child, child, plan.node_to_hal[child],
                         include_occurrences=not config.compact_ancestry)
            for child in (step.left_child, step.right_child)
        )
        parameters = _parameters(config, plan, identity)
        child_checksums = _child_manifest_checksums(step, left_package, right_package)
        if (
            config.resume
            and step.node_id not in forced
            and _can_reuse(node_path, parameters, child_checksums, identity)
        ):
            del left_package, right_package
            reused.append(step.node_id)
            continue
        stage_start = time.perf_counter()
        left_result = _extract_child_edge(
            extractor if left_package.manifest.get("kind") == "leaf" else internal_extractor,
            left_package, step.left_child, step.node_id, step.left_hal_genome,
            step.hal_genome, left_package.blocks, block_aware=for_block_aware,
        )
        right_result = _extract_child_edge(
            extractor if right_package.manifest.get("kind") == "leaf" else internal_extractor,
            right_package, step.right_child, step.node_id, step.right_hal_genome,
            step.hal_genome, right_package.blocks, block_aware=for_block_aware,
        )
        profile_stages["native_edge_extraction"] += time.perf_counter() - stage_start
        _reconcile_checkpoint(step, plan, config, identity, node_path, left_package, right_package,
                              left_result, right_result, profile_stages)
        del left_package, right_package, left_result, right_result
        recomputed.append(step.node_id)
    _write_json_atomic(
        output / "run-summary.json",
        {
            "version": __version__,
    "schema_version": CHECKPOINT_SCHEMA_VERSION,
            "identity": identity,
            "reused_nodes": reused,
            "recomputed_nodes": recomputed,
            "hal_preflight": hal_info,
            "compact_ancestry": config.compact_ancestry,
        },
    )
    _write_tree_statistics(output, plan)
    if config.downward_refinement or config.reconciliation_policy == "block-aware":
        from .downward import refine_tree
        stage_start = time.perf_counter()
        refine_tree(tree_path=tree_path, node_map_path=node_map_path, output_dir=output,
                    resume=config.resume and not config.force_node)
        profile_stages["downward_refinement"] += time.perf_counter() - stage_start
    if config.profile:
        profile = {
            "version": "1",
            "wall_seconds": time.perf_counter() - profile_started,
            "stages_seconds": dict(sorted(profile_stages.items())),
            "peak_rss_bytes": profile_peak_rss(),
            "python": platform.python_version(),
            "platform": platform.platform(),
            "git_commit": _git_commit(),
        }
        profile_path = Path(config.profile_output) if config.profile_output else output / "profile.json"
        profile_path.parent.mkdir(parents=True, exist_ok=True)
        _write_json_atomic(profile_path, profile)
    return plan_payload


def _reconcile_checkpoint(step, plan, config, identity, node_path, left_package, right_package,
                          left_result, right_result, profile_stages, *, compact_output=False,
                          edge_sources=None):
    for_block_aware = config.reconciliation_policy == "block-aware"
    if for_block_aware:
        if config.backend in {"saved", "fake"}:
            left_result = _inherit_saved_evidence(left_package, left_result)
            right_result = _inherit_saved_evidence(right_package, right_result)
    else:
        from .block_inputs import namespace_hypothesis

        left_result = replace(left_result, runs=tuple(map(namespace_hypothesis, left_result.runs)))
        right_result = replace(right_result, runs=tuple(map(namespace_hypothesis, right_result.runs)))
    # Compact HAL workflows already validated the immutable edge tables. Decode
    # directly into the representation used by reconciliation and its counts.
    stream_edges = compact_output and edge_sources is not None and for_block_aware and config.backend == "hal-psl-piecewise"
    if stream_edges:
        left_runs, right_runs = (
            [run.to_parent_mapped_run() for run in iter_edge_mapping_runs(source)]
            for source in edge_sources
        )
        statistics_runs = (left_runs, right_runs)
    else:
        left_runs = [run.to_parent_mapped_run() for run in left_result.runs]
        right_runs = [run.to_parent_mapped_run() for run in right_result.runs]
        statistics_runs = (left_result.runs, right_result.runs)
    log_memory_phase("reconciliation", f"{step.node_id}: loaded {len(left_runs):,} and {len(right_runs):,} runs")
    stage_start = time.perf_counter()
    result = reconcile_node(
        left_runs,
        right_runs,
        parent_node=step.node_id,
        left_node=step.left_child,
        right_node=step.right_child,
        config=ReconcileConfig(
            min_block_length=config.min_block_length,
            boundary_tolerance=config.boundary_tolerance,
            max_merge_gap=config.max_merge_gap,
            max_child_gap=config.max_child_gap,
            gap_tolerant=config.gap_tolerant,
            copy_id_scope=config.copy_id_scope,
            preserve_atomic_boundaries=config.reconciliation_policy == "common-refinement",
            segment_chaining=config.reconciliation_policy == "segment-chaining",
            anchor_chaining=config.reconciliation_policy == "anchor-chaining",
            block_aware=config.reconciliation_policy == "block-aware",
            block_gap_policy=config.block_gap_policy,
            guide_tree_id=plan.tree_sha256,
        ),
        profile=profile_stages if config.profile else None,
        detailed_audit=not compact_output,
        keep_merge_decisions=left_result.edge_statistics is not None or right_result.edge_statistics is not None,
    )
    log_memory_phase("reconciliation", f"{step.node_id}: reconciled {len(result.blocks):,} blocks", started=stage_start)
    profile_stages["reconciliation_total"] += time.perf_counter() - stage_start
    del left_runs, right_runs
    node_blocks = tuple(
        NodeBlock(
            block.block_id,
            step.node_id,
            block.parent_chrom,
            block.parent_start,
            block.parent_end,
            block.classification,
            block.mapping_quality,
        )
        for block in result.blocks
    )
    node_occurrences = tuple(
        NodeBlockOccurrence(
            occurrence.block_id,
            step.node_id,
            occurrence.anc_chrom,
            occurrence.anc_start,
            occurrence.anc_end,
            occurrence.occurrence_id,
            occurrence.copy_id,
            occurrence.status,
            occurrence.child_block_id,
        )
        for occurrence in result.occurrences
    )
    stage_start = time.perf_counter()
    leaf_occurrences = () if config.compact_ancestry else tuple(
        _propagate_leaf_occurrences(result.occurrences, left_package, right_package)
    )
    profile_stages["leaf_occurrence_propagation"] += time.perf_counter() - stage_start
    manifest = _manifest(
        step,
        plan,
        config,
        left_package,
        right_package,
        *statistics_runs,
        left_result.unmapped,
        right_result.unmapped,
        left_result.tool_versions | right_result.tool_versions,
        result,
        identity,
    )
    manifest["warnings"] = sorted(set(manifest["warnings"]) | set(left_result.warnings) | set(right_result.warnings))
    manifest["edge_extractions"] = {
        side: {"backend": extraction.backend, "commands": extraction.commands,
               "tool_versions": extraction.tool_versions, "warnings": extraction.warnings}
        for side, extraction in (("left", left_result), ("right", right_result))
    }
    _update_node_statistics(result, left_package, right_package, left_result, right_result,
                            leaf_occurrences, runs_by_side=statistics_runs)
    del statistics_runs
    stage_start = time.perf_counter()
    _write_internal_checkpoint(
        node_path,
        node_blocks,
        node_occurrences,
        leaf_occurrences,
        result,
        left_result.runs,
        right_result.runs,
        left_result.unmapped,
        right_result.unmapped,
        manifest,
        config.close_unmerged_threshold,
        tuple((f"{side}_{name}", content) for side, extraction in (("left", left_result), ("right", right_result))
              for name, content in extraction.artifacts),
        compact_ancestry=config.compact_ancestry,
        compact_output=compact_output,
        edge_sources=edge_sources if for_block_aware and config.backend == "hal-psl-piecewise" else None,
    )
    profile_stages["checkpoint_serialization"] += time.perf_counter() - stage_start


def _peak_rss_bytes() -> int:
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return int(value if platform.system() == "Darwin" else value * 1024)


def _git_commit() -> str:
    try:
        return subprocess.check_output(("git", "rev-parse", "HEAD"), text=True).strip()
    except (OSError, subprocess.CalledProcessError):
        return ""


def load_package(path: str | Path, node_id: str, hal_genome: str, *, blocks_only=False,
                 include_occurrences=True) -> NodePackage:
    """Validate a checkpoint and load the tables required by its consumer."""
    package_path = Path(path)
    if not (package_path / "COMPLETE").exists():
        raise CheckpointError(f"incomplete checkpoint: {package_path}")
    blocks = tuple(iter_node_blocks(package_path / "blocks.tsv"))
    manifest = json.loads((package_path / "manifest.json").read_text(encoding="utf-8"))
    _validate_output_checksums(package_path, manifest)
    if blocks_only:
        return NodePackage(node_id, hal_genome, package_path, blocks, (), (), manifest)
    node_occurrences, leaf_occurrences = (), ()
    if include_occurrences:
        node_occurrences = tuple(iter_node_occurrences(package_path / "node_occurrences.tsv"))
        leaf_occurrences = tuple(iter_leaf_occurrences(package_path / "leaf_occurrences.tsv"))
    edge_path = checkpoint_output_path(package_path, "parent_edge_runs.tsv")
    edge_runs = tuple(iter_edge_mapping_runs(edge_path)) if edge_path.exists() else ()
    return NodePackage(node_id, hal_genome, package_path, blocks, node_occurrences, leaf_occurrences, manifest, edge_runs)


def _init_leaf_packages_from_plan(
    plan: TraversalPlan,
    leaf_blocks: str | Path | None,
    output_dir: str | Path,
    resume: bool,
    identity: dict[str, object],
    config: RunTreeConfig,
    extractor: EdgeExtractor | None = None,
) -> None:
    if config.leaf_init not in {"supplied", "halsynteny", "native", "saved"}:
        raise CheckpointError("leaf_init must be supplied, native, halsynteny, or saved")
    if config.leaf_init == "halsynteny":
        if not is_hal_backend(config.backend) or not config.hal:
            raise CheckpointError("--leaf-init halsynteny requires --hal and a HAL-backed backend")
        initializer_class = HalSyntenyLeafInitializer
        if config.backend == "hal-synteny-overlay":
            from .synteny_overlay import HalSyntenyOverlayLeafInitializer
            initializer_class = HalSyntenyOverlayLeafInitializer
        initializer = initializer_class(config.hal, min_block_size=config.hal_synteny_min_block_size,
                                         max_anchor_distance=config.hal_synteny_max_anchor_distance)
        _init_halsynteny_leaf_packages(plan, output_dir, identity, config, initializer, resume)
        return
    by_leaf: dict[str, list[dict[str, str]]] = defaultdict(list)
    leaves = {node_id for node_id, hal in plan.node_to_hal.items() if not any(step.node_id == node_id for step in plan.steps)}
    saved_sources = {}
    if config.leaf_init == "saved":
        if config.backend != "saved":
            raise CheckpointError("--leaf-init saved requires --backend saved")
        parents = {child: step.node_id for step in plan.steps for child in (step.left_child, step.right_child)}
        for leaf in sorted(leaves):
            sources = extractor.seed_blocks(leaf, parents[leaf])
            for block in sources:
                components = block.placements[0].components
                saved_sources[leaf, block.block_id] = block
                by_leaf[leaf].append({"leaf": leaf, "block_id": block.block_id,
                    "chrom": components[0].child_chrom, "start": min(p.child_start for p in components),
                    "end": max(p.child_end for p in components), "strand": "+", "copy_id": block.copy_id,
                    "status": "unique", "source": block.placements[0].provenance})
    elif config.leaf_init == "native":
        if not config.hal:
            raise CheckpointError("--hal is required with --leaf-init native")
        native = extractor if isinstance(extractor, NativeSegmentExtractor) else NativeSegmentExtractor(config.hal, Path(output_dir) / ".native-cache")
        for leaf in sorted(leaves):
            parent = next(step.hal_genome for step in plan.steps if step.left_child == leaf or step.right_child == leaf)
            for block in native.leaf_blocks(plan.node_to_hal[leaf], parent):
                by_leaf[leaf].append({"leaf": leaf, "block_id": block.block_id, "chrom": block.chrom,
                    "start": str(block.start), "end": str(block.end), "strand": "+", "copy_id": "1",
                    "status": "unique", "source": "halAlignedExtract-native-segment"})
    else:
        if leaf_blocks is None:
            raise CheckpointError("--leaf-blocks is required with --leaf-init supplied")
        source = Path(leaf_blocks)
        rows = read_leaf_seed_blocks(source / "leaf_blocks.tsv")
        for row in rows:
            by_leaf[row["leaf"]].append(row)
    for leaf in sorted(leaves):
        if leaf not in by_leaf:
            raise CheckpointError(f"leaf seed blocks missing records for {leaf!r}")
        path = Path(output_dir) / "nodes" / leaf
        leaf_parameters = _leaf_parameters(plan, identity, leaf)
        if (path / "COMPLETE").exists() and resume:
            if _can_reuse(path, leaf_parameters, {}, identity):
                continue
        elif (path / "COMPLETE").exists() and not resume:
            pass
        blocks: list[NodeBlock] = []
        node_occurrences: list[NodeBlockOccurrence] = []
        leaf_occurrences: list[LeafOccurrence] = []
        max_end_by_chrom: dict[str, int] = {}
        for index, row in enumerate(sorted(by_leaf[leaf], key=lambda r: (r["chrom"], int(r["start"]), r["block_id"])), start=1):
            if sorted(row) != sorted(LEAF_SEED_FIELDS):
                raise CheckpointError("invalid leaf seed row")
            start = int(row["start"])
            end = int(row["end"])
            previous_max_end = max_end_by_chrom.get(row["chrom"])
            if config.leaf_init != "saved" and previous_max_end is not None and start < previous_max_end:
                raise CheckpointError(f"overlapping seed blocks for leaf {leaf!r}")
            max_end_by_chrom[row["chrom"]] = max(previous_max_end or 0, end)
            block_id = row["block_id"]
            blocks.append(NodeBlock(block_id, leaf, row["chrom"], start, end, "leaf_seed", row["status"]))
            source_block = saved_sources.get((leaf, block_id))
            occurrence_id = source_block.occurrence_id if source_block is not None else f"{block_id}.node"
            node_occurrences.append(NodeBlockOccurrence(block_id, leaf, row["chrom"], start,
                end, occurrence_id, row["copy_id"], row["status"], block_id))
            if source_block is not None:
                components = source_block.placements[0].components
                for lo, hi in sorted({(p.child_start, p.child_end) for p in components}):
                    leaf_occurrences.append(LeafOccurrence(block_id, occurrence_id, leaf,
                        row["chrom"], lo, hi, "+", row["copy_id"], row["status"], row["source"],
                        leaf, row["chrom"], lo, hi))
                continue
            leaf_occurrences.append(
                LeafOccurrence(
                    block_id,
                    f"{block_id}.{index}",
                    leaf,
                    row["chrom"],
                    start,
                    end,
                    row["strand"],
                    row["copy_id"],
                    row["status"],
                    row["source"],
                    leaf,
                    row["chrom"],
                    start,
                    end,
                )
            )
        manifest = {
            "version": __version__,
            "schema_version": CHECKPOINT_SCHEMA_VERSION,
            "node_id": leaf,
            "hal_genome": plan.node_to_hal[leaf],
            "kind": "leaf",
            "tree_sha256": plan.tree_sha256,
            "node_map_sha256": plan.node_map_sha256,
            "parameters": leaf_parameters,
            "run_identity": identity,
            "warnings": [],
            "saved_block_groups": config.leaf_init == "saved",
        }
        _write_leaf_checkpoint(path, tuple(blocks), tuple(node_occurrences), tuple(leaf_occurrences), manifest)


def _extract_child_edge(
    extractor, package, child_node, parent_node, child_genome, parent_genome, blocks, *, block_aware=False,
    detailed_audit=True, allow_ancestor_path=False,
):
    if (package.manifest.get("grouped_halsynteny") and package.parent_edge_runs
            and package.manifest.get("parent_node") == parent_node):
        return EdgeExtractionResult(package.parent_edge_runs, (), "halSynteny-leaf",
                                    {"halSynteny": package.manifest.get("tool_version", "recorded")}, ())
    if getattr(extractor, "backend", "") == "hal-synteny-overlay" and package.manifest.get("kind") == "leaf":
        raw_path = package.path / "raw_halsynteny.psl"
        if raw_path.exists():
            return extractor.from_raw(child_node, parent_node, child_genome, parent_genome, blocks,
                raw_path.read_text(), tuple(package.manifest["command"]),
                package.manifest.get("stdout", ""), package.manifest.get("stderr", ""))
    if (package.parent_edge_runs and package.manifest.get("parent_node") == parent_node
            and getattr(extractor, "backend", "") != "hal-psl-piecewise"):
        return EdgeExtractionResult(package.parent_edge_runs, (), "halSynteny-leaf",
            {"halSynteny": package.manifest.get("tool_version", "recorded")}, (),
            ("leaf checkpoint contains exact halSynteny fragment mappings",))
    if getattr(extractor, "backend", "") == "saved":
        return extractor.extract(child_node, parent_node, child_genome, parent_genome, blocks,
                                 preserve_supplied=package.manifest.get("saved_block_groups", False))
    if block_aware:
        from .psl_extract import HalPslPiecewiseExtractor

        if isinstance(extractor, HalPslPiecewiseExtractor):
            def load_evidence():
                started = time.perf_counter()
                log_memory_phase("projection", "loading and indexing local evidence")
                evidence = _checkpoint_local_evidence(package)
                log_memory_phase("projection", "indexed local evidence", started=started)
                return evidence

            return extractor.extract(child_node, parent_node, child_genome, parent_genome, blocks,
                                     load_local_evidence=load_evidence,
                                     detailed_audit=detailed_audit, **(
                                         {"allow_ancestor_path": True} if allow_ancestor_path else {}
                                     ))
    return extractor.extract(child_node_id=child_node, parent_node_id=parent_node, child_hal_genome=child_genome,
                             parent_hal_genome=parent_genome, child_blocks=blocks)


def _checkpoint_local_evidence(package):
    from .local_evidence import LocalEvidence

    evidence_path = package.path / "local_evidence.tsv"
    return LocalEvidence(iter_node_blocks(evidence_path) if evidence_path.exists() else ())


def _inherit_saved_evidence(package, extraction):
    evidence = _checkpoint_local_evidence(package)
    blocks = {block.block_id: block for block in package.blocks}
    runs = tuple(piece for run in extraction.runs for piece in evidence.inherit(run, blocks[run.child_block_id]))
    return replace(extraction, runs=runs)


def _update_node_statistics(result, left_package, right_package, left_result, right_result,
                            leaf_occurrences, *, runs_by_side=None):
    if result.statistics is None:
        object.__setattr__(result, "statistics", {})
    if runs_by_side is None:
        runs_by_side = left_result.runs, right_result.runs
    sides = (("left", left_package, left_result), ("right", right_package, right_result))
    for (side, package, extraction), runs in zip(sides, runs_by_side, strict=True):
        if extraction.edge_statistics is not None:
            edge_stats = dict(extraction.edge_statistics)
            edge_stats["final_joint_parent_block_count"] = len(result.blocks)
            edge_stats["chain_boundary_merge_rejection_count"] = sum(
                "synteny_chain_boundary" in decision.rejection_reasons and len({
                    run.synteny_chain_id for run in runs
                    if run.synteny_chain_id and run.parent_chrom == decision.parent_chrom and
                       run.parent_start < decision.right_end and run.parent_end > decision.left_start
                }) > 1 for decision in result.merge_decisions)
            result.statistics[f"{side}_overlay_statistics"] = edge_stats
        input_blocks = {block.block_id for block in package.blocks}
        mapped_blocks = {run.child_block_id for run in runs}
        unmapped_evidence_blocks = {evidence.child_block_id for evidence in extraction.unmapped}
        expected_unmapped_blocks = input_blocks - mapped_blocks
        if unmapped_evidence_blocks != expected_unmapped_blocks:
            raise CheckpointError(
                f"{side} unmapped evidence does not match input minus mapped child blocks"
            )
        unmapped_blocks = expected_unmapped_blocks
        if mapped_blocks | unmapped_blocks != input_blocks or mapped_blocks & unmapped_blocks:
            raise CheckpointError(f"{side} mapped/unmapped child blocks do not cover input blocks")
        status_by_occurrence = {}
        for run in runs:
            # A PSL record or inherited subinterval does not create a second
            # input occurrence even if only the clean part has a copy label.
            occurrence = (run.child_block_id if extraction.block_states is not None
                          else (run.child_block_id, run.child_occurrence_id, run.copy_id))
            status_by_occurrence[occurrence] = effective_status(
                status_by_occurrence.get(occurrence, ""), run.status,
                run.inherited_barrier_status, run.current_edge_barrier_status,
            )
        result.statistics[f"{side}_input_block_count"] = len(input_blocks)
        result.statistics[f"{side}_mapped_child_block_count"] = len(mapped_blocks)
        result.statistics[f"{side}_unmapped_child_block_count"] = len(unmapped_blocks)
        result.statistics[f"{side}_mapping_occurrence_count"] = len(status_by_occurrence)
        result.statistics[f"{side}_mapping_run_count"] = len(runs)
        result.statistics[f"{side}_psl_hypothesis_count"] = len({
            (run.child_block_id, run.hypothesis_id) for run in runs if run.hypothesis_id
        })
        result.statistics[f"{side}_mapping_status_counts"] = {
            status: sum(value == status for value in status_by_occurrence.values())
            for status in ("unique", "duplicated", "ambiguous", "unaligned")
        }
        result.statistics[f"{side}_mapping_status_counts"]["unaligned"] += len(unmapped_evidence_blocks)
        result.statistics[f"{side}_unmapped_evidence_count"] = len(unmapped_evidence_blocks)
        side_denominator = len(status_by_occurrence) + len(unmapped_evidence_blocks)
        result.statistics[f"{side}_mapping_status_denominator"] = side_denominator
        if sum(result.statistics[f"{side}_mapping_status_counts"].values()) != side_denominator:
            raise CheckpointError(f"{side} mapping status counts do not reconcile with their denominator")
        result.statistics[f"{side}_effective_status_counts"] = dict(result.statistics[f"{side}_mapping_status_counts"])
        result.statistics[f"{side}_effective_status_denominator"] = side_denominator
        if extraction.block_states is not None:
            states = {state.child_block_id: state for state in extraction.block_states}
            if len(states) != len(extraction.block_states) or set(states) != input_blocks:
                raise CheckpointError(f"{side} PSL block states do not cover input blocks exactly")
            raw_counts = {status: sum(state.raw_mapping_outcome == status for state in states.values())
                          for status in ("unique", "ambiguous", "unaligned")}
            effective_counts = {status: sum(state.effective_status == status for state in states.values())
                                for status in ("unique", "duplicated", "ambiguous", "unaligned")}
            if (sum(raw_counts.values()) != len(input_blocks) or
                sum(effective_counts.values()) != len(input_blocks) or
                effective_counts != result.statistics[f"{side}_effective_status_counts"] or
                side_denominator != len(input_blocks)):
                raise CheckpointError(f"{side} raw/effective PSL status counts do not reconcile")
            for run in runs:
                state = states[run.child_block_id]
                if (status_by_occurrence[run.child_block_id] != state.effective_status
                        or run.raw_mapping_outcome != state.raw_mapping_outcome):
                    raise CheckpointError(f"{side} PSL run status disagrees with block state")
            for evidence in extraction.unmapped:
                state = states[evidence.child_block_id]
                if state.raw_mapping_outcome != "unaligned" or state.effective_status != "unaligned":
                    raise CheckpointError(f"{side} unmapped PSL outcome disagrees with block state")
                if (evidence.raw_mapping_outcome != state.raw_mapping_outcome or
                    evidence.inherited_barrier_status != state.inherited_barrier_status or
                    evidence.inherited_barrier_reason != state.inherited_barrier_reason):
                    raise CheckpointError(f"{side} unmapped PSL provenance disagrees with block state")
            result.statistics[f"{side}_raw_mapping_outcome_counts"] = raw_counts
            result.statistics[f"{side}_raw_mapping_outcome_denominator"] = len(input_blocks)
    result.statistics["leaf_occurrences_represented"] = len(leaf_occurrences)
    result.statistics["mapping_status_denominator"] = (
        result.statistics["left_mapping_status_denominator"] + result.statistics["right_mapping_status_denominator"]
    )
    result.statistics["mapping_status_counts"] = {
        status: sum(result.statistics[f"{side}_mapping_status_counts"][status] for side in ("left", "right"))
        for status in ("unique", "duplicated", "ambiguous", "unaligned")
    }
    if sum(result.statistics["mapping_status_counts"].values()) != result.statistics["mapping_status_denominator"]:
        raise CheckpointError("mapping status counts do not reconcile with their denominator")
    result.statistics["effective_status_counts"] = dict(result.statistics["mapping_status_counts"])
    result.statistics["effective_status_denominator"] = result.statistics["mapping_status_denominator"]
    if left_result.block_states is not None and right_result.block_states is not None:
        result.statistics["raw_mapping_outcome_counts"] = {
            status: sum(result.statistics[f"{side}_raw_mapping_outcome_counts"][status] for side in ("left", "right"))
            for status in ("unique", "ambiguous", "unaligned")
        }
        result.statistics["raw_mapping_outcome_denominator"] = sum(
            result.statistics[f"{side}_raw_mapping_outcome_denominator"] for side in ("left", "right"))
    # Keep the historical top-level names, but make them obey the same
    # logical-occurrence denominator as the side-specific diagnostics.
    for status in ("unique", "duplicated", "ambiguous", "unaligned"):
        result.statistics[f"{status}_mappings"] = result.statistics["mapping_status_counts"][status]


def _normalized_runs_checksum(runs: Iterable[EdgeMappingRun]) -> str:
    ordered = sorted(runs, key=lambda row: (
        row.child_node, row.child_block_id, row.child_occurrence_id, row.source_anchor_id,
    ))
    digest = hashlib.sha256(b"[")
    for index, run in enumerate(ordered):
        if index:
            digest.update(b",")
        digest.update(json.dumps(asdict(run), sort_keys=True, separators=(",", ":")).encode())
    digest.update(b"]\n")
    return digest.hexdigest()


def _init_halsynteny_leaf_packages(plan, output_dir, identity, config, initializer, resume):
    leaves = sorted({node_id for node_id in plan.node_to_hal if node_id not in {step.node_id for step in plan.steps}})
    parent_by_child = {child: step for step in plan.steps for child in (step.left_child, step.right_child)}
    for leaf in leaves:
        step = parent_by_child[leaf]
        path = Path(output_dir) / "nodes" / leaf
        existing_manifest = path / "manifest.json"
        if resume and path.joinpath("COMPLETE").exists() and existing_manifest.exists():
            stored = json.loads(existing_manifest.read_text(encoding="utf-8"))
            initializer.executable_version = str(stored.get("halsynteny_version", ""))
        else:
            initializer.probe_version()
        base_parameters = _leaf_parameters(plan, identity, leaf) | {"leaf_init": config.leaf_init,
            "min_block_size": config.hal_synteny_min_block_size, "max_anchor_distance": config.hal_synteny_max_anchor_distance,
            "halsynteny_executable": initializer.executable, "halsynteny_version": initializer.executable_version,
            "halsynteny_executable_sha256": initializer.executable_sha256}
        if path.joinpath("COMPLETE").exists() and resume and _can_reuse_halsynteny_leaf(
            path, base_parameters, identity, initializer, plan.node_to_hal[leaf], step.hal_genome, step.node_id, leaf
        ):
            continue
        result = initializer.initialize(leaf, step.node_id, plan.node_to_hal[leaf], step.hal_genome)
        parameters = base_parameters | {"raw_psl_sha256": hashlib.sha256(result.raw_psl.encode()).hexdigest(),
                                        "normalized_mapping_sha256": _normalized_runs_checksum(result.runs)}
        if path.joinpath("COMPLETE").exists() and resume and _can_reuse(path, parameters, {}, identity):
            continue
        blocks = tuple(result.blocks)
        grouped_halsynteny = config.reconciliation_policy == "block-aware"
        grouped_sources = {}
        if grouped_halsynteny:
            from .block_inputs import block_runs, psl_blocks_from_text
            for group in psl_blocks_from_text(result.raw_psl, "raw_halsynteny.psl"):
                grouped_sources[group.block_id] = group
            blocks = tuple(
                NodeBlock(group.block_id, leaf, pairs[0].child_chrom,
                          min(pair.child_start for pair in pairs), max(pair.child_end for pair in pairs),
                          "halsynteny_chain")
                for group in grouped_sources.values() for pairs in (group.placements[0].components,)
            )
            grouped_runs = tuple(block_runs(grouped_sources.values(), leaf, step.node_id))
            result = replace(result, runs=grouped_runs)
            parameters["normalized_mapping_sha256"] = _normalized_runs_checksum(grouped_runs)
        runs_by_occurrence: dict[tuple[str, str, str], list[EdgeMappingRun]] = defaultdict(list)
        for run in result.runs:
            runs_by_occurrence[(run.child_block_id, run.child_occurrence_id, run.copy_id)].append(run)
        node_occ_rows = []
        leaf_occ_rows = []
        for block in blocks:
            if grouped_halsynteny:
                group = grouped_sources[block.block_id]
                node_occ_rows.append(NodeBlockOccurrence(block.block_id, leaf, block.chrom,
                    block.start, block.end, group.occurrence_id, group.copy_id, "unique", block.block_id))
                for pair in group.placements[0].components:
                    leaf_occ_rows.append(LeafOccurrence(block.block_id, group.occurrence_id,
                        leaf, block.chrom, pair.child_start, pair.child_end, "+", group.copy_id,
                        "unique", "halSynteny", leaf, block.chrom, pair.child_start, pair.child_end))
                continue
            alternatives = sorted((key, rows) for key, rows in runs_by_occurrence.items() if key[0] == block.block_id)
            for (_, occurrence_id, copy_id), rows in alternatives:
                status = rows[0].status
                qstart = min(row.child_start for row in rows)
                qend = max(row.child_end for row in rows)
                node_occ_rows.append(NodeBlockOccurrence(block.block_id, leaf, block.chrom, qstart, qend,
                    occurrence_id, copy_id, status, block.block_id))
                leaf_occ_rows.append(LeafOccurrence(block.block_id, occurrence_id, leaf, block.chrom, qstart, qend,
                    "+", copy_id, status, "halSynteny", leaf, block.chrom, qstart, qend))
        node_occ = tuple(node_occ_rows)
        leaf_occ = tuple(leaf_occ_rows)
        manifest = {"version": __version__, "schema_version": CHECKPOINT_SCHEMA_VERSION, "node_id": leaf,
                    "hal_genome": plan.node_to_hal[leaf], "parent_node": step.node_id, "kind": "leaf",
                    "tree_sha256": plan.tree_sha256, "node_map_sha256": plan.node_map_sha256,
                    "parameters": parameters, "run_identity": identity, "grouped_halsynteny": grouped_halsynteny,
                    "tool_version": result.tool_versions.get("halSynteny", "unknown"),
                    "hal_sha256": initializer.hal_checksum, "command": list(result.command),
                    "raw_psl_sha256": hashlib.sha256(result.raw_psl.encode()).hexdigest(),
                    "normalized_mapping_sha256": _normalized_runs_checksum(result.runs),
                    "query_genome": plan.node_to_hal[leaf], "target_genome": step.hal_genome,
                    "logical_child": leaf, "logical_parent": step.node_id,
                    "halsynteny_executable": result.executable, "halsynteny_version": result.version,
                    "halsynteny_executable_sha256": initializer.executable_sha256,
                    "stdout": result.stdout, "stderr": result.stderr,
                    "warnings": ["halSynteny transitivity has not been established"]}
        leaf_summary = {"version": __version__, "blocks": len(blocks), "leaf_occurrences": len(leaf_occ), "initializer": "halsynteny"}
        leaf_provenance = {"command": result.command, "stdout": result.stdout, "stderr": result.stderr,
            "hal_sha256": initializer.hal_checksum, "tree_sha256": plan.tree_sha256,
            "node_map_sha256": plan.node_map_sha256, "query_genome": plan.node_to_hal[leaf],
            "target_genome": step.hal_genome, "logical_child": leaf, "logical_parent": step.node_id,
            "halsynteny_executable": result.executable, "halsynteny_version": result.version,
            "halsynteny_executable_sha256": initializer.executable_sha256,
            "raw_psl_sha256": hashlib.sha256(result.raw_psl.encode()).hexdigest(),
            "normalized_mapping_sha256": _normalized_runs_checksum(result.runs)}
        _write_checkpoint_files(path, {
            "blocks.tsv": lambda p, value=blocks: write_node_blocks(p, value),
            "node_occurrences.tsv": lambda p, value=node_occ: write_node_occurrences(p, value),
            "leaf_occurrences.tsv": lambda p, value=leaf_occ: write_leaf_occurrences(p, value),
            "parent_edge_runs.tsv": lambda p, value=result.runs: write_edge_mapping_runs(p, value),
            "raw_halsynteny.psl": lambda p, value=result.raw_psl: p.write_text(value, encoding="utf-8"),
            "provenance.json": lambda p, value=leaf_provenance: p.write_text(json.dumps(value, sort_keys=True, indent=2) + "\n", encoding="utf-8"),
            "summary.json": lambda p, value=leaf_summary: write_summary(p, value),
        }, manifest)


def _propagate_leaf_occurrences(
    reconciled: tuple[ReconciledOccurrence, ...],
    left_package: NodePackage,
    right_package: NodePackage,
) -> list[LeafOccurrence]:
    from .ancestry import project_leaf_link

    occurrence_lookup = {
        "left": _index_leaf_occurrences(left_package.leaf_occurrences),
        "right": _index_leaf_occurrences(right_package.leaf_occurrences),
    }
    output = []
    for link in reconciled:
        for row in occurrence_lookup[link.child_side].get((link.child_block_id, link.chrom), ()):
            projected = project_leaf_link(row, link)
            if projected is not None:
                output.append(projected)
    return sorted(output, key=lambda item: (item.block_id, item.leaf, item.chrom,
                                            item.start, item.end, item.occurrence_id))


def _index_leaf_occurrences(occurrences: tuple[LeafOccurrence, ...]):
    """Index descendant occurrences by child block and node chromosome."""
    indexed: dict[tuple[str, str], list[LeafOccurrence]] = defaultdict(list)
    for occurrence in occurrences:
        indexed[(occurrence.block_id, occurrence.node_chrom)].append(occurrence)
    return {
        key: tuple(sorted(rows, key=lambda row: (
            row.node_start, row.node_end, row.leaf, row.occurrence_id,
        )))
        for key, rows in indexed.items()
    }


def _write_leaf_checkpoint(
    path: Path,
    blocks: tuple[NodeBlock, ...],
    node_occurrences: tuple[NodeBlockOccurrence, ...],
    leaf_occurrences: tuple[LeafOccurrence, ...],
    manifest: dict[str, object],
) -> None:
    _write_checkpoint_files(path, {
        "blocks.tsv": lambda p: write_node_blocks(p, blocks),
        "node_occurrences.tsv": lambda p: write_node_occurrences(p, node_occurrences),
        "leaf_occurrences.tsv": lambda p: write_leaf_occurrences(p, leaf_occurrences),
        "summary.json": lambda p: write_summary(p, {"version": __version__, "blocks": len(blocks), "leaf_occurrences": len(leaf_occurrences)}),
    }, manifest)


def _write_internal_checkpoint(
    path: Path,
    blocks: tuple[NodeBlock, ...],
    node_occurrences: tuple[NodeBlockOccurrence, ...],
    leaf_occurrences: tuple[LeafOccurrence, ...],
    result,
    left_runs: tuple[EdgeMappingRun, ...],
    right_runs: tuple[EdgeMappingRun, ...],
    left_unmapped: tuple[UnmappedEdgeEvidence, ...],
    right_unmapped: tuple[UnmappedEdgeEvidence, ...],
    manifest: dict[str, object],
    close_unmerged_threshold: int = 1000,
    extraction_artifacts: tuple[tuple[str, str], ...] = (),
    compact_ancestry: bool = False,
    *,
    compact_output: bool = False,
    edge_sources: tuple[Path, Path] | None = None,
) -> None:
    writers = {
        "blocks.tsv": lambda p: write_node_blocks(p, blocks),
        "node_occurrences.tsv": lambda p: write_node_occurrences(p, node_occurrences),
        "leaf_occurrences.tsv": lambda p: write_leaf_occurrences(p, leaf_occurrences),
        "parent_blocks.tsv": lambda p: write_parent_blocks(p, result.blocks),
        "final_parent_blocks.tsv": lambda p: write_parent_blocks(p, result.final_blocks),
        "ancestry_links.tsv": lambda p: write_reconciled_occurrences(p, result.occurrences),
        "left_edge_runs.tsv": lambda p: write_edge_mapping_runs(p, left_runs),
        "right_edge_runs.tsv": lambda p: write_edge_mapping_runs(p, right_runs),
        "left_unmapped_edge_evidence.tsv": lambda p: write_unmapped_edge_evidence(p, left_unmapped),
        "right_unmapped_edge_evidence.tsv": lambda p: write_unmapped_edge_evidence(p, right_unmapped),
        "summary.json": lambda p: write_summary(p, {"version": __version__, "blocks": len(blocks), "leaf_occurrences": len(leaf_occurrences), "ancestry_links": len(result.occurrences), "compact_ancestry": compact_ancestry, "conflicts": result.conflict_count, "unmapped_edge_evidence": len(left_unmapped) + len(right_unmapped), "node_statistics": result.statistics or {}, "merge_rejection_counts": (result.statistics or {}).get("merge_rejection_counts", {})}),
    }
    if compact_output:
        manifest = manifest | {"output_mode": "compact"}
        if edge_sources is not None:
            for side, source in zip(("left", "right"), edge_sources, strict=True):
                writers[f"{side}_edge_runs.tsv"] = lambda p, source=source: _link_edge_table(source, p)
        if result.blocks == result.final_blocks:
            writers["final_parent_blocks.tsv"] = lambda p: _link_or_copy(p.with_name("parent_blocks.tsv"), p)
    else:
        writers.update({
            "atomic_intervals.tsv": lambda p: write_atomic_intervals(p, result.atomic_intervals),
            "provenance.tsv": lambda p: write_provenance(p, result.provenance),
            "conflicts.tsv": lambda p: write_conflicts(p, result.conflicts),
            "merge_decisions.tsv": lambda p: write_merge_decisions(p, result.merge_decisions),
            "close_unmerged_pairs.tsv": lambda p: write_merge_decisions(
                p, (d for d in result.merge_decisions if not d.can_merge and d.parent_gap <= close_unmerged_threshold
                    and "different_parent_chromosome" not in d.rejection_reasons)
            ),
        })
    if manifest["parameters"]["reconciliation_policy"] == "block-aware":
        writers["parent_gaps.tsv"] = lambda p: write_parent_gaps(p, result.parent_gaps)
        writers["projection_segments.tsv"] = lambda p: write_projection_segments(p, result.projection_segments)
        writers["projection_issues.tsv"] = lambda p: write_projection_issues(p, result.projection_issues)
        writers["local_evidence.tsv"] = lambda p: write_node_blocks(p, result.local_evidence)
    if compact_ancestry:
        writers["boundary_events.tsv"] = lambda p: _write_boundary_events(p, blocks)
    writers.update({name: (lambda p, value=content: p.write_text(value, encoding="utf-8"))
                    for name, content in extraction_artifacts})
    _write_checkpoint_files(path, writers, manifest)


def _link_or_copy(source: Path, dest: Path) -> None:
    """Reuse an immutable checkpoint table where the filesystem supports hard links."""
    try:
        dest.hardlink_to(source)
    except OSError as exc:
        if exc.errno not in {EACCES, EMLINK, ENOSYS, EOPNOTSUPP, EPERM, EXDEV}:
            raise
        shutil.copyfile(source, dest)


def _link_edge_table(source, dest):
    _link_or_copy(source, compressed_path(dest) if source.suffix == ".gz" else dest)


def _write_checkpoint_files(path: Path, writers: dict[str, object], manifest: dict[str, object]) -> None:
    tmp = path.with_name(path.name + ".tmp")
    backup = path.with_name(path.name + ".backup")
    if tmp.exists():
        shutil.rmtree(tmp)
    if backup.exists():
        shutil.rmtree(backup)
    tmp.mkdir(parents=True)
    written = {filename: writer(tmp / filename) for filename, writer in writers.items()}
    checksums = {filename: result if isinstance(result, WrittenDigest) else
                 checkpoint_checksum(checkpoint_output_path(tmp, filename))
                 for filename, result in sorted(written.items())}
    manifest = dict(manifest)
    manifest["output_checksums"] = checksums
    _write_json_atomic(tmp / "manifest.json", manifest)
    checksums["manifest.json"] = sha256_file(tmp / "manifest.json")
    (tmp / "COMPLETE").write_text("complete\n", encoding="utf-8")
    try:
        if path.exists():
            path.replace(backup)
        tmp.replace(path)
    except OSError:
        if path.exists():
            shutil.rmtree(path)
        if backup.exists():
            backup.replace(path)
        raise
    if backup.exists():
        shutil.rmtree(backup)


def _write_boundary_events(path: Path, blocks: tuple[NodeBlock, ...]) -> None:
    with path.open("w", encoding="utf-8") as stream:
        stream.write("block_id\tnode\tchrom\tstart\tend\n")
        stream.writelines(f"{block.block_id}\t{block.node}\t{block.chrom}\t{block.start}\t{block.end}\n"
                          for block in blocks)


def _manifest(
    step,
    plan: TraversalPlan,
    config: RunTreeConfig,
    left_package: NodePackage,
    right_package: NodePackage,
    left_runs,
    right_runs,
    left_unmapped,
    right_unmapped,
    tool_versions: dict[str, str],
    result,
    identity: dict[str, object],
) -> dict[str, object]:
    return {
        "version": __version__,
        "schema_version": CHECKPOINT_SCHEMA_VERSION,
        "node_id": step.node_id,
        "hal_genome": step.hal_genome,
        "children": [step.left_child, step.right_child],
        "child_hal_genomes": [step.left_hal_genome, step.right_hal_genome],
        "tree_sha256": plan.tree_sha256,
        "node_map_sha256": plan.node_map_sha256,
        "input_checkpoint_checksums": {
            step.left_child: sha256_file(left_package.path / "manifest.json"),
            step.right_child: sha256_file(right_package.path / "manifest.json"),
        },
        "parameters": _parameters(config, plan, identity),
        "run_identity": identity,
        "extraction_backend": config.backend,
        "tool_versions": tool_versions,
        "edge_run_counts": {"left": len(left_runs), "right": len(right_runs)},
        "unmapped_edge_counts": {"left": len(left_unmapped), "right": len(right_unmapped)},
        "unresolved_conflicts": result.conflict_count,
        "warnings": list(result.warnings),
    }


def _run_identity(
    config: RunTreeConfig,
    plan: TraversalPlan,
    leaf_blocks: str | Path | None,
    hal_info: dict[str, object] | None,
) -> dict[str, object]:
    leaf_seed = Path(leaf_blocks) / "leaf_blocks.tsv" if leaf_blocks is not None else None
    identity: dict[str, object] = {
        "version": __version__,
        "schema_version": CHECKPOINT_SCHEMA_VERSION,
        "tree_sha256": plan.tree_sha256,
        "node_map_sha256": plan.node_map_sha256,
        "leaf_seed_sha256": sha256_file(leaf_seed) if leaf_seed is not None and leaf_seed.exists() else "",
        "backend": config.backend,
        "fake_mapping_sha256": sha256_file(config.fake_mappings) if config.fake_mappings else "",
        "saved_manifest_sha256": sha256_file(config.saved_edges) if config.saved_edges else "",
        "reconciliation_semantics": (BLOCK_AWARE_SEMANTICS if config.reconciliation_policy == "block-aware"
                                     else "paired-block-membership-v1"),
        "reconciliation_policy": config.reconciliation_policy,
    }
    if config.reconciliation_policy == "block-aware":
        identity.update(
            block_gap_policy=config.block_gap_policy,
            max_merge_gap=config.max_merge_gap,
            max_child_gap=config.max_child_gap,
        )
    from .downward import downward_identity
    identity["downward"] = downward_identity()
    if hal_info is not None:
        identity["hal_sha256"] = hal_info.get("hal_sha256", "")
        identity["hal_path"] = hal_info.get("hal_path", "")
        identity["hal_tools"] = hal_info.get("tools", {})
    return identity


def _leaf_parameters(plan: TraversalPlan, identity: dict[str, object], leaf: str) -> dict[str, object]:
    return {
        "version": __version__,
        "schema_version": CHECKPOINT_SCHEMA_VERSION,
        "tree_sha256": plan.tree_sha256,
        "node_map_sha256": plan.node_map_sha256,
        "leaf": leaf,
        "identity": identity,
    }


def _child_manifest_checksums(
    step,
    left_package: NodePackage,
    right_package: NodePackage,
) -> dict[str, str]:
    return {
        step.left_child: sha256_file(left_package.path / "manifest.json"),
        step.right_child: sha256_file(right_package.path / "manifest.json"),
    }


def _parameters(config: RunTreeConfig, plan: TraversalPlan, identity: dict[str, object] | None = None) -> dict[str, object]:
    return {
        "min_block_length": config.min_block_length,
        "boundary_tolerance": config.boundary_tolerance,
        "max_merge_gap": config.max_merge_gap,
        "max_child_gap": config.max_child_gap,
        "gap_tolerant": config.gap_tolerant,
        "block_gap_policy": config.block_gap_policy,
        "copy_id_scope": config.copy_id_scope,
        "leaf_init": config.leaf_init,
        "hal_synteny_min_block_size": config.hal_synteny_min_block_size,
        "hal_synteny_max_anchor_distance": config.hal_synteny_max_anchor_distance,
        "close_unmerged_threshold": config.close_unmerged_threshold,
        "reconciliation_policy": config.reconciliation_policy,
        "compact_ancestry": config.compact_ancestry,
        "tree_sha256": plan.tree_sha256,
        "node_map_sha256": plan.node_map_sha256,
        "version": __version__,
        "schema_version": CHECKPOINT_SCHEMA_VERSION,
        "identity": identity or {},
    }


def _can_reuse(
    path: Path,
    parameters: dict[str, object],
    child_manifest_checksums: dict[str, str],
    identity: dict[str, object],
) -> bool:
    if not (path / "COMPLETE").exists():
        return False
    manifest = json.loads((path / "manifest.json").read_text(encoding="utf-8"))
    if manifest.get("schema_version") not in {CHECKPOINT_SCHEMA_VERSION}:
        raise CheckpointError(f"stale checkpoint schema for {path}")
    if manifest.get("parameters") != parameters:
        raise CheckpointError(f"stale checkpoint parameters for {path}")
    if manifest.get("run_identity", identity) != identity:
        raise CheckpointError(f"stale checkpoint input identity for {path}")
    if child_manifest_checksums and manifest.get("input_checkpoint_checksums") != child_manifest_checksums:
        raise CheckpointError(f"stale child checkpoint identity for {path}")
    _validate_output_checksums(path, manifest)
    return True


def _can_reuse_halsynteny_leaf(
    path: Path,
    parameters: dict[str, object],
    identity: dict[str, object],
    initializer: HalSyntenyLeafInitializer,
    query_genome: str,
    target_genome: str,
    parent_node: str,
    logical_child: str,
) -> bool:
    manifest = json.loads((path / "manifest.json").read_text(encoding="utf-8"))
    if manifest.get("schema_version") != CHECKPOINT_SCHEMA_VERSION:
        raise CheckpointError(f"stale checkpoint schema for {path}")
    stored_parameters = manifest.get("parameters", {})
    if any(stored_parameters.get(key) != value for key, value in parameters.items()):
        raise CheckpointError(f"stale checkpoint parameters for {path}")
    if manifest.get("run_identity", identity) != identity:
        raise CheckpointError(f"stale checkpoint input identity for {path}")
    expected = {
        "hal_sha256": initializer.hal_checksum,
        "query_genome": query_genome,
        "target_genome": target_genome,
        "logical_child": logical_child,
        "logical_parent": parent_node,
        "halsynteny_executable": initializer.executable,
        "halsynteny_version": initializer.executable_version,
        "halsynteny_executable_sha256": initializer.executable_sha256,
    }
    if manifest.get("hal_sha256") != expected["hal_sha256"] or any(
        manifest.get(key) != value for key, value in expected.items()
    ):
        raise CheckpointError(f"stale checkpoint leaf identity for {path}")
    _validate_output_checksums(path, manifest)
    raw_path = path / "raw_halsynteny.psl"
    runs_path = path / "parent_edge_runs.tsv"
    raw_sha = sha256_file(raw_path)
    normalized_sha = _normalized_runs_checksum(iter_edge_mapping_runs(runs_path))
    if raw_sha != manifest.get("raw_psl_sha256") or normalized_sha != manifest.get("normalized_mapping_sha256"):
        raise CheckpointError(f"stale checkpoint mapping identity for {path}")
    return True


def _validate_output_checksums(path: Path, manifest: dict[str, object]) -> None:
    for filename, expected in manifest.get("output_checksums", {}).items():
        target = checkpoint_output_path(path, filename)
        if not target.exists():
            if optional_polytomy_audit(manifest, filename):
                continue
            raise CheckpointError(f"checkpoint output is missing: {target}")
        found = checkpoint_checksum(target)
        if found != expected:
            raise CheckpointError(f"checksum mismatch for {target}")


def audit_checkpoint(path: Path) -> None:
    """Verify the checkpoint's data and any retained historical audit logs."""
    manifest, _ = read_checkpoint_manifest(path)
    _validate_output_checksums(path, manifest)


def _forced_nodes(plan: TraversalPlan, force_node: str | None) -> set[str]:
    if force_node is None:
        return set()
    parent_by_child: dict[str, str] = {}
    for step in plan.steps:
        parent_by_child[step.left_child] = step.node_id
        parent_by_child[step.right_child] = step.node_id
    forced: set[str] = {force_node}
    current = force_node
    while current in parent_by_child:
        current = parent_by_child[current]
        forced.add(current)
    return forced


def _build_extractor(config: RunTreeConfig, cache_dir: str | Path | None = None) -> EdgeExtractor:
    if config.backend == "saved":
        from .block_inputs import SavedEdgeExtractor
        if not config.saved_edges:
            raise CheckpointError("--saved-edges is required with --backend saved")
        return SavedEdgeExtractor(
            config.saved_edges, preserve_occurrences=config.reconciliation_policy == "block-aware",
        )
    if config.backend == "fake":
        if not config.fake_mappings:
            raise CheckpointError("--fake-mappings is required for the fake backend")
        return FakeEdgeExtractor(config.fake_mappings)
    if config.backend == "hal-native-segments":
        if config.fake_mappings:
            return NativeSegmentExtractor(config.fake_mappings)
        if not config.hal:
            raise CheckpointError("--hal is required for hal-native-segments when --fake-mappings is absent")
        region = None
        if config.region_chrom is not None and config.region_start is not None and config.region_end is not None:
            region = (config.region_chrom, config.region_start, config.region_end)
        return NativeSegmentExtractor(config.hal, cache_dir, config.native_index_dir, region)
    if is_hal_backend(config.backend):
        if not config.hal:
            raise CheckpointError("--hal is required for the HAL backend")
        if config.backend == "hal-synteny-overlay":
            from .synteny_overlay import HalSyntenyEdgeExtractor
            return HalSyntenyEdgeExtractor(config.hal, min_block_size=config.hal_synteny_min_block_size,
                max_anchor_distance=config.hal_synteny_max_anchor_distance)
        if config.backend == "hal-psl-conservative":
            from .psl_extract import HalPslConservativeExtractor

            return HalPslConservativeExtractor(config.hal)
        if config.backend == "hal-psl-piecewise":
            from .psl_extract import HalPslPiecewiseExtractor

            return HalPslPiecewiseExtractor(config.hal)
        return HalEdgeExtractor(config.hal)
    raise CheckpointError(f"unknown extraction backend: {config.backend}")


def _write_json_atomic(path: Path, payload: dict[str, object]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    write_summary(tmp, payload)
    tmp.replace(path)


def _write_tree_statistics(output: Path, plan: TraversalPlan) -> None:
    rows = []
    class_rows = []
    rejection_rows = []
    for step in plan.steps:
        directory = output / "nodes" / step.node_id
        manifest, _ = read_checkpoint_manifest(directory)
        table = checkpoint_table(directory, manifest, "summary.json")
        with table.open_text() as stream:
            summary = json.load(stream)
        stats = dict(summary.get("node_statistics", {})); stats["node"] = step.node_id
        rows.append(stats)
        for classification, count in sorted(stats.get("classification_counts", {}).items()):
            class_rows.append({"node": step.node_id, "classification": classification, "count": count,
                               "covered_bp": stats.get("classification_bp", {}).get(classification, 0)})
        for reason, count in sorted(stats.get("merge_rejection_counts", {}).items()):
            rejection_rows.append({"node": step.node_id, "reason": reason, "count": count})
    write_node_statistics(output / "node_statistics.tsv", rows)
    write_node_statistics(output / "node_classifications.tsv", class_rows)
    write_node_statistics(output / "merge_rejection_summary.tsv", rejection_rows)
