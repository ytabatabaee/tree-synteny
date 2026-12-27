"""Command-line interface."""

from __future__ import annotations

import argparse
import json
import sys
from collections import Counter, defaultdict
from dataclasses import asdict
from pathlib import Path

from . import __version__
from .ancestry import get_descendant_occurrences
from .audit import audit_liftover
from .audit_workflow import (
    assess_audit,
    plan_audit,
    run_audit,
    sample_intervals,
    summarize_audit,
)
from .builder import BuildConfig, build_blocks
from .hal import inspect_hal, write_hal_info
from .io import (
    read_parent_runs,
    read_runs,
    validate_parent_runs,
    write_atomic_intervals,
    write_blocks,
    write_conflicts,
    write_occurrences,
    write_parent_blocks,
    write_parent_gaps,
    write_parent_runs,
    write_projection_issues,
    write_projection_segments,
    write_provenance,
    write_reconciled_occurrences,
    write_summary,
)
from .reconcile import (
    BLOCK_AWARE_SEMANTICS,
    BLOCK_GAP_POLICIES,
    ReconcileConfig,
    checksum,
    reconcile_node,
)
from .runner import RunTreeConfig, audit_checkpoint, init_leaf_packages, run_tree
from .source_diagnostic import source_aware_liftover
from .tree import build_traversal_plan


def _build(args: argparse.Namespace) -> int:
    runs = read_runs(args.runs)
    result = build_blocks(
        runs,
        BuildConfig(
            min_block_length=args.min_block_length,
            min_species=args.min_species,
            include_ambiguous=args.include_ambiguous,
        ),
    )
    prefix = Path(args.output_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    blocks_path = Path(f"{prefix}.blocks.tsv")
    occurrences_path = Path(f"{prefix}.occurrences.tsv")
    summary_path = Path(f"{prefix}.summary.json")
    write_blocks(blocks_path, result.blocks)
    write_occurrences(occurrences_path, result.occurrences)
    write_summary(
        summary_path,
        {
            "version": __version__,
            "input_runs": len(runs),
            "blocks": len(result.blocks),
            "occurrences": len(result.occurrences),
            "discarded_atoms": result.discarded_atoms,
            "parameters": {
                "min_block_length": args.min_block_length,
                "min_species": args.min_species,
                "include_ambiguous": args.include_ambiguous,
            },
            "outputs": {
                "blocks": str(blocks_path),
                "occurrences": str(occurrences_path),
            },
        },
    )
    print(f"wrote {len(result.blocks)} blocks and {len(result.occurrences)} occurrences")
    return 0


def _validate(args: argparse.Namespace) -> int:
    runs = read_runs(args.runs)
    ancestors = sorted({run.ancestor for run in runs})
    if len(ancestors) > 1:
        raise ValueError(f"input contains multiple ancestors: {', '.join(ancestors)}")
    print(f"valid: {len(runs)} runs, {len({r.species for r in runs})} species")
    return 0


def _validate_parent(args: argparse.Namespace) -> int:
    records = read_parent_runs(args.runs)
    errors, warnings = validate_parent_runs(records, args.parent_node)
    for warning in warnings:
        print(f"warning: {warning}", file=sys.stderr)
    if errors:
        raise ValueError("; ".join(errors))
    print(f"valid: {len(records)} parent-mapped runs, {len(warnings)} warning(s)")
    return 0


def _reconcile(args: argparse.Namespace) -> int:
    from .block_inputs import read_source

    def read_side(side, child):
        path = Path(getattr(args, f"{side}_runs") or getattr(args, f"{side}_source"))
        if getattr(args, f"{side}_runs"):
            return read_parent_runs(path), {str(path): checksum(path.read_bytes())}
        spec = json.loads(path.read_text())
        _, runs, files = read_source(spec, path.parent, child, args.parent_node)
        return ([row.to_parent_mapped_run() for row in runs],
                {str(file): checksum(file.read_bytes()) for file in (path, *files)})

    left, left_sources = read_side("left", args.left_node)
    right, right_sources = read_side("right", args.right_node)
    for label, records in (("left", left), ("right", right)):
        errors, warnings = validate_parent_runs(records, args.parent_node, block_aware=True)
        if errors:
            raise ValueError(f"{label} input: {'; '.join(errors)}")
        for warning in warnings:
            print(f"warning: {label} input: {warning}", file=sys.stderr)
    config = ReconcileConfig(
        min_block_length=args.min_block_length,
        boundary_tolerance=args.boundary_tolerance,
        max_merge_gap=args.max_merge_gap,
        max_child_gap=args.max_child_gap,
        gap_tolerant=args.gap_tolerant,
        copy_id_scope=args.copy_id_scope,
        guide_tree_id=args.guide_tree_id,
        block_aware=True,
        block_gap_policy=args.block_gap_policy,
    )
    result = reconcile_node(
        left,
        right,
        parent_node=args.parent_node,
        left_node=args.left_node,
        right_node=args.right_node,
        config=config,
    )
    prefix = Path(args.output_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    paths = {
        "blocks": Path(f"{prefix}.blocks.tsv"),
        "final_blocks": Path(f"{prefix}.final_blocks.tsv"),
        "occurrences": Path(f"{prefix}.occurrences.tsv"),
        "atomic_intervals": Path(f"{prefix}.atomic_intervals.tsv"),
        "provenance": Path(f"{prefix}.provenance.tsv"),
        "conflicts": Path(f"{prefix}.conflicts.tsv"),
        "parent_gaps": Path(f"{prefix}.parent_gaps.tsv"),
        "left_mapping_evidence": Path(f"{prefix}.left_mapping_evidence.tsv"),
        "right_mapping_evidence": Path(f"{prefix}.right_mapping_evidence.tsv"),
        "projection_segments": Path(f"{prefix}.projection_segments.tsv"),
        "projection_issues": Path(f"{prefix}.projection_issues.tsv"),
        "summary": Path(f"{prefix}.summary.json"),
    }
    write_parent_blocks(paths["blocks"], result.blocks)
    write_parent_blocks(paths["final_blocks"], result.final_blocks)
    write_reconciled_occurrences(paths["occurrences"], result.occurrences)
    write_atomic_intervals(paths["atomic_intervals"], result.atomic_intervals)
    write_provenance(paths["provenance"], result.provenance)
    write_conflicts(paths["conflicts"], result.conflicts)
    write_parent_gaps(paths["parent_gaps"], result.parent_gaps)
    write_parent_runs(paths["left_mapping_evidence"], sorted(left, key=lambda run: run.record_id))
    write_parent_runs(paths["right_mapping_evidence"], sorted(right, key=lambda run: run.record_id))
    write_projection_segments(paths["projection_segments"], result.projection_segments)
    write_projection_issues(paths["projection_issues"], result.projection_issues)

    class_counts = Counter(atom.classification for atom in result.atomic_intervals)
    class_bp: dict[str, int] = defaultdict(int)
    for atom in result.atomic_intervals:
        class_bp[atom.classification] += atom.parent_end - atom.parent_start
    status_counts = Counter(record.status for record in left + right)
    denominator = len(left) + len(right)
    fractions = {
        status: (status_counts[status] / denominator if denominator else 0.0)
        for status in ("unique", "duplicated", "ambiguous", "unaligned")
    }
    write_summary(
        paths["summary"],
        {
            "version": __version__,
            "nodes": {
                "parent": args.parent_node,
                "left": args.left_node,
                "right": args.right_node,
                "child_order": [args.left_node, args.right_node],
            },
            "guide_tree_id": args.guide_tree_id,
            "parameters": {
                "min_block_length": args.min_block_length,
                "boundary_tolerance": args.boundary_tolerance,
                "max_merge_gap": args.max_merge_gap,
                "max_child_gap": args.max_child_gap,
                "gap_tolerant": args.gap_tolerant,
                "block_gap_policy": args.block_gap_policy,
                "reconciliation_semantics": BLOCK_AWARE_SEMANTICS,
                "copy_id_scope": args.copy_id_scope,
            },
            "input_checksums": {
                **({"left_sha256": next(iter(left_sources.values()))} if args.left_runs else {}),
                **({"right_sha256": next(iter(right_sources.values()))} if args.right_runs else {}),
                "left_sources": left_sources,
                "right_sources": right_sources,
            },
            "counts": {
                "left_input_records": len(left),
                "right_input_records": len(right),
                "blocks": len(result.blocks),
                "coarse_blocks": len(result.blocks),
                "uncovered_parent_gaps": len(result.parent_gaps),
                "occurrences": len(result.occurrences),
                "atomic_intervals": len(result.atomic_intervals),
                "retained_atomic_intervals": sum(
                    atom.disposition != "filtered" for atom in result.atomic_intervals
                ),
                "provenance_records": len(result.provenance),
                "conflicts": len(result.conflicts),
                "splits": result.splits,
                "merges": result.merges,
            },
            "classification_counts": dict(sorted(class_counts.items())),
            "classification_bp": dict(sorted(class_bp.items())),
            "mapping_status_fractions": fractions,
            "outputs": {name: str(path) for name, path in paths.items() if name != "summary"},
            "coordinate_convention": "zero-based, half-open",
            "warnings": list(result.warnings),
        },
    )
    print(
        f"wrote {len(result.blocks)} coarse blocks, {len(result.atomic_intervals)} atomic evidence intervals, "
        f"{len(result.occurrences)} occurrences, "
        f"and {len(result.conflicts)} conflicts"
    )
    return 0


def _hal_info(args: argparse.Namespace) -> int:
    info = inspect_hal(args.hal, required_genomes=args.genome or None, metadata_level=args.metadata_level)
    write_hal_info(args.output, info)
    print(f"wrote HAL metadata for {len(info['genomes'])} genomes")
    return 0


def _reconcile_polytomy(args: argparse.Namespace) -> int:
    from .polytomy import reconcile_polytomy

    inputs = {child: Path(tsv) for child, tsv in args.child_runs}
    if len(inputs) != len(args.child_runs):
        raise ValueError("provide exactly one run TSV per child")
    output = Path(args.output)
    if any(output.resolve() == path.resolve() for path in inputs.values()):
        raise ValueError("the output must be different from the input run TSVs")
    result = reconcile_polytomy(
        {child: read_parent_runs(path) for child, path in inputs.items()},
        parent_node=args.parent_node, block_gap_policy=args.block_gap_policy,
        max_merge_gap=args.max_merge_gap, max_child_gap=args.max_child_gap,
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    write_summary(output, result | {"version": __version__})
    print(f"wrote {len(result['blocks'])} blocks across {len(inputs)} child lineages")
    return 0


def _project_polytomy_child(args: argparse.Namespace) -> int:
    from .io import iter_edge_mapping_runs
    from .polytomy_projection import project_polytomy_child
    from .psl_extract import HalPslPiecewiseExtractor
    from .utils import sha256_file

    region = None
    if args.parent_region:
        chrom, start, end = args.parent_region
        region = (chrom, int(start), int(end))
    output = Path(args.output_dir)
    if output.exists():
        raise ValueError("use a new directory for the child projection")
    proj = HalPslPiecewiseExtractor(args.hal)
    rows = [row.to_parent_mapped_run() for row in iter_edge_mapping_runs(args.edge_runs)]
    mapped, raw, summary = project_polytomy_child(
        proj, rows, child=args.child_node, ancestor=args.parent_node, parent_region=region,
    )
    output.mkdir(parents=True)
    write_parent_runs(output / "parent_runs.tsv", mapped)
    for name, text in raw.artifacts:
        (output / name).write_text(text, encoding="utf-8")
    write_summary(output / "projection.json", summary | {
        "input_edge_runs": str(Path(args.edge_runs).resolve()),
        "input_edge_runs_sha256": sha256_file(args.edge_runs),
    })
    print(f"projected {len(mapped)} exact component fragments to {args.parent_node}")
    return 0


def _validate_tree(args: argparse.Namespace) -> int:
    parent_map = None
    if args.hal:
        parent_map = inspect_hal(args.hal)["parent_map"]
    plan = build_traversal_plan(args.tree, args.node_map, parent_map)
    output = Path(args.output) if args.output else None
    payload = {
        "normalized_newick": plan.normalized_newick,
        "tree_sha256": plan.tree_sha256,
        "node_map_sha256": plan.node_map_sha256,
        "postorder": [asdict(step) for step in plan.steps],
    }
    if output:
        write_summary(output, payload)
    print(f"valid binary tree: {len(plan.steps)} internal node(s)")
    return 0


def _init_leaves(args: argparse.Namespace) -> int:
    init_leaf_packages(args.tree, args.node_map, args.leaf_blocks, args.output_dir)
    print("wrote leaf checkpoints")
    return 0


def _run_tree(args: argparse.Namespace) -> int:
    run_tree(
        tree_path=args.tree,
        node_map_path=args.node_map,
        leaf_blocks=args.leaf_blocks,
        output_dir=args.output_dir,
        config=RunTreeConfig(
            min_block_length=args.min_block_length,
            boundary_tolerance=args.boundary_tolerance,
            max_merge_gap=args.max_merge_gap,
            max_child_gap=args.max_child_gap,
            gap_tolerant=args.gap_tolerant,
            profile=args.profile,
            profile_output=args.profile_output,
            compact_ancestry=args.compact_ancestry,
            copy_id_scope=args.copy_id_scope,
            resume=args.resume,
            force_node=args.force_node,
            dry_run=args.dry_run,
            backend=args.backend,
            fake_mappings=args.fake_mappings,
            saved_edges=args.saved_edges,
            hal=args.hal,
            leaf_init=args.leaf_init,
            hal_synteny_min_block_size=args.hal_synteny_min_block_size,
            hal_synteny_max_anchor_distance=args.hal_synteny_max_anchor_distance,
            close_unmerged_threshold=args.close_unmerged_threshold,
            downward_refinement=args.downward_refinement,
            reconciliation_policy=args.reconciliation_policy,
            block_gap_policy=args.block_gap_policy,
            native_index_dir=args.native_index_dir,
            region_chrom=args.region_chrom,
            region_start=args.region_start,
            region_end=args.region_end,
            region_node=args.region_node,
        ),
    )
    print("dry-run plan written" if args.dry_run else "tree run complete")
    return 0


def _refine_downward(args):
    from .downward import refine_tree
    refine_tree(tree_path=args.tree, node_map_path=args.node_map,
                output_dir=args.output_dir, resume=args.resume)
    print("downward refinement complete")
    return 0


def _audit_checkpoints(args):
    for directory in args.checkpoints:
        audit_checkpoint(directory)
        print(f"verified {directory}", flush=True)
    return 0


def _compress_mappings(args):
    from .mapping_compaction import compress_saved_mappings

    print(json.dumps(compress_saved_mappings(args.run_dirs, apply=args.apply), indent=2))
    return 0


def _prune_polytomy_audits(args):
    from .mapping_compaction import prune_saved_polytomy_audits

    print(json.dumps(prune_saved_polytomy_audits(args.run_dirs, apply=args.apply), indent=2))
    return 0


def _export_finalized_evidence(args):
    from .families import export_finalized_evidence

    export_finalized_evidence(args.run_dir, args.output, args.table, child=args.child)
    return 0


def _run_hal_workflow(args: argparse.Namespace) -> int:
    from .workflow import run_hal
    from .workflow_config import load_config

    try:
        config = load_config(args.config)
    except TypeError as exc:
        raise ValueError(str(exc)) from exc
    results = run_hal(args.hal, args.output_dir, config, executor=args.executor,
                      resume=args.resume, dry_run=args.dry_run)
    output = Path(args.output_dir).resolve()
    if args.dry_run:
        print(f"wrote {output / 'dry-run-plan.json'}")
    elif args.executor == "slurm":
        print(f"submitted final Slurm job {results['final_job']}; job IDs in {output / 'slurm/jobs.json'}")
    else:
        print(f"wrote final per-species blocks to {output / 'final'}")
    return 0


def _hal_task(args: argparse.Namespace) -> int:
    from .workflow import run_task

    run_task(args.output_dir, args.task)
    return 0


def _query_descendants(args: argparse.Namespace) -> int:
    interval = None if args.start is None else (args.start, args.end)
    import json
    records = get_descendant_occurrences(args.run_dir, args.node, args.block_id,
                                         leaves=args.leaf, interval=interval)
    print(json.dumps(records, indent=2, sort_keys=True))
    return 0


def _export_descendants(args):
    from .families import export_descendants

    export_descendants(args.run_dir, args.output)
    return 0


def _reconstruct_chromosomes(args):
    from .chromosome_reconstruction import ReconstructionConfig, reconstruct_chromosomes

    config = ReconstructionConfig(
        gain_rate=args.gain_rate, loss_rate=args.loss_rate, min_posterior=args.min_posterior,
        min_support=args.min_support, min_marker_span=args.min_marker_span,
        max_gap=args.max_gap, default_branch_length=args.default_branch_length,
        flank_path_joins=args.flank_path_joins, flank_window=args.flank_window,
        min_flank_bp=args.min_flank_bp, max_flank_gap=args.max_flank_gap,
        holdout_leaves=tuple(args.holdout_leaf),
        intervening_path_joins=args.intervening_path_joins, max_path_blocks=args.max_path_blocks,
        max_unobserved_path_bp=args.max_unobserved_path_bp,
    )
    result = reconstruct_chromosomes(args.run_dir, args.output_dir, args.ancestor, tree=args.tree, config=config)
    print(f"wrote {result['fragments']} ancestral chromosome fragments for {args.ancestor} "
          f"with {result['accepted_joins']} supported joins")
    return 0


def _visualize_run(args: argparse.Namespace) -> int:
    from .visualize import visualize_run
    result = visualize_run(args.run_dir, args.node, args.output, args.chrom, args.start, args.end, args.max_blocks)
    region = result["region"]
    print(f"wrote visualization {args.output} for {region['chrom']}:{region['start']}-{region['end']}")
    return 0


def _branch_rearrangements(args):
    from .branch_rearrangements import export_branches

    result = export_branches(args.run_dir, args.output_dir, min_anchor_span=args.min_anchor_span,
                             max_gap=args.max_gap)
    print(f"exported {len(result['edges']):,} branches with {result['anchors']:,} finalized root anchors")
    return 0


def _audit_liftover(args: argparse.Namespace) -> int:
    summary = audit_liftover(
        hal_path=args.hal,
        child_genome=args.child_genome,
        parent_genome=args.parent_genome,
        blocks_path=args.blocks,
        output_prefix=args.output_prefix,
    )
    print(
        "audited "
        f"{summary['blocks']} block(s): "
        + ", ".join(
            f"{category}={payload['count']}"
            for category, payload in summary["categories"].items()
        )
    )
    return 0


def _audit_source_aware(args: argparse.Namespace) -> int:
    summary = source_aware_liftover(
        hal_path=args.hal,
        child_genome=args.child_genome,
        parent_genome=args.parent_genome,
        blocks_path=args.blocks,
        output_prefix=args.output_prefix,
    )
    print(f"audited {summary['blocks']} block(s): " + ", ".join(f"{key}={value}" for key, value in summary["classifications"].items()))
    return 0


def _plan_audit(args: argparse.Namespace) -> int:
    plan = plan_audit(args.config, args.output)
    print(
        f"planned {len(plan['edges'])} direct edge(s), "
        f"{plan['requested_interval_count']} requested interval(s)"
    )
    return 0


def _sample_intervals(args: argparse.Namespace) -> int:
    summary = sample_intervals(
        config_path=args.config,
        output_dir=args.output_dir,
        plan_path=args.plan,
        blocks_path=args.blocks,
    )
    print(f"sampled {summary['interval_count']} interval(s)")
    return 0


def _run_audit(args: argparse.Namespace) -> int:
    result = run_audit(
        config_path=args.config,
        plan_path=args.plan,
        sampled_blocks=args.sampled_blocks,
        output_dir=args.output_dir,
        resume=args.resume,
        dry_run=args.dry_run,
    )
    print(
        "audit dry run planned"
        if args.dry_run
        else f"completed {len(result['batches'])} batch record(s)"
    )
    return 0


def _summarize_audit(args: argparse.Namespace) -> int:
    summary = summarize_audit(args.audit_dir, args.output_prefix)
    print(f"summarized {summary['classified_interval_count']} classified interval(s)")
    return 0


def _assess_audit(args: argparse.Namespace) -> int:
    decision = assess_audit(args.summary, args.output)
    print(f"readiness decision: {decision}")
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="tree-synteny")
    parser.add_argument("--version", action="version", version=__version__)
    subparsers = parser.add_subparsers(dest="command", required=True)

    build = subparsers.add_parser("build", help="construct blocks from ancestral mapping runs")
    build.add_argument("--runs", required=True, help="input alignment-runs TSV")
    build.add_argument("--output-prefix", required=True)
    build.add_argument("--min-block-length", type=int, default=50)
    build.add_argument("--min-species", type=int, default=2)
    build.add_argument("--include-ambiguous", action="store_true")
    build.set_defaults(func=_build)

    validate = subparsers.add_parser("validate", help="validate an alignment-runs TSV")
    validate.add_argument("--runs", required=True)
    validate.set_defaults(func=_validate)

    validate_runs = subparsers.add_parser(
        "validate-runs", help="validate a parent-mapped child run TSV"
    )
    validate_runs.add_argument("--runs", required=True)
    validate_runs.add_argument("--parent-node", required=True)
    validate_runs.set_defaults(func=_validate_parent)

    reconcile = subparsers.add_parser(
        "reconcile-node", help="reconcile two child block systems at one parent node"
    )
    reconcile.add_argument("--parent-node", required=True)
    reconcile.add_argument("--left-node", required=True)
    left = reconcile.add_mutually_exclusive_group(required=True)
    left.add_argument("--left-runs")
    left.add_argument("--left-source", help="JSON descriptor for a saved edge source")
    reconcile.add_argument("--right-node", required=True)
    right = reconcile.add_mutually_exclusive_group(required=True)
    right.add_argument("--right-runs")
    right.add_argument("--right-source", help="JSON descriptor for a saved edge source")
    reconcile.add_argument("--output-prefix", required=True)
    reconcile.add_argument("--min-block-length", type=int, default=50)
    reconcile.add_argument("--boundary-tolerance", type=int, default=1)
    reconcile.add_argument("--max-merge-gap", type=int, default=0)
    reconcile.add_argument("--max-child-gap", type=int, default=0)
    reconcile.add_argument("--gap-tolerant", action="store_true",
                           help="legacy flag retained for compatibility. Use --block-gap-policy bounded.")
    reconcile.add_argument("--block-gap-policy", choices=BLOCK_GAP_POLICIES, default="inherited",
                           help="preserve supplied grouping or refine it using the parent and child gap limits")
    reconcile.add_argument("--copy-id-scope", choices=("local", "global"), default="local")
    reconcile.add_argument("--guide-tree-id")
    reconcile.set_defaults(func=_reconcile)

    polytomy = subparsers.add_parser(
        "reconcile-polytomy", help="pilot reconciliation of three or more children at one parent",
    )
    polytomy.add_argument("--parent-node", required=True)
    polytomy.add_argument("--child-runs", action="append", nargs=2, metavar=("CHILD", "TSV"),
                         required=True, help="repeat for each direct child of the unresolved node")
    polytomy.add_argument("--block-gap-policy", choices=BLOCK_GAP_POLICIES, default="inherited")
    polytomy.add_argument("--max-merge-gap", type=int, default=0)
    polytomy.add_argument("--max-child-gap", type=int, default=0)
    polytomy.add_argument("--output", required=True, help="JSON blocks, exact components, and boundary decisions")
    polytomy.set_defaults(func=_reconcile_polytomy)

    project_child = subparsers.add_parser(
        "project-polytomy-child", help="lift saved edge components directly to a retained HAL ancestor",
    )
    project_child.add_argument("--hal", required=True)
    project_child.add_argument("--child-node", required=True, help="HAL genome ID of the retained child")
    project_child.add_argument("--parent-node", required=True, help="HAL genome ID of the retained ancestor")
    project_child.add_argument("--edge-runs", required=True, help="selected exact runs from the original direct edge")
    project_child.add_argument("--parent-region", nargs=3, metavar=("CHROM", "START", "END"))
    project_child.add_argument("--output-dir", required=True)
    project_child.set_defaults(func=_project_polytomy_child)

    hal_info = subparsers.add_parser("hal-info", help="inspect a HAL file and tool environment")
    hal_info.add_argument("--hal", required=True)
    hal_info.add_argument("--output", required=True)
    hal_info.add_argument("--genome", action="append", help="required HAL genome name")
    hal_info.add_argument("--metadata-level", choices=("basic", "sequences"), default="basic")
    hal_info.set_defaults(func=_hal_info)

    validate_tree = subparsers.add_parser("validate-tree", help="validate a rooted binary guide tree")
    validate_tree.add_argument("--tree", required=True)
    validate_tree.add_argument("--node-map", required=True)
    validate_tree.add_argument("--hal", help="optional HAL file for ancestry validation")
    validate_tree.add_argument("--output", help="optional traversal-plan JSON")
    validate_tree.set_defaults(func=_validate_tree)

    init_leaves = subparsers.add_parser("init-leaves", help="write leaf checkpoint packages")
    init_leaves.add_argument("--tree", required=True)
    init_leaves.add_argument("--node-map", required=True)
    init_leaves.add_argument("--leaf-blocks", required=True)
    init_leaves.add_argument("--output-dir", required=True)
    init_leaves.set_defaults(func=_init_leaves)

    run = subparsers.add_parser("run-tree", help="run checkpointed bottom-up tree reconciliation")
    run.add_argument("--hal")
    run.add_argument("--tree", required=True)
    run.add_argument("--node-map", required=True)
    run.add_argument("--leaf-blocks")
    run.add_argument("--output-dir", required=True)
    run.add_argument("--min-block-length", type=int, default=50)
    run.add_argument("--boundary-tolerance", type=int, default=1)
    run.add_argument("--max-merge-gap", type=int, default=0)
    run.add_argument("--max-child-gap", type=int, default=0)
    run.add_argument("--gap-tolerant", action="store_true",
                     help="allow bounded unaligned gaps in legacy chaining policies")
    run.add_argument("--block-gap-policy", choices=BLOCK_GAP_POLICIES, default="inherited",
                     help="in block-aware mode, preserve supplied grouping or enforce both gap limits")
    run.add_argument("--profile", action="store_true", help="write stage timing and peak RSS profile")
    run.add_argument("--profile-output", help="profile JSON path (default: <output-dir>/profile.json)")
    run.add_argument("--compact-ancestry", action="store_true",
                     help="store immediate ancestry links and reconstruct leaf occurrences lazily")
    run.add_argument("--copy-id-scope", choices=("local", "global"), default="local")
    run.add_argument("--resume", action="store_true")
    run.add_argument("--force-node")
    run.add_argument("--dry-run", action="store_true")
    run.add_argument("--backend", choices=("fake", "saved", "hal", "hal-psl-conservative", "hal-psl-piecewise", "hal-synteny-overlay", "hal-native-segments"), default="fake")
    run.add_argument("--fake-mappings")
    run.add_argument("--saved-edges", help="JSON manifest of saved PSL, ChainNet, or exact TSV edges")
    run.add_argument("--leaf-init", choices=("supplied", "saved", "native", "halsynteny"), default="supplied")
    run.add_argument("--hal-synteny-min-block-size", type=int, default=50)
    run.add_argument("--hal-synteny-max-anchor-distance", type=int, default=1000)
    run.add_argument("--close-unmerged-threshold", type=int, default=1000)
    run.add_argument("--downward-refinement", action="store_true",
                     help="split descendants using stored runs after upward common refinement")
    run.add_argument("--reconciliation-policy", choices=("block-aware", "common-refinement", "segment-chaining", "anchor-chaining"),
                     default="block-aware", help="grouping policy for upward reconciliation")
    run.add_argument("--native-index-dir", help="validated SQLite native-segment index directory")
    run.add_argument("--region-chrom", help="bounded parent-region chromosome")
    run.add_argument("--region-start", type=int, help="bounded parent-region start")
    run.add_argument("--region-end", type=int, help="bounded parent-region end")
    run.add_argument("--region-node", help="bounded-region ancestor node (currently the guide-tree root)")
    run.set_defaults(func=_run_tree)

    workflow = subparsers.add_parser("run-hal", help="schedule an end-to-end workflow from a HAL file")
    workflow.add_argument("--hal", required=True, help="decompressed HAL file on shared storage")
    workflow.add_argument("--output-dir", required=True)
    workflow.add_argument("--config", help="JSON terminal algorithm, reconciliation, export and execution settings")
    workflow.add_argument("--executor", choices=("local", "slurm"), default="local")
    workflow.add_argument("--resume", action="store_true", help="reuse verified checkpoints; submit only after previous jobs end")
    workflow.add_argument("--dry-run", action="store_true", help="read the HAL tree and write the DAG without submitting jobs")
    workflow.set_defaults(func=_run_hal_workflow)

    task = subparsers.add_parser("_hal-task", help=argparse.SUPPRESS)
    task.add_argument("output_dir")
    task.add_argument("task")
    task.set_defaults(func=_hal_task)

    downward = subparsers.add_parser("refine-downward", help="refine stored common-refinement checkpoints without HAL")
    downward.add_argument("--tree", required=True)
    downward.add_argument("--node-map", required=True)
    downward.add_argument("--output-dir", required=True)
    downward.add_argument("--resume", action="store_true")

    query = subparsers.add_parser("query-descendants", help="lazily reconstruct leaf occurrences from compact checkpoints")
    query.add_argument("--run-dir", required=True)
    query.add_argument("--node", required=True)
    query.add_argument("--block-id", required=True)
    query.add_argument("--leaf", action="append")
    query.add_argument("--start", type=int)
    query.add_argument("--end", type=int)
    query.set_defaults(func=_query_descendants)
    downward.set_defaults(func=_refine_downward)

    checkpoints = subparsers.add_parser("audit-checkpoints", help="verify checkpoint data and retained audit reports")
    checkpoints.add_argument("checkpoints", nargs="+", type=Path, metavar="CHECKPOINT")
    checkpoints.set_defaults(func=_audit_checkpoints)

    compact = subparsers.add_parser("compress-mappings", help="compress saved mapping tables in idle workflows")
    compact.add_argument("run_dirs", nargs="+", type=Path, metavar="RUN_DIRECTORY")
    compact.add_argument("--apply", action="store_true",
                         help="replace verified plain tables with gzip files; run only when these workflows are idle")
    compact.set_defaults(func=_compress_mappings)

    prune = subparsers.add_parser("prune-polytomy-audits", help="remove optional legacy polytomy reports from checkpoints")
    prune.add_argument("run_dirs", nargs="+", type=Path, metavar="RUN_DIRECTORY")
    prune.add_argument("--apply", action="store_true", help="remove the listed audit reports")
    prune.set_defaults(func=_prune_polytomy_audits)

    descendants = subparsers.add_parser("export-descendants", help="stream exact family descendant support as TSV")
    descendants.add_argument("--run-dir", required=True)
    descendants.add_argument("--output", required=True)
    descendants.set_defaults(func=_export_descendants)

    chromosomes = subparsers.add_parser(
        "reconstruct-chromosomes", help="infer ancestral chromosome fragments from finalized block orders",
    )
    chromosomes.add_argument("--run-dir", required=True, help="completed block-aware run")
    chromosomes.add_argument("--ancestor", required=True, help="internal guide-tree node")
    chromosomes.add_argument("--output-dir", required=True, help="new directory for fragments and join evidence")
    chromosomes.add_argument("--tree", help="original guide tree with branch lengths (default: run-dir/hal-tree.nwk)")
    chromosomes.add_argument("--default-branch-length", type=float, help="explicit length for edges without one")
    chromosomes.add_argument("--gain-rate", type=float, default=0.1, help="adjacency gain rate (default: 0.1)")
    chromosomes.add_argument("--loss-rate", type=float, default=1.0, help="adjacency loss rate (default: 1.0)")
    chromosomes.add_argument("--min-posterior", type=float, default=0.90, help="minimum join posterior (default: 0.9)")
    chromosomes.add_argument("--min-support", type=int, default=2, help="minimum supporting tips (default: 2)")
    chromosomes.add_argument("--min-marker-span", type=int, default=1, help="minimum target block span in bp (default: 1)")
    chromosomes.add_argument("--max-gap", type=int, default=10_000, help="maximum leaf gap in bp (default: 10000)")
    chromosomes.add_argument("--flank-path-joins", action="store_true",
                             help="test signed flanks on neighboring ancestral blocks in multiple lineages")
    chromosomes.add_argument("--flank-window", type=int, default=250, help="size of each end window in bp")
    chromosomes.add_argument("--min-flank-bp", type=int, default=25, help="minimum exact support per flank in bp")
    chromosomes.add_argument("--max-flank-gap", type=int, default=100_000, help="maximum flank separation in bp")
    chromosomes.add_argument("--holdout-leaf", action="append", default=[], metavar="ASSEMBLY",
                             help="record leaf evidence separately and exclude it from join scoring (repeatable)")
    chromosomes.add_argument("--intervening-path-joins", action="store_true",
                             help="test supported paths through ancestral blocks after flank joins")
    chromosomes.add_argument("--max-path-blocks", type=int, default=64,
                             help="maximum blocks in a candidate intervening path")
    chromosomes.add_argument("--max-unobserved-path-bp", type=int, default=50,
                             help="maximum unobserved interior sequence per supporting leaf")
    chromosomes.set_defaults(func=_reconstruct_chromosomes)

    branches = subparsers.add_parser(
        "branch-rearrangements", help="export finalized block correspondences and supported rearrangement candidates",
    )
    branches.add_argument("--run-dir", required=True)
    branches.add_argument("--output-dir", required=True)
    branches.add_argument("--min-anchor-span", type=int, help="override the saved root span cutoff")
    branches.add_argument("--max-gap", type=int, default=100_000, help="maximum gap for a breakpoint junction in bp")
    branches.set_defaults(func=_branch_rearrangements)

    evidence = subparsers.add_parser("export-finalized-evidence", help="write one detailed finalization TSV")
    evidence.add_argument("--run-dir", required=True)
    evidence.add_argument("--table", required=True, choices=("edge-support", "unresolved", "unmapped", "edge-runs"))
    evidence.add_argument("--child", help="child node for the edge-runs export")
    evidence.add_argument("--output", required=True)
    evidence.set_defaults(func=_export_finalized_evidence)

    visualize = subparsers.add_parser("visualize-run", help="render a stored upward/downward run as self-contained HTML")
    visualize.add_argument("--run-dir", required=True)
    visualize.add_argument("--node", required=True)
    visualize.add_argument("--output", required=True)
    visualize.add_argument("--chrom", help="embedded parent chromosome; output is bounded to the selected preview extent")
    visualize.add_argument("--start", type=int, help="zero-based half-open preview start")
    visualize.add_argument("--end", type=int, help="zero-based half-open preview end")
    visualize.add_argument("--max-blocks", type=int, default=5000,
                           help="maximum total rendered objects across all lanes (default: 5000)")
    visualize.set_defaults(func=_visualize_run)

    audit = subparsers.add_parser("audit-liftover", help="audit raw halLiftover BED output")
    audit.add_argument("--hal", required=True)
    audit.add_argument("--child-genome", required=True)
    audit.add_argument("--parent-genome", required=True)
    audit.add_argument("--blocks", required=True)
    audit.add_argument("--output-prefix", required=True)
    audit.set_defaults(func=_audit_liftover)

    source_audit = subparsers.add_parser("audit-source-aware", help="audit source-aware PSL liftover fragments")
    source_audit.add_argument("--hal", required=True)
    source_audit.add_argument("--child-genome", required=True)
    source_audit.add_argument("--parent-genome", required=True)
    source_audit.add_argument("--blocks", required=True)
    source_audit.add_argument("--output-prefix", required=True)
    source_audit.set_defaults(func=_audit_source_aware)

    plan = subparsers.add_parser("plan-audit", help="plan a direct-edge HAL liftover audit")
    plan.add_argument("--config", required=True)
    plan.add_argument("--output", required=True)
    plan.set_defaults(func=_plan_audit)

    sample = subparsers.add_parser("sample-intervals", help="sample reproducible audit intervals")
    sample.add_argument("--config", required=True)
    sample.add_argument("--output-dir", required=True)
    sample.add_argument("--plan")
    sample.add_argument("--blocks", help="optional external sampled block TSV")
    sample.set_defaults(func=_sample_intervals)

    run_audit_parser = subparsers.add_parser("run-audit", help="run a batched direct-edge audit")
    run_audit_parser.add_argument("--config", required=True)
    run_audit_parser.add_argument("--plan", required=True)
    run_audit_parser.add_argument("--sampled-blocks", required=True)
    run_audit_parser.add_argument("--output-dir", required=True)
    run_audit_parser.add_argument("--resume", action="store_true")
    run_audit_parser.add_argument("--dry-run", action="store_true")
    run_audit_parser.set_defaults(func=_run_audit)

    summarize = subparsers.add_parser("summarize-audit", help="aggregate audit outcomes")
    summarize.add_argument("--audit-dir", required=True)
    summarize.add_argument("--output-prefix", required=True)
    summarize.set_defaults(func=_summarize_audit)

    assess = subparsers.add_parser("assess-audit", help="write a provisional readiness report")
    assess.add_argument("--summary", required=True)
    assess.add_argument("--output", required=True)
    assess.set_defaults(func=_assess_audit)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return args.func(args)
    except (OSError, RuntimeError, ValueError) as exc:
        parser.exit(2, f"error: {exc}\n")
    return 1


if __name__ == "__main__":
    sys.exit(main())
