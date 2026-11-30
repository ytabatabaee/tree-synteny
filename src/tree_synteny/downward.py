"""Split-only root-to-leaf refinement using immutable, stored direct-edge runs."""

from __future__ import annotations

import json
from bisect import bisect_left, bisect_right
from collections import defaultdict, deque
from dataclasses import asdict, dataclass, replace
from itertools import pairwise
from pathlib import Path
from statistics import mean, median

from .io import (
    read_edge_mapping_runs,
    read_node_blocks,
    read_projection_issues,
    write_edge_mapping_runs,
    write_leaf_occurrences,
    write_node_blocks,
    write_node_occurrences,
    write_node_statistics,
)
from .local_evidence import LocalEvidence, apply_placement_conflicts
from .projection import index_issues
from .utils import accepted_mapping, project_interval, sha256_file

DOWNWARD_SCHEMA_VERSION = "7"
DOWNWARD_POLICY_VERSION = "7"


def downward_identity():
    return {
        "schema_version": DOWNWARD_SCHEMA_VERSION,
        "policy_version": DOWNWARD_POLICY_VERSION,
        "upward_policy": "structural-and-eligibility-closure-v6",
    }


def _key(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"))


def _quantile(values, fraction):
    if not values:
        return 0
    position = (len(values) - 1) * fraction
    lo = int(position)
    hi = min(lo + 1, len(values) - 1)
    return values[lo] + (values[hi] - values[lo]) * (position - lo)


def refine_blocks(blocks, cuts, ambiguous_cuts=(), *, local_evidence=None):
    """Refine each original interval independently; validate its exact partition."""
    output, lineage = [], []
    ambiguous_cuts = set(ambiguous_cuts)
    for block in sorted(blocks, key=lambda b: (b.chrom, b.start, b.end, b.block_id)):
        points = sorted(
            {block.start, block.end}
            | {point for point in cuts.get(block.block_id, ()) if block.start < point < block.end}
        )
        pieces = []
        for start, end in pairwise(points):
            block_id = (
                block.block_id if len(points) == 2 else f"{block.block_id}.down.{start}-{end}"
            )
            ambiguous = any((block.block_id, p) in ambiguous_cuts for p in (start, end))
            classification, status = block.classification, block.mapping_status
            if local_evidence is not None:
                classification, status = local_evidence.summarize(block, start, end)
            piece = replace(
                block,
                block_id=block_id,
                start=start,
                end=end,
                classification=classification,
                mapping_status="ambiguous" if ambiguous else status,
            )
            pieces.append(piece)
            lineage.append(
                {
                    "block_id": block_id,
                    "original_block_id": block.block_id,
                    "original_start": block.start,
                    "original_end": block.end,
                    "original_mapping_status": block.mapping_status,
                    "original_classification": block.classification,
                    "ambiguous_breakpoint": ambiguous,
                }
            )
        if (
            not pieces
            or pieces[0].start != block.start
            or pieces[-1].end != block.end
            or any(a.end != b.start for a, b in pairwise(pieces))
            or sum(p.end - p.start for p in pieces) != block.end - block.start
        ):
            raise ValueError(f"downward interval conservation failed: {block.block_id}")
        output.extend(pieces)
    if len({b.block_id for b in output}) != len(output):
        raise ValueError("downward block ID collision")
    return tuple(output), lineage


def _split_occurrences(package, pieces, lineage):
    by_original = defaultdict(list)
    for piece, origin in zip(pieces, lineage, strict=True):
        by_original[origin["original_block_id"]].append(piece)
    nodes, leaves = [], []
    for row in package.node_occurrences:
        for piece in by_original[row.block_id]:
            start, end = max(row.node_start, piece.start), min(row.node_end, piece.end)
            if row.node_chrom == piece.chrom and start < end:
                nodes.append(
                    replace(
                        row,
                        block_id=piece.block_id,
                        node_start=start,
                        node_end=end,
                        status="ambiguous" if piece.mapping_status == "ambiguous" else row.status,
                    )
                )
    for row in package.leaf_occurrences:
        for piece in by_original[row.block_id]:
            start, end = max(row.node_start, piece.start), min(row.node_end, piece.end)
            if row.node_chrom != piece.chrom or start >= end:
                continue
            if row.strand == "+":
                a, b = row.start + start - row.node_start, row.start + end - row.node_start
            else:
                a, b = row.end - (end - row.node_start), row.end - (start - row.node_start)
            leaves.append(
                replace(
                    row,
                    block_id=piece.block_id,
                    node_start=start,
                    node_end=end,
                    start=a,
                    end=b,
                    status="ambiguous" if piece.mapping_status == "ambiguous" else row.status,
                )
            )
    return tuple(nodes), tuple(leaves)


def _clip_runs(runs, pieces, lineage):
    by_original = defaultdict(list)
    for piece, origin in zip(pieces, lineage, strict=True):
        by_original[origin["original_block_id"]].append(piece)
    result = []
    for run in runs:
        for piece in by_original[run.child_block_id]:
            start, end = max(run.child_start, piece.start), min(run.child_end, piece.end)
            if start >= end:
                continue
            if run.strand == "+":
                a, b = (
                    run.parent_start + start - run.child_start,
                    run.parent_start + end - run.child_start,
                )
            else:
                a, b = (
                    run.parent_start + run.child_end - end,
                    run.parent_start + run.child_end - start,
                )
            # Status and every original barrier/copy/component field remain intact.
            result.append(
                replace(
                    run,
                    child_block_id=piece.block_id,
                    source_block_id=run.source_block_id or run.child_block_id,
                    child_start=start,
                    child_end=end,
                    parent_start=a,
                    parent_end=b,
                )
            )
    return tuple(result)


def _project(parent, child, runs, boundaries, *, local_evidence=None):
    blocks = {block.block_id: block for block in child.blocks}
    chrom_points = defaultdict(list)
    for chrom, point in boundaries:
        chrom_points[chrom].append(point)
    candidates = defaultdict(list)
    for run in sorted(runs, key=lambda r: _key(asdict(r))):
        block = blocks.get(run.child_block_id)
        if (
            block is None
            or run.child_node != child.node_id
            or run.parent_node != parent.node_id
            or run.child_chrom != block.chrom
            or run.child_start < block.start
            or run.child_end > block.end
        ):
            raise ValueError("stored downward mapping run disagrees with original child block/edge")
        points = chrom_points[run.parent_chrom]
        for point in points[
            bisect_left(points, run.parent_start) : bisect_right(points, run.parent_end)
        ]:
            coordinate = (
                run.child_start + point - run.parent_start
                if run.strand == "+"
                else run.child_end - (point - run.parent_start)
            )
            candidates[(run.parent_chrom, point)].append((run, coordinate))
    events, cuts, ambiguous_cuts = [], defaultdict(set), set()
    for (chrom, point), origins in sorted(boundaries.items()):
        rows = candidates.get((chrom, point), [])
        # Known copies are independent. Multiple projections within one unresolved
        # occurrence/copy retain every coordinate, never a selected representative.
        alternatives = defaultdict(set)
        for run, coordinate in rows:
            alternatives[(run.child_block_id, run.child_occurrence_id, run.copy_id)].add(
                (run.child_chrom, coordinate)
            )
        if not rows:
            for origin in origins:
                events.append(
                    {
                        **origin,
                        "parent_node": parent.node_id,
                        "parent_chrom": chrom,
                        "parent_coordinate": point,
                        "child_node": child.node_id,
                        "child_block_id": "",
                        "child_chrom": "",
                        "child_coordinate": None,
                        "orientation": "",
                        "mapping_run": None,
                        "outcome": "unprojectable",
                    }
                )
        for run, coordinate in rows:
            block = blocks[run.child_block_id]
            classification, status = block.classification, block.mapping_status
            if local_evidence is not None:
                base = min(coordinate, run.child_end - 1)
                classification, status = local_evidence.summarize(block, base, base + 1)
            uncertain = (
                status in {"ambiguous", "unaligned"}
                or classification in {"ambiguous", "complex"}
                or not accepted_mapping(run)
                or run.inherited_barrier_status == "ambiguous"
                or run.current_edge_barrier_status == "ambiguous"
                or (local_evidence is None
                    and len(alternatives[(run.child_block_id, run.child_occurrence_id, run.copy_id)]) > 1)
            )
            for origin in origins:
                ambiguous = uncertain or origin["ambiguous"]
                events.append(
                    {
                        **origin,
                        "ambiguous": ambiguous,
                        "parent_node": parent.node_id,
                        "parent_chrom": chrom,
                        "parent_coordinate": point,
                        "child_node": child.node_id,
                        "child_block_id": block.block_id,
                        "child_chrom": run.child_chrom,
                        "child_coordinate": coordinate,
                        "orientation": run.strand,
                        "mapping_run": asdict(run),
                        "outcome": ("unresolved" if ambiguous else "already_present"
                                    if coordinate in (block.start, block.end) else "projected"),
                    }
                )
                if ambiguous:
                    ambiguous_cuts.add((block.block_id, coordinate))
            if (
                not uncertain
                and any(not origin["ambiguous"] for origin in origins)
                and block.start < coordinate < block.end
            ):
                cuts[block.block_id].add(coordinate)
    # Duplicate runs/origins are retained in stored provenance but not duplicated events.
    return (
        [json.loads(key) for key in sorted({_key(event) for event in events})],
        cuts,
        ambiguous_cuts,
    )


def _statistics(package, pieces, cuts, events):
    lengths = sorted(block.end - block.start for block in pieces)
    before = sum(b.end - b.start for b in package.blocks)
    after = sum(lengths)
    # Breakpoint counters count distinct geometric requests, not raw PSL records.
    requests = {
        (e["child_block_id"], e["child_coordinate"])
        for e in events
        if e["child_coordinate"] is not None
    }
    return {
        "node": package.node_id,
        "blocks_before": len(package.blocks),
        "blocks_after": len(pieces),
        "newly_introduced_breakpoints": sum(len(points) for points in cuts.values()),
        "projected_breakpoints": len(
            {
                (e["child_block_id"], e["child_coordinate"])
                for e in events
                if e["outcome"] == "projected"
            }
        ),
        "already_present_breakpoints": len(
            {
                (e["child_block_id"], e["child_coordinate"])
                for e in events
                if e["outcome"] == "already_present"
            }
        ),
        "ambiguous_breakpoints": len(
            {
                (e["child_block_id"], e["child_coordinate"])
                for e in events
                if e["ambiguous"] and e["child_coordinate"] is not None
            }
        ),
        "unprojectable_breakpoints": len(
            {
                (e["parent_chrom"], e["parent_coordinate"])
                for e in events
                if e["outcome"] == "unprojectable"
            }
        ),
        "distinct_projected_requests": len(requests),
        "length_min": min(lengths, default=0),
        "length_median": median(lengths) if lengths else 0,
        "length_mean": mean(lengths) if lengths else 0,
        **{f"length_q{int(q * 100):02d}": _quantile(lengths, q) for q in (0.05, 0.25, 0.75, 0.95)},
        **{
            f"below_{threshold}_bp_{metric}": sum(
                (length if metric == "bases" else 1) for length in lengths if length < threshold
            )
            for threshold in (50, 100, 500, 1000)
            for metric in ("count", "bases")
        },
        "duplicated_blocks": sum(b.mapping_status == "duplicated" for b in pieces),
        "ambiguous_blocks": sum(b.mapping_status == "ambiguous" for b in pieces),
        "covered_bases_before": before,
        "covered_bases_after": after,
        "interval_count_conserved": len(pieces)
        == len(package.blocks) + sum(len(p) for p in cuts.values()),
        "covered_length_conserved": before == after,
        "interval_union_conserved": True,
    }


@dataclass(frozen=True, slots=True)
class _BoundaryInterval:
    start: int
    end: int
    block_id: str
    payload: object


def close_boundary_partitions(packages, edges, *, with_origins=False, eligibility_cuts=None):
    """Propagate cuts in both directions until every accepted image is present."""
    from .extract import _IntervalIndex

    blocks, links, points = defaultdict(list), defaultdict(list), defaultdict(set)
    origins = defaultdict(set)
    for node, package in packages.items():
        for block in package.blocks:
            key = node, block.chrom
            blocks[key].append(_BoundaryInterval(block.start, block.end + 1, block.block_id, block))
            for point in (block.start, block.end):
                points[key].add(point)
                origins[key, point].add((node, block.block_id, block.chrom, point))
        for block_id, chrom, point in (eligibility_cuts or {}).get(node, ()):
            key = node, chrom
            points[key].add(point)
            origins[key, point].add((node, block_id, chrom, point))
    for runs in edges.values():
        for run in runs:
            if not accepted_mapping(run):
                continue
            for side in ("child", "parent"):
                key = getattr(run, side + "_node"), getattr(run, side + "_chrom")
                links[key].append(_BoundaryInterval(
                    getattr(run, side + "_start"), getattr(run, side + "_end") + 1,
                    run.source_anchor_id, (run, side)
                ))
    block_idx = {key: _IntervalIndex(rows) for key, rows in blocks.items()}
    link_idx = {key: _IntervalIndex(rows) for key, rows in links.items()}
    pending = deque((key, point, origin) for (key, point), seed_origins in sorted(origins.items())
                    for origin in sorted(seed_origins))
    while pending:
        key, point, origin = pending.popleft()
        index = link_idx.get(key)
        if index is None:
            continue
        for item in index.query(point, point + 1):
            run, side = item.payload
            other = "parent" if side == "child" else "child"
            target = getattr(run, other + "_node"), getattr(run, other + "_chrom")
            if target not in block_idx:
                continue
            image, _ = project_interval(point, point, item.start, item.end - 1,
                                        getattr(run, other + "_start"), run.strand)
            if origin not in origins[target, image] and block_idx[target].query(image, image + 1):
                points[target].add(image)
                origins[target, image].add(origin)
                pending.append((target, image, origin))

    cuts = {node: defaultdict(set) for node in packages}
    for (node, chrom), positions in sorted(points.items()):
        for point in sorted(positions):
            for item in block_idx[node, chrom].query(point, point + 1):
                if item.start < point < item.end - 1:
                    cuts[node][item.block_id].add(point)
    return (cuts, origins) if with_origins else cuts


def _structural_cuts(packages, cuts, origins):
    """Keep cuts reachable from an upward block endpoint."""
    endpoints = {
        (node, block.block_id, block.chrom, point)
        for node, package in packages.items()
        for block in package.blocks
        for point in (block.start, block.end)
    }
    return {
        node: {
            block.block_id: {
                point for point in cuts[node][block.block_id]
                if not endpoints.isdisjoint(origins[(node, block.chrom), point])
            }
            for block in package.blocks if block.block_id in cuts[node]
        }
        for node, package in packages.items()
    }


def refine_tree(*, tree_path, node_map_path, output_dir, resume=False):
    """Read upward checkpoints; atomically write an independent downward tree.

    Repeated execution always starts from immutable upward inputs, making both
    recomputation and validated resume byte-identical. No HAL tools are called.
    """
    from .runner import (
        CHECKPOINT_SCHEMA_VERSION,
        CheckpointError,
        _validate_output_checksums,
        _write_checkpoint_files,
        load_package,
    )
    from .tree import build_traversal_plan

    output = Path(output_dir)
    plan = build_traversal_plan(tree_path, node_map_path)
    packages = {
        node: load_package(output / "nodes" / node, node, genome)
        for node, genome in plan.node_to_hal.items()
    }
    for package in packages.values():
        if package.manifest.get("schema_version") != CHECKPOINT_SCHEMA_VERSION:
            raise CheckpointError("stale upward checkpoint schema for downward refinement")
        identity = package.manifest.get("run_identity", {})
        if identity.get("downward") != downward_identity():
            raise CheckpointError(
                "stale upward policy: downward refinement requires local eligibility closure"
            )
        if (
            identity.get("tree_sha256") != plan.tree_sha256
            or identity.get("node_map_sha256") != plan.node_map_sha256
        ):
            raise CheckpointError("stale downward tree/node-map identity")
    input_checksums = {
        node: sha256_file(p.path / "manifest.json") for node, p in sorted(packages.items())
    }
    common_identity = packages[plan.root.node_id].manifest["run_identity"]
    for package in packages.values():
        if package.manifest["run_identity"] != common_identity:
            raise CheckpointError("stale mixed upward run identities")
    for step in plan.steps:
        expected = {child: input_checksums[child] for child in (step.left_child, step.right_child)}
        if packages[step.node_id].manifest.get("input_checkpoint_checksums") != expected:
            raise CheckpointError("stale upward child checkpoint identity")
    identity = {
        **downward_identity(),
        "tree_sha256": plan.tree_sha256,
        "node_map_sha256": plan.node_map_sha256,
        "upward_manifests": input_checksums,
    }
    final = output / "downward"
    # Validate the entire existing tree before writing anything on resume.
    if resume and (final / "COMPLETE").exists():
        manifest = json.loads((final / "manifest.json").read_text())
        if (
            manifest.get("schema_version") != DOWNWARD_SCHEMA_VERSION
            or manifest.get("kind") != "downward"
            or manifest.get("identity") != identity
        ):
            raise CheckpointError("stale downward checkpoint identity")
        _validate_output_checksums(final, manifest)
        return json.loads((final / "statistics.json").read_text())
    from .block_inputs import normalize_edge_runs
    from .families import family_writers

    block_aware = common_identity.get("reconciliation_policy") == "block-aware"
    evidence = {}
    for node, package in packages.items():
        if block_aware:
            path = package.path / "local_evidence.tsv"
            evidence[node] = LocalEvidence(read_node_blocks(path) if path.exists() else ())
    edges = {}
    for step in plan.steps:
        directory = packages[step.node_id].path
        issues = index_issues(read_projection_issues(directory / "projection_issues.tsv")) if block_aware else {}
        for side, child in (("left", step.left_child), ("right", step.right_child)):
            rows = read_edge_mapping_runs(directory / f"{side}_edge_runs.tsv")
            edges[step.node_id, child] = (tuple(apply_placement_conflicts(rows, issues))
                                         if block_aware else normalize_edge_runs(rows))
    seeds = {node: local.eligibility_cuts(packages[node].blocks) for node, local in evidence.items()}
    cuts, cut_origins = close_boundary_partitions(packages, edges, with_origins=True, eligibility_cuts=seeds)
    refinements = {node: refine_blocks(package.blocks, cuts[node], local_evidence=evidence.get(node))
                   for node, package in packages.items()}
    coarse_refinements = None
    if block_aware:
        structural = _structural_cuts(packages, cuts, cut_origins)
        coarse_refinements = {
            node: refine_blocks(package.blocks, structural[node], local_evidence=evidence[node])
            for node, package in packages.items()
        }
    events_by_child = {}
    for (parent, child), runs in edges.items():
        package, pieces = packages[parent], refinements[parent][0]
        # Include cuts induced through another image or another edge in the event audit.
        origins = {(b.chrom, point): [
            {"origin_node": node, "origin_block": block, "origin_chrom": chrom,
             "origin_coordinate": coordinate, "ambiguous": False}
            for node, block, chrom, coordinate in sorted(cut_origins[(parent, b.chrom), point])
        ] for b in pieces for point in (b.start, b.end)}
        events_by_child[child], _, _ = _project(package, packages[child], runs, origins,
                                               local_evidence=evidence.get(child))

    node_rows, writers = [], {}
    node_order = [plan.root.node_id]
    by_parent = {step.node_id: (step.left_child, step.right_child) for step in plan.steps}
    for node in node_order:
        node_order.extend(by_parent.get(node, ()))
        package = packages[node]
        pieces, lineage = refinements[node]
        incoming = events_by_child.get(node, [])
        node_occurrences, leaf_occurrences = _split_occurrences(package, pieces, lineage)
        stats = _statistics(package, pieces, cuts[node], incoming)
        if not stats["interval_count_conserved"] or not stats["covered_length_conserved"]:
            raise ValueError("downward conservation failed")
        node_rows.append(stats)
        prefix = f"nodes/{node}/"
        writers[prefix + "blocks.tsv"] = lambda p, rows=pieces: write_node_blocks(p, rows)
        writers[prefix + "node_occurrences.tsv"] = lambda p, rows=node_occurrences: write_node_occurrences(p, rows)
        writers[prefix + "leaf_occurrences.tsv"] = lambda p, rows=leaf_occurrences: write_leaf_occurrences(p, rows)
        for name, value in (("lineage.json", lineage), ("breakpoints.json", incoming), ("statistics.json", stats)):
            writers[prefix + name] = lambda p, value=value: p.write_text(
                json.dumps(value, sort_keys=True, indent=2) + "\n"
            )
        for child in by_parent.get(node, ()):
            child_pieces, child_lineage = refinements[child]
            clipped = _clip_runs(edges[node, child], child_pieces, child_lineage)
            writers[f"nodes/{child}/parent_edge_runs.tsv"] = lambda p, rows=clipped: write_edge_mapping_runs(p, rows)
    minimum = packages[plan.root.node_id].manifest.get("parameters", {}).get("min_block_length", 1)
    writers.update(family_writers(
        packages, refinements, edges, node_order, minimum, coarse_refinements=coarse_refinements,
    ))

    writers["statistics.json"] = lambda p: p.write_text(
        json.dumps(node_rows, sort_keys=True, indent=2) + "\n"
    )
    writers["statistics.tsv"] = lambda p: write_node_statistics(p, node_rows)
    # The shared checkpoint writer uses one atomic swap for all nodes, so a crash
    # cannot leave a COMPLETE marker referring to only part of the refined tree.
    wrapped = {}
    for name, writer in writers.items():

        def write(path, writer=writer):
            path.parent.mkdir(parents=True, exist_ok=True)
            writer(path)

        wrapped[name] = write
    _write_checkpoint_files(
        final,
        wrapped,
        {"identity": identity, "kind": "downward", "schema_version": DOWNWARD_SCHEMA_VERSION},
    )
    return node_rows
