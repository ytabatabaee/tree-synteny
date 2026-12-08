"""Export leaf blocks reached from the finalized root on exact coarse paths."""

from __future__ import annotations

import csv
from bisect import bisect_right
from collections import defaultdict
from itertools import groupby
from pathlib import Path
from tempfile import TemporaryDirectory

from .checkpoints import open_table
from .exact_evidence import SUPPORT_DATABASE, coarse_projections, has_index, open_index
from .projection import union_intervals
from .runner import CHECKPOINT_SCHEMA_VERSION, _can_reuse, _write_checkpoint_files
from .utils import WrittenDigest, hashed_text_writer, project_interval, sha256_file

_FIELDS = (
    "anchor_id", "coarse_family_id", "anchor_node", "anchor_chrom", "anchor_start", "anchor_end",
    "leaf", "leaf_coarse_block_id", "leaf_chrom", "leaf_start", "leaf_end",
    "aligned_bp", "aligned_intervals",
)


def _rows(path):
    with open_table(path) as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def _table(path, fields, records):
    with hashed_text_writer(path) as (stream, digest):
        writer = csv.DictWriter(stream, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    return WrittenDigest(digest.hexdigest())


def _partition_edges(source, directory, edge_ids, *, members=None):
    """Stream exact accepted rows to per-edge files before top-down traversal."""
    def edge_key(row):
        return row["parent_node"], row["child_node"]

    for edge, rows in groupby(_rows(source), key=edge_key):
        if members is not None:
            parent, child = (members.get(node, set()) for node in edge)
            if not parent or not child:
                continue
            rows = (row for row in rows if row["parent_coarse_block_id"] in parent
                    and row["child_coarse_block_id"] in child)
        with (directory / str(edge_ids[edge])).open("a") as stream:
            for row in rows:
                if row["coarse_family_link"] == "yes":
                    stream.write("\t".join(row[key] for key in (
                        "parent_coarse_block_id", "child_coarse_block_id", "parent_start",
                        "parent_end", "child_start", "child_end", "strand",
                    )) + "\n")


def _legacy_projections(path):
    if path.is_file():
        with path.open() as stream:
            for row in stream:
                parent, child, p0, p1, q0, q1, strand = row.rstrip("\n").split("\t")
                yield parent, child, int(p0), int(p1), int(q0), int(q1), strand


def _project_edge(rows, parents, blocks, parent_node, child_node):
    children = defaultdict(list)
    ends = {block: [hi for _, hi in parts] for block, parts in parents.items()}
    for parent, child, p0, p1, q0, q1, strand in rows:
        if parent not in parents:
            continue
        root_family = blocks[parent_node, parent]["coarse_family_id"]
        target = blocks[child_node, child]
        if (p1 - p0 != q1 - q0 or strand not in {"+", "-"}
                or target["coarse_family_id"] != root_family):
            raise ValueError("inconsistent exact coarse link in finalized edge support")
        parts = parents[parent]
        for i in range(bisect_right(ends[parent], p0), len(parts)):
            start, end = parts[i]
            if start >= p1:
                break
            children[child].append(project_interval(max(start, p0), min(end, p1), p0, p1, q0, strand))
    return {block: union_intervals(parts) for block, parts in children.items()}


def _leaf_records(plan, blocks, anchors, rows_for_edge, filters):
    wanted = defaultdict(list)

    def visit(node, masks):
        if node.is_leaf:
            for block_id, parts in masks.items():
                aligned = sum(hi - lo for lo, hi in parts)
                if aligned < filters["min_leaf_aligned_bp"]:
                    continue
                leaf = blocks[node.node_id, block_id]
                family = leaf["coarse_family_id"]
                anchor = anchors[family]
                lo, hi = parts[0][0], parts[-1][1]
                if lo < int(leaf["start"]) or hi > int(leaf["end"]):
                    raise ValueError(f"projection left the leaf block {block_id}")
                wanted[family].append({
                    "anchor_id": anchor["coarse_block_id"], "coarse_family_id": family,
                    "anchor_node": plan.root.node_id, "anchor_chrom": anchor["chrom"],
                    "anchor_start": anchor["start"], "anchor_end": anchor["end"],
                    "leaf": node.node_id, "leaf_coarse_block_id": block_id, "leaf_chrom": leaf["chrom"],
                    "leaf_start": lo, "leaf_end": hi, "aligned_bp": aligned,
                    "aligned_intervals": len(parts),
                })
            return
        if not masks:
            return
        for child in node.children:
            rows = rows_for_edge(node.node_id, child.node_id)
            visit(child, _project_edge(rows, masks, blocks, node.node_id, child.node_id))

    visit(plan.root, {
        row["coarse_block_id"]: [(int(row["start"]), int(row["end"]))] for row in anchors.values()
    })
    return wanted


def export_final_blocks(output, plan, identity, filters):
    finalized = output / "downward"
    path = output / "final"
    parameters = {"downward_manifest": sha256_file(finalized / "manifest.json"), "filters": filters}
    if _can_reuse(path, parameters, {}, identity):
        return
    blocks = {(row["node"], row["coarse_block_id"]): row
              for row in _rows(finalized / "coarse_blocks.tsv")}
    root = plan.root.node_id
    anchors = {}
    for (node, _), row in blocks.items():
        if node == root and row["anchor"] == "yes" and int(row["end"]) - int(row["start"]) >= filters["min_anchor_span_bp"]:
            family = row["coarse_family_id"]
            if family in anchors:
                raise ValueError(f"multiple root anchors for coarse family {family}")
            anchors[family] = row
    database = finalized / SUPPORT_DATABASE
    if has_index(finalized):
        with open_index(database) as connection:
            projected = _leaf_records(plan, blocks, anchors,
                                      lambda parent, child: coarse_projections(connection, parent, child), filters)
    else:
        edges = {(step.node_id, child): i for i, (step, child) in enumerate(
            (step, child) for step in plan.steps for child in step.child_ids
        )}
        with TemporaryDirectory(prefix="ts-final-", dir=output) as temp:
            directory = Path(temp)
            _partition_edges(finalized / "edge_support.tsv", directory, edges)
            projected = _leaf_records(plan, blocks, anchors,
                                      lambda parent, child: _legacy_projections(directory / str(edges[parent, child])),
                                      filters)
    internal = {step.node_id for step in plan.steps}
    per_leaf = {node: [] for node in plan.node_to_hal if node not in internal}
    for family, records in projected.items():
        represented = {row["leaf"] for row in records}
        if len(represented) != len(records):
            raise ValueError(f"multiple final occurrences per leaf for coarse family {family}")
        if len(represented) >= filters["min_species"]:
            for row in records:
                per_leaf[row["leaf"]].append(row)
    writers = {}
    for leaf, records in sorted(per_leaf.items()):
        records.sort(key=lambda row: (row["leaf_chrom"], row["leaf_start"], row["anchor_id"]))
        writers[f"{leaf}.blocks.tsv"] = lambda dest, rows=records: _table(dest, _FIELDS, rows)
    summary = [{"leaf": leaf, "size_eligible_root_anchors": len(anchors), "projected_blocks": len(records)}
               for leaf, records in sorted(per_leaf.items())]
    writers["summary.tsv"] = lambda dest: _table(
        dest, ("leaf", "size_eligible_root_anchors", "projected_blocks"), summary,
    )
    _write_checkpoint_files(path, writers, {
        "schema_version": CHECKPOINT_SCHEMA_VERSION, "kind": "final-root-blocks",
        "parameters": parameters, "run_identity": identity,
    })
