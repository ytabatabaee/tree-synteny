"""Deterministic family definitions linked by accepted exact edge evidence."""

from __future__ import annotations

import csv
from collections import defaultdict
from dataclasses import asdict, replace
from pathlib import Path

from .ancestry import AncestryReader, clip_leaf, finalized_checkpoint, project_leaf_link
from .block_inputs import PairedComponent, stable_id
from .extract import _IntervalIndex
from .local_evidence import family_eligible
from .models import EdgeMappingRun, LeafOccurrence, UnmappedEdgeEvidence
from .reconcile import ReconciledOccurrence
from .utils import accepted_mapping


def _table(path, fields, rows):
    with Path(path).open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _rows(path):
    with Path(path).open(newline="", encoding="utf-8") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def _children_share_support(candidates):
    """Find exact interval overlap between child pieces of one coarse parent."""
    children = {child for _, _, child, _ in candidates}
    if len(children) < 2:
        return True
    representatives = {child: child for child in children}

    def find(child):
        while representatives[child] != child:
            representatives[child] = representatives[representatives[child]]
            child = representatives[child]
        return child

    furthest_end, furthest_child = -1, None
    for start, end, child, _ in sorted(candidates, key=lambda candidate: candidate[:3]):
        if start < furthest_end:
            representatives[find(child)] = find(furthest_child)
        if end > furthest_end:
            furthest_end, furthest_child = end, child
    return len({find(child) for child in children}) == 1


def family_writers(packages, refinements, edges, node_order, min_length, *, block_aware=False):
    """Build family equivalence from connected accepted correspondences."""
    pieces, origins = {}, {}
    by_origin, by_parent_chrom = defaultdict(list), defaultdict(list)
    rank = {node: i for i, node in enumerate(node_order)}
    depths = {node_order[0]: 0}
    for parent, child in sorted(edges, key=lambda key: rank[key[0]]):
        depths[child] = depths[parent] + 1
    for node, (blocks, lineage) in refinements.items():
        for block, origin in zip(blocks, lineage, strict=True):
            key = node, block.block_id
            pieces[key], origins[key] = block, origin
            by_origin[node, origin["original_block_id"]].append(block)
            by_parent_chrom[node, block.chrom].append(block)
    indices = {key: _IntervalIndex(blocks) for key, blocks in by_parent_chrom.items()}
    representatives = {piece: piece for piece in pieces}

    def find(piece):
        while representatives[piece] != piece:
            representatives[piece] = representatives[representatives[piece]]
            piece = representatives[piece]
        return piece

    support, unresolved = [], []
    candidates_by_parent = defaultdict(list)
    fields = tuple(EdgeMappingRun.__dataclass_fields__)
    support_fields = ("parent_piece_id", "child_piece_id", "family_link", *fields)
    for (_parent, _child), runs in sorted(edges.items()):
        for run in runs:
            if not accepted_mapping(run):
                unresolved.append(asdict(run))
                continue
            index = indices.get((run.parent_node, run.parent_chrom))
            if index is None:
                continue
            geometry = PairedComponent(run.child_chrom, run.child_start, run.child_end, run.parent_chrom,
                                       run.parent_start, run.parent_end, run.strand)
            for child in by_origin[run.child_node, run.child_block_id]:
                if child.chrom != run.child_chrom:
                    continue
                clipped = geometry.clip("child", child.start, child.end)
                if clipped is None:
                    continue
                parents = index.query(clipped.parent_start, clipped.parent_end)
                if len(parents) > 1:
                    raise ValueError("accepted edge crosses a finalized boundary without a matching cut")
                for parent in parents:
                    exact = clipped.clip("parent", parent.start, parent.end)
                    a, b = (parent.node, parent.block_id), (child.node, child.block_id)
                    family_link = parent.classification not in {
                        "duplication_conflict", "orientation_conflict", "order_conflict",
                    }
                    if block_aware:
                        # Both endpoints are finalized pieces with locally
                        # recomputed eligibility and closed exact boundaries.
                        family_link = family_eligible(parent) and family_eligible(child)
                    row = {
                        "parent_piece_id": a[1], "child_piece_id": b[1],
                        "family_link": "yes" if family_link else "no",
                        **asdict(run), **asdict(exact),
                    }
                    support.append(row)
                    if family_link:
                        candidates_by_parent[a].append((exact.parent_start, exact.parent_end, b, row))

    for parent, candidates in candidates_by_parent.items():
        if block_aware and not _children_share_support(candidates):
            for _, _, _, row in candidates:
                row["family_link"] = "no"
            continue
        for _, _, child, _ in candidates:
            x, y = find(parent), find(child)
            if x != y:
                representatives[max(x, y)] = min(x, y)

    members = defaultdict(list)
    for key in sorted(pieces):
        members[find(key)].append(key)
    family_rows, piece_rows = [], []
    root = node_order[0]
    for component in members.values():
        family_id = stable_id("family-", [
            (node, piece_id, pieces[node, piece_id].chrom, pieces[node, piece_id].start,
             pieces[node, piece_id].end) for node, piece_id in component
        ])
        min_depth = min(depths[node] for node, _ in component)
        anchors = [key for key in component if depths[key[0]] == min_depth]
        anchor_length = max(pieces[key].end - pieces[key].start for key in anchors)
        family_rows.append({
            "family_id": family_id, "scope": "root" if any(node == root for node, _ in anchors) else "clade",
            "anchor_nodes": ",".join(sorted({node for node, _ in anchors})),
            "pieces": len(component), "anchor_span_bp": anchor_length,
            "passes_minimum_size": "yes" if anchor_length >= min_length else "no",
        })
        for node, piece_id in component:
            block = pieces[node, piece_id]
            piece_rows.append({
                "family_id": family_id, "node": node, "piece_id": piece_id,
                "chrom": block.chrom, "start": block.start, "end": block.end,
                "mapping_status": block.mapping_status, "classification": block.classification,
                "original_block_id": origins[node, piece_id]["original_block_id"],
                **({"family_eligible": "yes" if family_eligible(block) else "no"} if block_aware else {}),
                "anchor": "yes" if (node, piece_id) in anchors else "no",
            })
    family_rows.sort(key=lambda row: row["family_id"])
    piece_rows.sort(key=lambda row: (row["family_id"], rank[row["node"]], row["chrom"], row["start"], row["piece_id"]))
    family_fields = ("family_id", "scope", "anchor_nodes", "pieces", "anchor_span_bp", "passes_minimum_size")
    piece_fields = ("family_id", "node", "piece_id", "chrom", "start", "end", "mapping_status",
                    "classification", "original_block_id", "anchor")
    if block_aware:
        piece_fields += ("family_eligible",)

    def missing_rows():
        for (parent, child), runs in sorted(edges.items()):
            by_block = defaultdict(list)
            for run in runs:
                by_block[run.child_block_id].append((run.child_start, run.child_end))
            absent = set()
            for side in ("left", "right"):
                path = packages[parent].path / f"{side}_unmapped_edge_evidence.tsv"
                if path.exists():
                    for row in _rows(path):
                        if row["child_node"] == child:
                            absent.add(row["child_block_id"])
                            yield row
            for block in packages[child].blocks:
                if block.block_id in absent:
                    continue
                pending = block.start
                for lo, hi in sorted([*by_block[block.block_id], (block.end, block.end)]):
                    if lo > pending:
                        yield asdict(UnmappedEdgeEvidence(child, parent, block.block_id,
                            block.chrom, pending, lo, "unaligned", "no paired component covers this span",
                            f"{block.block_id}:{pending}-{lo}"))
                    pending = max(pending, hi)

    return {
        "families.tsv": lambda p: _table(p, family_fields, family_rows),
        "pieces.tsv": lambda p: _table(p, piece_fields, piece_rows),
        "edge_support.tsv": lambda p: _table(p, support_fields, support),
        "unresolved.tsv": lambda p: _table(p, fields, unresolved),
        "unmapped.tsv": lambda p: _table(p, tuple(UnmappedEdgeEvidence.__dataclass_fields__), missing_rows()),
    }


def export_descendants(run_dir, output):
    """Stream exact extant support relative to each finalized family anchor."""
    root = Path(run_dir)
    finalized = finalized_checkpoint(root)
    if finalized is None:
        raise ValueError("run has no finalized families. Run refine-downward first.")
    reader = AncestryReader(root)
    pieces = {(row["node"], row["piece_id"]): row for row in _rows(finalized / "pieces.tsv")}
    nonleaves = {path.parent.name for path in (root / "nodes").glob("*/ancestry_links.tsv")}
    by_parent = defaultdict(dict)
    for run in _rows(finalized / "edge_support.tsv"):
        if run["family_link"] != "yes":
            continue
        parent_key = run["parent_node"], run["parent_piece_id"]
        child_key = run["child_node"], run["child_piece_id"]
        coords = tuple(int(run[field]) for field in ("child_start", "child_end", "parent_start", "parent_end"))
        c0, c1, p0, p1 = coords
        identity = (child_key, coords, run["strand"], run["child_occurrence_id"], run["copy_id"], run["status"])
        by_parent[parent_key].setdefault(identity, ReconciledOccurrence(
            run["parent_piece_id"], stable_id("link-", identity), run["child_node"],
            run["child_chrom"], c0, c1, run["strand"], run["copy_id"], run["status"],
            run["parent_node"], run["parent_chrom"], p0, p1, "partial", run["source_anchor_id"],
            "", run["child_node"], run["child_piece_id"], run["child_occurrence_id"],
        ))

    def visit(key):
        piece = pieces[key]
        if key[0] not in nonleaves:
            lo, hi = int(piece["start"]), int(piece["end"])
            for row in reader.seeds(key[0]).get(piece["original_block_id"], ()):
                clipped = clip_leaf(row, lo, hi)
                if clipped is not None:
                    yield replace(clipped, block_id=key[1])
            return
        for link in by_parent[key].values():
            for row in visit((link.child_node, link.child_block_id)):
                projected = project_leaf_link(row, link)
                if projected is not None:
                    yield projected

    def records():
        for key, piece in pieces.items():
            if piece["anchor"] != "yes":
                continue
            for row in sorted(visit(key), key=lambda r: (r.leaf, r.chrom, r.start, r.end, r.occurrence_id)):
                yield {"family_id": piece["family_id"], "piece_id": piece["piece_id"], **asdict(row)}

    if Path(output).resolve().is_relative_to(finalized.resolve()):
        raise ValueError("descendant export must be outside the immutable downward checkpoint")
    _table(output, ("family_id", "piece_id", *LeafOccurrence.__dataclass_fields__), records())
