"""Deterministic family definitions linked by accepted exact edge evidence."""

from __future__ import annotations

import csv
from bisect import bisect_right
from collections import defaultdict
from dataclasses import asdict, replace
from pathlib import Path

from .ancestry import AncestryReader, clip_leaf, finalized_checkpoint, project_leaf_link
from .block_inputs import PairedComponent, stable_id
from .extract import _IntervalIndex
from .local_evidence import family_eligible
from .models import EdgeMappingRun, LeafOccurrence, UnmappedEdgeEvidence
from .projection import union_intervals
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
    """Check that neighbours overlap on exact bases, possibly through other neighbours."""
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


def _components(items, links):
    representatives = {item: item for item in items}

    def find(item):
        while representatives[item] != item:
            representatives[item] = representatives[representatives[item]]
            item = representatives[item]
        return item

    for a, b in links:
        x, y = find(a), find(b)
        if x != y:
            representatives[max(x, y)] = min(x, y)
    groups = defaultdict(list)
    for key in sorted(items):
        groups[find(key)].append(key)
    return groups.values()


def _coarse_tables(refinements, pieces, origins, support, depths, root, min_length):
    """Lift only unopposed, connected exact family links to structural blocks."""
    blocks, original_ids = {}, {}
    by_origin = defaultdict(list)
    for node, (coarse_blocks, lineage) in refinements.items():
        for block, origin in zip(coarse_blocks, lineage, strict=True):
            key = node, block.block_id
            blocks[key] = block
            original_ids[key] = origin["original_block_id"]
            by_origin[node, original_ids[key]].append(block)
    starts = {key: [block.start for block in track] for key, track in by_origin.items()}
    coarse_of = {}
    for key, piece in pieces.items():
        origin = key[0], origins[key]["original_block_id"]
        index = bisect_right(starts[origin], piece.start) - 1
        if index < 0:
            raise ValueError(f"fine piece has no coarse block: {piece.block_id}")
        block = by_origin[origin][index]
        if block.chrom != piece.chrom or piece.end > block.end:
            raise ValueError(f"fine piece crosses its coarse partition: {piece.block_id}")
        coarse_of[key] = key[0], block.block_id

    candidates = defaultdict(list)
    neighbours_on_edge = defaultdict(set)
    for row in support:
        parent = coarse_of[row["parent_node"], row["parent_piece_id"]]
        child = coarse_of[row["child_node"], row["child_piece_id"]]
        row.update(parent_coarse_block_id=parent[1], child_coarse_block_id=child[1], coarse_family_link="no")
        if row["family_link"] == "yes":
            candidates[parent, child].append(row)
            neighbours_on_edge[parent, child[0]].add(child)
            neighbours_on_edge[child, parent[0]].add(parent)

    links = {}
    incident = defaultdict(list)
    for (parent, child), rows in candidates.items():
        # Fine links can be valid even when their coarse endpoints are not
        # equivalent, such as two separate structural groups on one edge.
        if len(neighbours_on_edge[parent, child[0]]) != 1 or len(neighbours_on_edge[child, parent[0]]) != 1:
            continue
        links[parent, child] = rows
        for row in rows:
            incident[parent].append((row["parent_start"], row["parent_end"], child, row))
            incident[child].append((row["child_start"], row["child_end"], parent, row))
    disconnected = {key for key, rows in incident.items() if not _children_share_support(rows)}
    accepted_links = [(a, b) for a, b in links if a not in disconnected and b not in disconnected]
    for pair in accepted_links:
        for row in links[pair]:
            row["coarse_family_link"] = "yes"

    block_metadata, families = {}, []
    for component in _components(blocks, accepted_links):
        family_id = stable_id("coarse-family-", [
            (node, block_id, blocks[node, block_id].chrom, blocks[node, block_id].start,
             blocks[node, block_id].end) for node, block_id in component
        ])
        depth = min(depths[node] for node, _ in component)
        anchors = {key for key in component if depths[key[0]] == depth}
        anchor_span = max(blocks[key].end - blocks[key].start for key in anchors)
        families.append({
            "coarse_family_id": family_id,
            "scope": "root" if any(node == root for node, _ in anchors) else "clade",
            "anchor_nodes": ",".join(sorted({node for node, _ in anchors})),
            "coarse_blocks": len(component), "anchor_span_bp": anchor_span,
            "passes_minimum_size": "yes" if anchor_span >= min_length else "no",
        })
        for key in component:
            block_metadata[key] = {"coarse_family_id": family_id, "anchor": "yes" if key in anchors else "no"}

    intervals = defaultdict(list)
    for key, piece in pieces.items():
        if not family_eligible(piece):
            intervals[coarse_of[key], piece.classification, piece.mapping_status].append((piece.start, piece.end))
    masks = []
    for (key, classification, status), spans in sorted(intervals.items()):
        masks.extend({
            "coarse_family_id": block_metadata[key]["coarse_family_id"],
            "node": key[0], "coarse_block_id": key[1], "chrom": blocks[key].chrom,
            "start": start, "end": end, "classification": classification, "mapping_status": status,
        } for start, end in union_intervals(spans))
    coarse_rows = [{
        **block_metadata[key], "node": key[0], "coarse_block_id": key[1],
        "original_block_id": original_ids[key],
        "chrom": block.chrom, "start": block.start, "end": block.end,
        "classification": block.classification, "mapping_status": block.mapping_status,
    } for key, block in sorted(blocks.items())]
    family_fields = ("coarse_family_id", "scope", "anchor_nodes", "coarse_blocks", "anchor_span_bp", "passes_minimum_size")
    mask_fields = ("coarse_family_id", "node", "coarse_block_id", "chrom", "start", "end",
                   "classification", "mapping_status")
    block_fields = mask_fields + ("anchor", "original_block_id")
    writers = {
        "coarse_families.tsv": lambda p: _table(p, family_fields, sorted(families, key=lambda row: row["coarse_family_id"])),
        "coarse_blocks.tsv": lambda p: _table(p, block_fields, coarse_rows),
        "uncertainty_masks.tsv": lambda p: _table(p, mask_fields, masks),
    }
    return {piece: (key[1], block_metadata[key]["coarse_family_id"]) for piece, key in coarse_of.items()}, writers


def family_writers(packages, refinements, edges, node_order, min_length, *, coarse_refinements=None):
    """Build family equivalence from connected accepted correspondences."""
    block_aware = coarse_refinements is not None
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

    fine_links = set()
    for parent, candidates in candidates_by_parent.items():
        if block_aware and not _children_share_support(candidates):
            for _, _, _, row in candidates:
                row["family_link"] = "no"
            continue
        fine_links.update((parent, child) for _, _, child, _ in candidates)
    family_rows, piece_rows = [], []
    root = node_order[0]
    coarse_ids, coarse_writers = {}, {}
    if block_aware:
        coarse_ids, coarse_writers = _coarse_tables(coarse_refinements, pieces, origins, support, depths, root, min_length)
        support_fields += ("parent_coarse_block_id", "child_coarse_block_id", "coarse_family_link")
    for component in _components(pieces, fine_links):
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
            row = {
                "family_id": family_id, "node": node, "piece_id": piece_id,
                "chrom": block.chrom, "start": block.start, "end": block.end,
                "mapping_status": block.mapping_status, "classification": block.classification,
                "original_block_id": origins[node, piece_id]["original_block_id"],
                "anchor": "yes" if (node, piece_id) in anchors else "no",
            }
            if block_aware:
                coarse_block_id, coarse_family_id = coarse_ids[node, piece_id]
                row.update(
                    family_eligible="yes" if family_eligible(block) else "no",
                    coarse_block_id=coarse_block_id, coarse_family_id=coarse_family_id,
                )
            piece_rows.append(row)
    family_rows.sort(key=lambda row: row["family_id"])
    piece_rows.sort(key=lambda row: (row["family_id"], rank[row["node"]], row["chrom"], row["start"], row["piece_id"]))
    family_fields = ("family_id", "scope", "anchor_nodes", "pieces", "anchor_span_bp", "passes_minimum_size")
    piece_fields = ("family_id", "node", "piece_id", "chrom", "start", "end", "mapping_status",
                    "classification", "original_block_id", "anchor")
    if block_aware:
        piece_fields += ("family_eligible", "coarse_family_id", "coarse_block_id")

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
        **coarse_writers,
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
