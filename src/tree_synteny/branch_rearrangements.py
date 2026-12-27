"""Compare finalized root-anchored block orders on each guide-tree edge."""

from __future__ import annotations

import csv
import json
from bisect import bisect_right
from collections import Counter, defaultdict
from functools import partial
from itertools import groupby, pairwise
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import NamedTuple

from .ancestry import finalized_checkpoint
from .checkpoints import checkpoint_table, read_checkpoint_manifest
from .exact_evidence import SUPPORT_DATABASE, coarse_projections, has_index, open_index
from .final_blocks import _legacy_projections, _partition_edges, _rows
from .projection import union_intervals
from .tree import build_traversal_plan
from .utils import project_interval


class Block(NamedTuple):
    id: str
    family: str
    chrom: str
    start: int
    end: int
    anchor: bool


class BranchLink(NamedTuple):
    anchor: str
    parent: Block
    child: Block
    strand: str
    parent_parts: list
    child_parts: list


def _ordered_tracks(blocks):
    order = sorted(blocks.values(), key=lambda row: (row.chrom, row.start, row.end, row.id))
    return {chrom: list(rows) for chrom, rows in groupby(order, key=lambda row: row.chrom)}


def _observe(orders, matches):
    """An end is observable when an exact component reaches the marker boundary."""
    joins = {}
    for chrom, rows in orders.items():
        overlap = set()
        furthest = None
        for block in rows:
            if furthest is not None and block.start < furthest.end:
                overlap.update((furthest.id, block.id))
            if furthest is None or block.end > furthest.end:
                furthest = block
        for left, right in pairwise(rows):
            if left.id in overlap or right.id in overlap:
                continue
            if left.id not in matches or right.id not in matches:
                continue
            left_end, right_end = matches[left.id][1], matches[right.id][0]
            if left_end is not None and right_end is not None:
                joins[tuple(sorted((left_end, right_end)))] = (chrom, left.end, right.start, left_end, right_end)
    return joins


def _ends(anchor, block, parts, reversed_order):
    left, right = (1, 0) if reversed_order else (0, 1)
    return ((anchor, left) if parts[0][0] == block.start else None,
            (anchor, right) if parts[-1][1] == block.end else None)


def _partner_components(lost, gained):
    adjacent = defaultdict(set)
    for first, second in lost | gained:
        adjacent[first].add(second)
        adjacent[second].add(first)
    unseen = set(adjacent)
    for first in sorted(adjacent):
        if first not in unseen:
            continue
        pending = [first]
        ends = set()
        while pending:
            end = pending.pop()
            if end in ends:
                continue
            ends.add(end)
            pending.extend(adjacent[end] - ends)
        unseen.difference_update(ends)
        yield ends


def _inversion(lost_rows, gained, links, parent_order, child_order, parent_ids, child_ids):
    first, second = sorted(lost_rows, key=lambda row: (row[0], row[1], row[2]))
    if first[0] != second[0]:
        return False
    outer_left, inner_left = first[3:]
    inner_right, outer_right = second[3:]
    if {tuple(sorted((outer_left, inner_right))), tuple(sorted((inner_left, outer_right)))} != gained:
        return False
    p_left, p_right = links[outer_left[0]].parent, links[outer_right[0]].parent
    c_left, c_right = links[outer_left[0]].child, links[outer_right[0]].child
    if c_left.chrom != c_right.chrom:
        return False

    def between(rows, left, right):
        start = bisect_right(rows, min(left.start, right.start), key=lambda block: block.start)
        for index in range(start, len(rows)):
            block = rows[index]
            if block.start >= max(left.start, right.start):
                break
            yield block

    parent_inner = [parent_ids.get(block.id) for block in between(parent_order[p_left.chrom], p_left, p_right)]
    child_inner = [child_ids.get(block.id) for block in between(child_order[c_left.chrom], c_left, c_right)]
    reverse_chromosome = c_left.start > c_right.start
    expected_sign = "+" if reverse_chromosome else "-"
    return (bool(parent_inner) and None not in parent_inner and None not in child_inner
            and child_inner == (parent_inner if reverse_chromosome else parent_inner[::-1])
            and all(links[anchor].strand == expected_sign for anchor in parent_inner))


def detect_rearrangements(parent, child, links, max_gap):
    """Recognize isolated changes supported by observed adjacencies on both sides."""
    candidates = defaultdict(list)
    for link in links:
        candidates[link.anchor].append(link)
    unique = {anchor: rows[0] for anchor, rows in candidates.items() if len(rows) == 1}
    parent_order, child_order = _ordered_tracks(parent), _ordered_tracks(child)
    a = _observe(parent_order, {
        row.parent.id: _ends(key, row.parent, row.parent_parts, False) for key, row in unique.items()
    })
    b = _observe(child_order, {
        row.child.id: _ends(key, row.child, row.child_parts, row.strand == "-") for key, row in unique.items()
    })
    a, b = ({edge: row for edge, row in joins.items() if row[2] - row[1] <= max_gap} for joins in (a, b))
    lost, gained = a.keys() - b.keys(), b.keys() - a.keys()
    parent_changed = {end: edge for edge in lost for end in edge}
    child_changed = {end: edge for edge in gained for end in edge}
    parent_ids = {link.parent.id: anchor for anchor, link in unique.items()}
    child_ids = {link.child.id: anchor for anchor, link in unique.items()}
    events = []
    for ends in _partner_components(lost, gained):
        before = {parent_changed[end] for end in ends if end in parent_changed}
        after = {child_changed[end] for end in ends if end in child_changed}
        if len(ends) != 4 or len(before) != 2 or len(after) != 2:
            continue
        lost_rows = [a[edge] for edge in sorted(before)]
        gained_rows = [b[edge] for edge in sorted(after)]
        if _inversion(lost_rows, after, unique, parent_order, child_order, parent_ids, child_ids):
            kind = "inversion"
        elif len({row[0] for row in lost_rows}) == len({row[0] for row in gained_rows}) == 2:
            kind = "intersequence_exchange"
        else:
            continue
        events.append({
            "type": kind, "anchors": sorted({end[0] for end in ends}),
            "lost": sorted(before), "gained": sorted(after),
            "parentBreakpoints": sorted(row[:3] for row in lost_rows),
            "childBreakpoints": sorted(row[:3] for row in gained_rows),
        })
    other_lost = lost - {edge for event in events for edge in event["lost"]}
    other_gained = gained - {edge for event in events for edge in event["gained"]}
    return events, set(b), other_lost, other_gained


def _project(rows, parents, sources, targets, anchors):
    matches, masks = defaultdict(lambda: ([], [])), defaultdict(list)
    ends = {block: [hi for _, hi in parts] for block, parts in parents.items()}
    for parent, child, p0, p1, q0, q1, strand in rows:
        if parent not in parents:
            continue
        one, two = sources[parent], targets[child]
        if (one.family != two.family or p1 - p0 != q1 - q0 or strand not in {"+", "-"}
                or not (one.start <= p0 < p1 <= one.end and two.start <= q0 < q1 <= two.end)):
            raise ValueError(f"Invalid finalized coarse support for {parent} → {child}")
        parent_parts, child_parts = matches[parent, child, strand]
        parts = parents[parent]
        for index in range(bisect_right(ends[parent], p0), len(parts)):
            start, end = parts[index]
            if start >= p1:
                break
            lo, hi = max(start, p0), min(end, p1)
            target = project_interval(lo, hi, p0, p1, q0, strand)
            parent_parts.append((lo, hi))
            child_parts.append(target)
    links = [BranchLink(anchors[sources[p].family].id, sources[p], targets[q], strand,
                        union_intervals(before), union_intervals(after))
             for (p, q, strand), (before, after) in matches.items() if before]
    for link in links:
        masks[link.child.id].extend(link.child_parts)
    return links, {block: union_intervals(parts) for block, parts in masks.items()}


def _stage_inventory(source, scratch, node_ids):
    for node, rows in groupby(_rows(source), key=lambda row: row["node"]):
        with (scratch / f"node-{node_ids[node]}.tsv").open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerows((row["coarse_block_id"], row["coarse_family_id"], row["chrom"], row["start"],
                              row["end"], row["anchor"]) for row in rows)


def _load_inventory(path):
    if not path.exists():
        return {}
    with path.open(newline="") as handle:
        return {name: Block(name, family, chrom, int(lo), int(hi), anchor == "yes")
                for name, family, chrom, lo, hi, anchor in csv.reader(handle, delimiter="\t")}


def _sequence_sizes(run, node, blocks, selected):
    sizes = {}
    if (source := run / "sequences" / node / "genome.sizes").is_file():
        with source.open() as handle:
            sizes = {name: int(length) for name, length in (line.rsplit(None, 1) for line in handle)}
    extents = defaultdict(int)
    for block in blocks.values():
        if block.chrom in selected:
            extents[block.chrom] = max(extents[block.chrom], block.end)
    if any(chrom in sizes and sizes[chrom] < end for chrom, end in extents.items()):
        raise ValueError(f"Finalized blocks extend beyond the sequence inventory for {node}")
    return {chrom: [sizes.get(chrom, end), chrom in sizes] for chrom, end in extents.items()}


def _asset_json(path, value):
    path.write_text(json.dumps(value, separators=(",", ":"), ensure_ascii=False).replace("<", "\\u003c"))


def _write_tsv(path, fields, rows):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)


def _branch_assets(run, output, scratch, plan, source, rows_for_edge, filters, max_gap):
    node_ids = {node: index for index, node in enumerate(plan.node_to_hal)}
    _stage_inventory(source, scratch, node_ids)

    def inventory(node):
        return _load_inventory(scratch / f"node-{node_ids[node]}.tsv")

    root = inventory(plan.root.node_id)
    anchors = {}
    for row in root.values():
        if row.anchor and row.end - row.start >= filters["min_anchor_span_bp"]:
            if row.family in anchors:
                raise ValueError(f"Multiple finalized root anchors for {row.family}")
            anchors[row.family] = row
    root_sizes = {anchor.id: anchor.end - anchor.start for anchor in anchors.values()}
    reached = Counter()
    edges = {}

    def eligible_leaf_masks(masks):
        return {key: parts for key, parts in masks.items()
                if sum(hi - lo for lo, hi in parts) >= filters["min_leaf_aligned_bp"]}

    def visit(node, blocks, masks):
        if node.is_leaf:
            eligible = [blocks[key].family for key in masks]
            if len(set(eligible)) != len(eligible):
                raise ValueError(f"Multiple final occurrences for one family at {node.node_id}")
            reached.update(anchors[family].id for family in eligible)
        siblings = {}
        for child in node.children:
            targets = inventory(child.node_id)
            rows = rows_for_edge(node.node_id, child.node_id) if masks else ()
            links, child_masks = _project(rows, masks, blocks, targets, anchors)
            if child.is_leaf:
                child_masks = eligible_leaf_masks(child_masks)
                links = [link for link in links if link.child.id in child_masks]
            key = child.node_id + "|" + node.node_id
            index = len(edges)
            temporary = scratch / f"links-{index}.json"
            counts = Counter(link.anchor for link in links)
            _asset_json(temporary, [
                [link.anchor, link.parent.chrom, link.parent_parts[0][0], link.parent_parts[-1][1],
                 link.child.chrom, link.child_parts[0][0], link.child_parts[-1][1], link.strand,
                 sum(hi - lo for lo, hi in link.child_parts), root_sizes[link.anchor], counts[link.anchor] > 1]
                for link in links
            ])
            events, observed, lost, gained = detect_rearrangements(blocks, targets, links, max_gap)
            _asset_json(scratch / f"joins-{index}.json", [sorted(lost), sorted(gained)])
            edges[key] = {
                "parent": node.node_id, "child": child.node_id, "index": index,
                "parentSizes": _sequence_sizes(run, node.node_id, blocks, {link.parent.chrom for link in links}),
                "childSizes": _sequence_sizes(run, child.node_id, targets, {link.child.chrom for link in links}),
                "events": events,
            }
            siblings[child.node_id] = observed, events
            del links
            print(f"{node.node_id} → {child.node_id}: {len(counts):,} linked anchors, {len(events):,} candidates",
                  flush=True)
            visit(child, targets, child_masks)
        for child, (_, events) in siblings.items():
            for event in events:
                lost = {tuple(edge) for edge in event["lost"]}
                gained = {tuple(edge) for edge in event["gained"]}
                event["sisterStates"] = {
                    sibling: ("parent" if lost <= observed else "child" if gained <= observed else "unknown")
                    for sibling, (observed, _) in siblings.items() if child != sibling
                }

    root_masks = {row.id: [(row.start, row.end)] for row in anchors.values()}
    if plan.root.is_leaf:
        root_masks = eligible_leaf_masks(root_masks)
    visit(plan.root, root, root_masks)
    eligible = {anchor for anchor, count in reached.items() if count >= filters["min_species"]}
    index = {}
    summaries, event_rows = [], []
    for key, data in edges.items():
        ordinal = data.pop("index")
        links = json.loads((scratch / f"links-{ordinal}.json").read_text())
        links = [row for row in links if row[0] in eligible]
        events = [event for event in data["events"] if set(event["anchors"]) <= eligible]
        lost, gained = json.loads((scratch / f"joins-{ordinal}.json").read_text())
        other_lost, other_gained = (sum(all(end[0] in eligible for end in edge) for edge in joins)
                                    for joins in (lost, gained))
        data = dict(data, links=links, events=events, otherLost=other_lost, otherGained=other_gained)
        counts = Counter(event["type"] for event in events)
        summaries.append((data["parent"], data["child"], len(links), counts["inversion"],
                          counts["intersequence_exchange"], other_lost, other_gained))
        event_rows.extend((data["parent"], data["child"], event["type"], ",".join(event["anchors"]),
                           json.dumps(event["parentBreakpoints"]), json.dumps(event["childBreakpoints"]),
                           json.dumps(event["sisterStates"])) for event in events)
        filename = f"branch-{ordinal}.js"
        asset = output / filename
        asset.write_text("registerFinalBranch(" + json.dumps(key) + "," +
                         json.dumps(data, ensure_ascii=False, separators=(",", ":")).replace("<", "\\u003c") + ");\n")
        index[key] = {"file": filename, "links": len(data["links"]), "events": len(data["events"])}
    _write_tsv(output / "branches.tsv", ("parent", "child", "span_links", "inversions",
                                        "intersequence_exchanges", "other_lost", "other_gained"), summaries)
    _write_tsv(output / "events.tsv", ("parent", "child", "candidate", "root_anchors",
                                      "parent_breakpoints", "child_breakpoints", "sister_states"), event_rows)
    return {"anchors": len(eligible), "edges": index}


def export_branches(run_dir, output_dir, *, min_anchor_span=None, max_gap=100_000):
    run, output = Path(run_dir).resolve(), Path(output_dir).resolve()
    if output.exists() or output.is_relative_to(run):
        raise ValueError("Select a fresh output directory outside the run.")
    final = finalized_checkpoint(run)
    if final is None:
        raise ValueError("The run has no finalized block families.")
    manifest, digest = read_checkpoint_manifest(final)
    leaf_manifest, _ = read_checkpoint_manifest(run / "final")
    if leaf_manifest["parameters"]["downward_manifest"] != digest:
        raise ValueError("Saved final block filters do not match the finalized families.")
    filters = leaf_manifest["parameters"]["filters"].copy()
    if min_anchor_span is not None:
        if min_anchor_span < 1:
            raise ValueError("Minimum anchor span must be positive.")
        filters["min_anchor_span_bp"] = min_anchor_span
    if max_gap < 0:
        raise ValueError("Maximum gap must be nonnegative.")
    plan = build_traversal_plan(run / "hal-tree.nwk", run / "node-map.tsv", allow_polytomy=True)
    if plan.tree_sha256 != manifest["identity"]["tree_sha256"]:
        raise ValueError("The guide tree does not match finalization.")
    inventory = checkpoint_table(final, manifest, "coarse_blocks.tsv")
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".branch-export-", dir=output.parent) as temporary:
        scratch = Path(temporary)
        staged = scratch / "published"
        staged.mkdir()
        if has_index(final):
            evidence = checkpoint_table(final, manifest, SUPPORT_DATABASE)
            evidence.verify()
            with open_index(evidence.path) as connection:
                payload = _branch_assets(run, staged, scratch, plan, inventory,
                                         partial(coarse_projections, connection), filters, max_gap)
        else:
            keys = {(step.node_id, child): index for index, (step, child) in enumerate(
                (step, child) for step in plan.steps for child in step.child_ids
            )}
            _partition_edges(checkpoint_table(final, manifest, "edge_support.tsv"), scratch, keys)

            def projections(parent, child):
                return _legacy_projections(scratch / str(keys[parent, child]))

            payload = _branch_assets(run, staged, scratch, plan, inventory, projections, filters, max_gap)
        payload.update({"run": str(run), "finalizedManifest": digest, "root": plan.root.node_id,
                        "treeSha256": plan.tree_sha256, "filters": filters, "maxGap": max_gap})
        _asset_json(staged / "branch-index.json", payload)
        staged.replace(output)
    return payload
