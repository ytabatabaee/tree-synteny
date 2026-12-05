"""Deterministic family definitions linked by accepted exact edge evidence."""

from __future__ import annotations

import csv
import sqlite3
from bisect import bisect_right
from collections import defaultdict
from contextlib import closing
from dataclasses import asdict, replace
from itertools import groupby, islice
from operator import attrgetter, itemgetter
from pathlib import Path
from time import perf_counter

from .ancestry import AncestryReader, clip_leaf, finalized_checkpoint, project_leaf_link
from .block_inputs import PairedComponent, stable_id
from .checkpoints import open_table
from .extract import _IntervalIndex
from .local_evidence import family_eligible
from .models import EdgeMappingRun, LeafOccurrence, UnmappedEdgeEvidence
from .projection import RefinedPieces, union_intervals
from .reconcile import ReconciledOccurrence
from .utils import accepted_mapping, log_memory_phase

_EDGE_FIELDS = tuple(EdgeMappingRun.__dataclass_fields__)
_edge_values = attrgetter(*_EDGE_FIELDS)


def _table(path, fields, rows):
    with Path(path).open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _rows(path):
    with open_table(path) as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def _children_share_support(candidates):
    """Accumulate connectivity from intervals ordered by their start coordinates."""
    representatives = {}

    def find(child):
        while representatives[child] != child:
            representatives[child] = representatives[representatives[child]]
            child = representatives[child]
        return child

    furthest_end, furthest_child = -1, None
    for start, end, child in candidates:
        representatives.setdefault(child, child)
        if start < furthest_end:
            representatives[find(child)] = find(furthest_child)
        if end > furthest_end:
            furthest_end, furthest_child = end, child
    root = find(furthest_child) if representatives else None
    return representatives.keys(), all(find(child) == root for child in representatives)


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


def _fine_links(connection, piece_keys, disconnected, block_aware):
    rows = connection.execute(
        "SELECT parent, p0, p1, child FROM support WHERE eligible ORDER BY parent, p0, p1, child",
    )
    for parent, group in groupby(rows, itemgetter(0)):
        if block_aware:
            children, connected = _children_share_support((lo, hi, child) for _, lo, hi, child in group)
            if not connected:
                disconnected.add(parent)
                continue
        else:
            children = {child for _, _, _, child in group}
        for child in children:
            yield piece_keys[parent], piece_keys[child]


def _eligible_coarse_intervals(connection, coarse_by_piece, disconnected):
    for parent, child, p0, p1, q0, q1 in connection.execute(
        "SELECT parent, child, p0, p1, q0, q1 FROM support NOT INDEXED WHERE eligible",
    ):
        if parent not in disconnected:
            yield coarse_by_piece[parent], coarse_by_piece[child], p0, p1, q0, q1


def _accepted_coarse_links(connection, coarse_keys, coarse_by_piece, disconnected):
    # The value for each block and neighbouring node is its sole compatible
    # block, or None if more than one distinct block competes on that edge.
    neighbours = {}
    for parent, child, *_ in _eligible_coarse_intervals(connection, coarse_by_piece, disconnected):
        for block, other in ((parent, child), (child, parent)):
            key = block, coarse_keys[other][0]
            if neighbours.setdefault(key, other) != other:
                neighbours[key] = None
    candidates = {
        (block, other) for (block, _), other in neighbours.items()
        if other is not None and block < other and neighbours.get((other, coarse_keys[block][0])) == block
    }
    del neighbours
    if not candidates:
        return candidates

    def incident_rows():
        for parent, child, p0, p1, q0, q1 in _eligible_coarse_intervals(connection, coarse_by_piece, disconnected):
            if (min(parent, child), max(parent, child)) in candidates:
                yield parent, p0, p1, child
                yield child, q0, q1, parent

    # Distinct ranges suffice for the support-connectivity check. Keeping the
    # sorted ranges on disk avoids two Python incidence records per support row.
    connection.execute(
        "CREATE TABLE incident (block INTEGER, lo INTEGER, hi INTEGER, neighbour INTEGER, "
        "PRIMARY KEY (block, lo, hi, neighbour)) WITHOUT ROWID",
    )
    connection.executemany("INSERT OR IGNORE INTO incident VALUES (?, ?, ?, ?)", incident_rows())
    rows = connection.execute("SELECT block, lo, hi, neighbour FROM incident ORDER BY block, lo, hi, neighbour")
    rejected = set()
    for block, group in groupby(rows, itemgetter(0)):
        _, connected = _children_share_support((lo, hi, other) for _, lo, hi, other in group)
        if not connected:
            rejected.add(block)
    connection.execute("DROP TABLE incident")
    return {(a, b) for a, b in candidates if a not in rejected and b not in rejected}


def _coarse_tables(refinements, pieces, origins, piece_keys, connection, disconnected,
                   depths, root, min_length):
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

    coarse_keys = tuple(blocks)
    coarse_ids = {block: i for i, block in enumerate(coarse_keys)}
    coarse_by_piece = tuple(coarse_ids[coarse_of[key]] for key in piece_keys)
    del starts, by_origin, coarse_ids
    accepted = _accepted_coarse_links(connection, coarse_keys, coarse_by_piece, disconnected)
    accepted_links = ((coarse_keys[a], coarse_keys[b]) for a, b in accepted)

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
    metadata = {piece: (key[1], block_metadata[key]["coarse_family_id"]) for piece, key in coarse_of.items()}
    return metadata, writers, (coarse_keys, coarse_by_piece, accepted)


def _exact_support(refinements, edge_runs, piece_ids, block_aware):
    """Yield clipped rows as coordinates, integer piece IDs and input offsets."""
    by_parent_chrom = defaultdict(list)
    children = {node: RefinedPieces(*partition) for node, partition in refinements.items()}
    for node, (blocks, _) in refinements.items():
        for block in blocks:
            by_parent_chrom[node, block.chrom].append(block)
    indices = {key: _IntervalIndex(by_parent_chrom.pop(key)) for key in tuple(by_parent_chrom)}
    for edge_id, runs in enumerate(edge_runs):
        for run_id, run in enumerate(runs):
            if not accepted_mapping(run):
                continue
            index = indices.get((run.parent_node, run.parent_chrom))
            if index is None:
                continue
            geometry = PairedComponent(run.child_chrom, run.child_start, run.child_end, run.parent_chrom,
                                       run.parent_start, run.parent_end, run.strand)
            for child in children[run.child_node].overlaps(
                run.child_block_id, run.child_chrom, run.child_start, run.child_end,
            ):
                clipped = geometry.clip("child", child.start, child.end)
                parents = index.query(clipped.parent_start, clipped.parent_end)
                if len(parents) > 1:
                    raise ValueError("accepted edge crosses a finalized boundary without a matching cut")
                for parent in parents:
                    exact = clipped.clip("parent", parent.start, parent.end)
                    family_link = parent.classification not in {
                        "duplication_conflict", "orientation_conflict", "order_conflict",
                    }
                    if block_aware:
                        # Both endpoints are finalized pieces with locally
                        # recomputed eligibility and closed exact boundaries.
                        family_link = family_eligible(parent) and family_eligible(child)
                    yield (
                        edge_id, run_id, piece_ids[parent.node, parent.block_id],
                        piece_ids[child.node, child.block_id], exact.parent_start, exact.parent_end,
                        exact.child_start, exact.child_end, family_link,
                    )


def _support_rows(database, edge_runs, piece_keys, disconnected, coarse_links):
    # Support was inserted in edge/run order. Decode each source record at
    # most once, even when multiple exact pieces cite the same record.
    current_edge = current_run = -1
    source_rows = iter(())
    provenance = {}
    with closing(sqlite3.connect(database)) as connection:
        for edge, run, parent, child, p0, p1, q0, q1, eligible in connection.execute(
            "SELECT edge, run, parent, child, p0, p1, q0, q1, eligible FROM support ORDER BY rowid",
        ):
            if edge != current_edge:
                if edge < current_edge:
                    raise ValueError("family support is out of edge order")
                source_rows = iter(edge_runs[edge])
                current_edge, current_run = edge, -1
            if run != current_run:
                if run < current_run:
                    raise ValueError("family support is out of run order")
                source = next(islice(source_rows, run - current_run - 1, None), None)
                if source is None:
                    raise ValueError("family support refers to a missing edge run")
                provenance = dict(zip(_EDGE_FIELDS, _edge_values(source), strict=True))
                current_run = run
            family_link = eligible and parent not in disconnected
            row = provenance.copy()
            row.update(
                parent_piece_id=piece_keys[parent][1], child_piece_id=piece_keys[child][1],
                family_link="yes" if family_link else "no",
                parent_start=p0, parent_end=p1, child_start=q0, child_end=q1,
            )
            if coarse_links is not None:
                coarse_keys, coarse_by_piece, accepted = coarse_links
                a, b = coarse_by_piece[parent], coarse_by_piece[child]
                linked = family_link and (min(a, b), max(a, b)) in accepted
                row.update(
                    parent_coarse_block_id=coarse_keys[a][1], child_coarse_block_id=coarse_keys[b][1],
                    coarse_family_link="yes" if linked else "no",
                )
            yield row


def family_writers(packages, refinements, edges, node_order, min_length, *, scratch, inputs, coarse_refinements=None):
    """Build families using disk-backed exact support and compact in-memory graph state."""
    block_aware = coarse_refinements is not None
    pieces, origins = {}, {}
    rank = {node: i for i, node in enumerate(node_order)}
    depths = {node_order[0]: 0}
    for parent, child in sorted(edges, key=lambda key: rank[key[0]]):
        depths[child] = depths[parent] + 1
    for node, (blocks, lineage) in refinements.items():
        for block, origin in zip(blocks, lineage, strict=True):
            key = node, block.block_id
            pieces[key], origins[key] = block, origin
    piece_keys = tuple(pieces)
    piece_ids = {key: i for i, key in enumerate(piece_keys)}
    edge_runs = tuple(runs for _, runs in sorted(edges.items()))
    database = scratch / "family-support.sqlite"
    disconnected = set()
    family_rows, piece_rows = [], []
    root = node_order[0]
    coarse_ids, coarse_writers = {}, {}
    coarse_links = None
    support_fields = ("parent_piece_id", "child_piece_id", "family_link", *_EDGE_FIELDS)
    # The spool is temporary and remains private until all output tables can
    # be published together. Full provenance stays in the input edge records.
    with closing(sqlite3.connect(database)) as connection:
        connection.executescript(
            "PRAGMA journal_mode = OFF; PRAGMA synchronous = OFF; "
            "PRAGMA cache_size = -65536; PRAGMA temp_store = FILE; "
            "CREATE TABLE support (edge INTEGER, run INTEGER, parent INTEGER, child INTEGER, "
            "p0 INTEGER, p1 INTEGER, q0 INTEGER, q1 INTEGER, eligible INTEGER);",
        )
        started = perf_counter()
        log_memory_phase("finalization", "spooling exact family support")
        connection.executemany(
            "INSERT INTO support VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
            _exact_support(refinements, edge_runs, piece_ids, block_aware),
        )
        del piece_ids
        log_memory_phase("finalization", f"spooled {connection.total_changes:,} exact support rows", started=started)
        started = perf_counter()
        connection.execute("CREATE INDEX eligible_by_parent ON support (parent, p0, p1, child) WHERE eligible")
        log_memory_phase("finalization", "indexed family support", started=started)
        started = perf_counter()
        components = _components(pieces, _fine_links(connection, piece_keys, disconnected, block_aware))
        log_memory_phase("finalization", "resolved fine family connectivity", started=started)
        if block_aware:
            started = perf_counter()
            coarse_ids, coarse_writers, coarse_links = _coarse_tables(
                coarse_refinements, pieces, origins, piece_keys, connection, disconnected, depths, root, min_length,
            )
            support_fields += ("parent_coarse_block_id", "child_coarse_block_id", "coarse_family_link")
            log_memory_phase("finalization", "resolved coarse family connectivity", started=started)
        connection.commit()
    started = perf_counter()
    for component in components:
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
    log_memory_phase("finalization", "assembled family and piece tables", started=started)

    def missing_rows():
        for (parent, child), runs in sorted(edges.items()):
            by_block = defaultdict(list)
            for run in runs:
                by_block[run.child_block_id].append((run.child_start, run.child_end))
            absent = set()
            for side in ("left", "right"):
                table = inputs[parent].get(f"{side}_unmapped_edge_evidence.tsv")
                if table is not None:
                    for row in _rows(table):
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
        "edge_support.tsv": lambda p: _table(
            p, support_fields, _support_rows(database, edge_runs, piece_keys, disconnected, coarse_links),
        ),
        "unresolved.tsv": lambda p: _table(p, _EDGE_FIELDS, (
            dict(zip(_EDGE_FIELDS, _edge_values(run), strict=True))
            for runs in edge_runs for run in runs if not accepted_mapping(run)
        )),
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
