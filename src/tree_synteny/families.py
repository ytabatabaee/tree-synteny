"""Deterministic family definitions linked by accepted exact edge evidence."""

from __future__ import annotations

import csv
import json
import os
import shutil
import sqlite3
from array import array
from bisect import bisect_right
from collections import defaultdict, deque
from contextlib import closing, nullcontext
from dataclasses import asdict, replace
from functools import partial
from io import StringIO
from itertools import chain, groupby, islice
from operator import attrgetter, itemgetter
from pathlib import Path
from tempfile import NamedTemporaryFile
from time import perf_counter

from .ancestry import AncestryReader, clip_leaf, finalized_checkpoint, project_leaf_link
from .block_inputs import stable_id
from .checkpoints import checkpoint_table, open_table, read_checkpoint_manifest
from .exact_evidence import SUPPORT_DATABASE, has_index, open_index, save_index
from .extract import _IntervalIndex
from .finalization_edges import edge_accepted
from .finalization_stages import publish_database, tune_sqlite
from .io import iter_node_blocks, write_edge_mapping_runs
from .local_evidence import family_eligible
from .models import EdgeMappingRun, LeafOccurrence, UnmappedEdgeEvidence
from .projection import RefinedPieces, union_intervals
from .reconcile import ReconciledOccurrence
from .utils import (
    WrittenDigest,
    accepted_mapping,
    hashed_text_writer,
    log_memory_phase,
    project_interval,
)

_EDGE_FIELDS = tuple(EdgeMappingRun.__dataclass_fields__)
_edge_values = attrgetter(*_EDGE_FIELDS)
_SUPPORT_FIELDS = ("parent_piece_id", "child_piece_id", "family_link", *_EDGE_FIELDS)
_COARSE_FIELDS = ("parent_coarse_block_id", "child_coarse_block_id", "coarse_family_link")


def _table(path, fields, rows):
    with hashed_text_writer(path) as (stream, digest):
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return WrittenDigest(digest.hexdigest())


def _stage_rows(connection, table, records):
    """Store already formatted rows; only the family ID needs an external sort."""
    buffer = StringIO(newline="")
    writer = csv.writer(buffer, delimiter="\t", lineterminator="\n")

    def formatted():
        for family_id, row in records:
            buffer.seek(0)
            buffer.truncate(0)
            writer.writerow(row)
            yield family_id, buffer.getvalue()

    connection.executemany(f"INSERT INTO {table} VALUES (?, ?)", formatted())


def _write_staged(path, database, table, fields):
    with closing(sqlite3.connect(database)) as connection, hashed_text_writer(path) as (stream, digest):
        csv.writer(stream, delimiter="\t", lineterminator="\n").writerow(fields)
        connection.execute("PRAGMA temp_store = FILE")
        stream.writelines(row for (row,) in connection.execute(
            f"SELECT raw FROM {table} ORDER BY family, rowid",
        ))
    return WrittenDigest(digest.hexdigest())


def _staged_writer(path, staged):
    source, digest = staged
    source.replace(path)
    return digest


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


def _components(keys, links):
    """Yield canonical components with dense numeric membership state."""
    size = len(keys)
    representatives = array("q", range(size))

    def find(item, parents):
        while parents[item] != item:
            parents[item] = parents[parents[item]]
            item = parents[item]
        return item

    for a, b in links:
        x, y = find(a, representatives), find(b, representatives)
        if x != y:
            representatives[max(x, y)] = min(x, y)
    heads = array("q", [-1]) * size
    following = heads[:]
    for item in sorted(range(size), key=keys.__getitem__, reverse=True):
        root = find(item, representatives)
        following[item] = heads[root]
        heads[root] = item
    del representatives
    for item in heads:
        if item < 0:
            continue
        component = []
        while item >= 0:
            component.append(item)
            item = following[item]
        yield component


def _fine_links(connection, disconnected, block_aware):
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
            yield parent, child


def _eligible_coarse_intervals(connection, coarse_by_piece, disconnected):
    for parent, child, p0, p1, q0, q1 in connection.execute(
        "SELECT parent, child, p0, p1, q0, q1 FROM support NOT INDEXED WHERE eligible",
    ):
        if parent not in disconnected:
            yield coarse_by_piece[parent], coarse_by_piece[child], p0, p1, q0, q1


def _accepted_coarse_links(connection, coarse_keys, coarse_by_piece, disconnected, *, scratch=None):
    # The value for each block and neighbouring node is its sole compatible
    # block, or None if more than one distinct block competes on that edge.
    started = perf_counter()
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
    degree = bytearray(len(coarse_keys))
    for pair in candidates:
        for block in pair:
            if degree[block] < 2:
                degree[block] += 1
    branching = degree.count(2)
    log_memory_phase("finalization", f"found {len(candidates):,} reciprocal coarse candidates; "
                     f"{branching:,} blocks need an interval check", started=started)
    # All ranges for a single neighbour already belong to one graph vertex.
    if not branching:
        return candidates

    def incident_rows():
        for parent, child, p0, p1, q0, q1 in _eligible_coarse_intervals(connection, coarse_by_piece, disconnected):
            if (min(parent, child), max(parent, child)) in candidates:
                if degree[parent] == 2:
                    yield parent, p0, p1, child
                if degree[child] == 2:
                    yield child, q0, q1, parent

    # Distinct ranges suffice for the support-connectivity check. Keeping the
    # sorted ranges on disk avoids two Python incidence records per support row.
    rejected = set()
    with (nullcontext(connection) if scratch is None else closing(sqlite3.connect(scratch))) as incident:
        if scratch is not None:
            incident.executescript("PRAGMA journal_mode=OFF; PRAGMA synchronous=OFF; PRAGMA cache_size=-65536;")
        incident.execute(
            "CREATE TABLE incident (block INTEGER, lo INTEGER, hi INTEGER, neighbour INTEGER, "
            "PRIMARY KEY (block, lo, hi, neighbour)) WITHOUT ROWID",
        )
        started = perf_counter()
        before = incident.total_changes
        incident.executemany("INSERT OR IGNORE INTO incident VALUES (?, ?, ?, ?)", incident_rows())
        log_memory_phase("finalization", f"indexed {incident.total_changes - before:,} coarse incident intervals",
                         started=started)
        rows = incident.execute("SELECT block, lo, hi, neighbour FROM incident ORDER BY block, lo, hi, neighbour")
        for block, group in groupby(rows, itemgetter(0)):
            _, connected = _children_share_support((lo, hi, other) for _, lo, hi, other in group)
            if not connected:
                rejected.add(block)
        if scratch is None:
            incident.execute("DROP TABLE incident")
    if scratch is not None:
        scratch.unlink()
    return {(a, b) for a, b in candidates if a not in rejected and b not in rejected}


def _saved_coarse_links(connection, coarse_keys, coarse_by_piece, disconnected, work, phases):
    checkpoint = phases / "coarse-links.sqlite"
    if checkpoint.is_file():
        log_memory_phase("finalization", "reusing coarse family links checkpoint")
        with open_index(checkpoint) as saved:
            return set(saved.execute("SELECT a, b FROM links"))
    accepted = _accepted_coarse_links(connection, coarse_keys, coarse_by_piece, disconnected,
                                      scratch=work / "coarse-incidence.sqlite")
    with publish_database(checkpoint) as saved:
        saved.execute("CREATE TABLE links (a INTEGER, b INTEGER)")
        saved.executemany("INSERT INTO links VALUES (?, ?)", accepted)
    return accepted


def _coarse_tables(refinements, pieces, origins, piece_keys, connection, disconnected,
                   depths, root, min_length, spool, staging, *, phases=None):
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
    coarse_keys = tuple(blocks)
    coarse_ids = {block: i for i, block in enumerate(coarse_keys)}
    coarse_by_piece = array("Q")
    for key in piece_keys:
        piece = pieces[key]
        origin = key[0], origins[key]["original_block_id"]
        index = bisect_right(starts[origin], piece.start) - 1
        if index < 0:
            raise ValueError(f"fine piece has no coarse block: {piece.block_id}")
        block = by_origin[origin][index]
        if block.chrom != piece.chrom or piece.end > block.end:
            raise ValueError(f"fine piece crosses its coarse partition: {piece.block_id}")
        coarse_by_piece.append(coarse_ids[key[0], block.block_id])
    del starts, by_origin
    if phases is None:
        accepted = _accepted_coarse_links(connection, coarse_keys, coarse_by_piece, disconnected)
    else:
        accepted = _saved_coarse_links(connection, coarse_keys, coarse_by_piece, disconnected, spool.parent, phases)
    family_ids = [""] * len(coarse_keys)
    anchors = bytearray(len(coarse_keys))

    def family_rows():
        for component in _components(coarse_keys, accepted):
            members = [coarse_keys[index] for index in component]
            family = _family_values("coarse-family-", members, blocks, depths, root, min_length)
            family_id, _, _, _, _, _, depth = family
            for index in component:
                family_ids[index] = family_id
                anchors[index] = depths[coarse_keys[index][0]] == depth
            yield family_id, family[:-1]

    _stage_rows(staging, "coarse_families", family_rows())
    family_fields = ("coarse_family_id", "scope", "anchor_nodes", "coarse_blocks", "anchor_span_bp", "passes_minimum_size")
    mask_fields = ("coarse_family_id", "node", "coarse_block_id", "chrom", "start", "end",
                   "classification", "mapping_status")
    block_fields = mask_fields + ("anchor", "original_block_id")
    intervals = defaultdict(list)
    for index, key in enumerate(piece_keys):
        piece = pieces[key]
        if not family_eligible(piece):
            coarse = coarse_keys[coarse_by_piece[index]]
            intervals[coarse, piece.classification, piece.mapping_status].append((piece.start, piece.end))

    def masks():
        for (key, classification, status), spans in sorted(intervals.items()):
            for start, end in union_intervals(spans):
                yield dict(zip(mask_fields, (family_ids[coarse_ids[key]], *key, blocks[key].chrom,
                                             start, end, classification, status), strict=True))

    def block_rows():
        for key in sorted(blocks):
            block, index = blocks[key], coarse_ids[key]
            yield dict(zip(block_fields, (family_ids[index], *key, block.chrom, block.start, block.end,
                                           block.classification, block.mapping_status,
                                           "yes" if anchors[index] else "no", original_ids[key]), strict=True))

    staging_files = {}
    for name, fields, rows in (("coarse_blocks", block_fields, block_rows()),
                               ("uncertainty_masks", mask_fields, masks())):
        path = spool.parent / (name + ".tsv")
        staging_files[name + ".tsv"] = path, _table(path, fields, rows)
    writers = {
        "coarse_families.tsv": lambda p: _write_staged(p, spool, "coarse_families", family_fields),
        **{name: (lambda p, staged=staged: _staged_writer(p, staged))
           for name, staged in staging_files.items()},
    }
    return family_ids, writers, (coarse_keys, coarse_by_piece, accepted)


def _family_values(prefix, members, blocks, depths, root, min_length):
    family_id = stable_id(prefix, [
        (*key, blocks[key].chrom, blocks[key].start, blocks[key].end) for key in members
    ])
    depth = min(depths[node] for node, _ in members)
    anchors = [key for key in members if depths[key[0]] == depth]
    lo_hi = max(blocks[key].end - blocks[key].start for key in anchors)
    nodes = sorted({node for node, _ in anchors})
    return (family_id, "root" if root in nodes else "clade", ",".join(nodes), len(members), lo_hi,
            "yes" if lo_hi >= min_length else "no", depth)


def _parent_support_indexes(blocks):
    by_chrom = defaultdict(list)
    for block in blocks:
        by_chrom[block.chrom].append(block)
    return {chrom: _IntervalIndex(by_chrom.pop(chrom)) for chrom in tuple(by_chrom)}


def _exact_support(refinements, edge_runs, piece_ids, block_aware, profile=None):
    """Yield exact coordinates using only the currently active node indexes."""
    parent_node = child_node = None
    parent_indexes = {}
    for edge_id, runs in enumerate(edge_runs):
        for run_id, run in enumerate(runs):
            if not edge_accepted(run):
                continue
            if run.parent_node != parent_node:
                started = perf_counter()
                parent_node = run.parent_node
                parent_indexes.clear()
                parent_indexes = _parent_support_indexes(refinements.get(parent_node, ((), ()))[0])
                if profile is not None:
                    profile["index"] += perf_counter() - started
            index = parent_indexes.get(run.parent_chrom)
            if index is None:
                continue
            if not run.child_chrom or not run.parent_chrom:
                raise ValueError("expected nonempty exact mapping sequence names")
            if run.child_node != child_node:
                started = perf_counter()
                child_node = run.child_node
                child_index = None
                child_index = RefinedPieces(*refinements[child_node])
                if profile is not None:
                    profile["index"] += perf_counter() - started
            for child in child_index.overlaps(
                run.child_block_id, run.child_chrom, run.child_start, run.child_end,
            ):
                q0, q1 = max(run.child_start, child.start), min(run.child_end, child.end)
                p0, p1 = project_interval(q0, q1, run.child_start, run.child_end, run.parent_start, run.strand)
                parents = index.query(p0, p1)
                if len(parents) > 1:
                    raise ValueError("accepted edge crosses a finalized boundary without a matching cut")
                for parent in parents:
                    lo, hi = max(p0, parent.start), min(p1, parent.end)
                    if (lo, hi) != (p0, p1):
                        q0, q1 = project_interval(lo, hi, p0, p1, q0, run.strand)
                    family_link = parent.classification not in {
                        "duplication_conflict", "orientation_conflict", "order_conflict",
                    }
                    if block_aware:
                        # Both endpoints are finalized pieces with locally
                        # recomputed eligibility and closed exact boundaries.
                        family_link = family_eligible(parent) and family_eligible(child)
                    yield (
                        edge_id, run_id, piece_ids[parent.node, parent.block_id],
                        piece_ids[child.node, child.block_id], lo, hi,
                        q0, q1, family_link, run.strand == "-",
                    )


def _batches(rows, size):
    iterator = iter(rows)
    while batch := list(islice(iterator, size)):
        yield batch


def _spool_exact_support(connection, refinements, edge_runs, piece_ids, block_aware):
    profile = {"index": 0.0} if os.environ.get("TREE_SYNTENY_SUPPORT_PROFILE") else None
    decode = insert = 0.0
    input_rows = 0
    if profile is not None:
        def decoded(runs):
            nonlocal decode, input_rows
            iterator = iter(runs)
            while True:
                before = perf_counter()
                batch = list(islice(iterator, 8192))
                decode += perf_counter() - before
                if not batch:
                    break
                input_rows += len(batch)
                yield from batch

        edge_runs = tuple(decoded(runs) for runs in edge_runs)

    started = perf_counter()
    row_ranges = {}
    output = _exact_support(refinements, edge_runs, piece_ids, block_aware, profile)
    for edge, rows in groupby(output, itemgetter(0)):
        first = connection.total_changes + 1
        for batch in _batches(rows, 16384):
            before = perf_counter()
            connection.executemany("INSERT INTO support VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)", batch)
            insert += perf_counter() - before
        row_ranges[edge] = first, connection.total_changes
        if profile is not None:
            index = profile["index"]
            clip = perf_counter() - started - decode - insert - index
            log_memory_phase("finalization", f"exact-support profile through edge {edge}: "
                             f"{input_rows:,} decoded, {connection.total_changes:,} clipped rows; "
                             f"index {index:.2f}s, decode {decode:.2f}s, clip {clip:.2f}s, insert {insert:.2f}s")
    return row_ranges


def _rows_with_provenance(records, edge_runs, *, verify_source=False):
    # Support was inserted in edge/run order. Decode each source record at
    # most once, even when multiple exact pieces cite the same record.
    current_edge = current_run = -1
    source_rows = iter(())
    provenance = {}
    for edge, run, parent, child, p0, p1, q0, q1, family_link, *coarse in records:
        if edge != current_edge:
            if edge < current_edge:
                raise ValueError("family support is out of edge order")
            if verify_source:
                deque(source_rows, maxlen=0)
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
        row = provenance.copy()
        row.update(
            parent_piece_id=parent, child_piece_id=child,
            family_link="yes" if family_link else "no",
            parent_start=p0, parent_end=p1, child_start=q0, child_end=q1,
        )
        if coarse:
            a, b, linked = coarse
            row.update(parent_coarse_block_id=a, child_coarse_block_id=b,
                       coarse_family_link="yes" if linked else "no")
        yield row
    if verify_source:
        deque(source_rows, maxlen=0)


def _support_rows(database, edge_runs, piece_keys, disconnected, coarse_links):
    def records(connection):
        for edge, run, parent, child, p0, p1, q0, q1, eligible in connection.execute(
            "SELECT edge, run, parent, child, p0, p1, q0, q1, eligible FROM support ORDER BY rowid",
        ):
            family_link = eligible and parent not in disconnected
            row = edge, run, piece_keys[parent][1], piece_keys[child][1], p0, p1, q0, q1, family_link
            if coarse_links is not None:
                coarse_keys, coarse_by_piece, accepted = coarse_links
                a, b = coarse_by_piece[parent], coarse_by_piece[child]
                linked = family_link and (min(a, b), max(a, b)) in accepted
                row += (coarse_keys[a][1], coarse_keys[b][1], linked)
            yield row

    with open_index(database) as connection:
        yield from _rows_with_provenance(records(connection), edge_runs)


def _unresolved_rows(edge_runs):
    for runs in edge_runs:
        for run in runs:
            if not accepted_mapping(run):
                yield dict(zip(_EDGE_FIELDS, _edge_values(run), strict=True))


def _missing_rows(edges, blocks_for, unmapped_for):
    for (parent, child), runs in sorted(edges.items()):
        by_block = defaultdict(list)
        for run in runs:
            by_block[run.child_block_id].append((run.child_start, run.child_end))
        absent = set()
        for table in unmapped_for(parent):
            for row in _rows(table):
                if row["child_node"] == child:
                    absent.add(row["child_block_id"])
                    yield row
        for block in blocks_for(child):
            if block.block_id in absent:
                continue
            pending = block.start
            for lo, hi in sorted([*by_block[block.block_id], (block.end, block.end)]):
                if lo > pending:
                    yield asdict(UnmappedEdgeEvidence(child, parent, block.block_id,
                        block.chrom, pending, lo, "unaligned", "no paired component covers this span",
                        f"{block.block_id}:{pending}-{lo}"))
                pending = max(pending, hi)


def _unmapped_tables(tables):
    return (table for name, table in tables.items() if name.endswith("_unmapped_edge_evidence.tsv"))


def _stage_support(database, refinements, edge_runs, piece_ids, block_aware):
    if database.is_file():
        log_memory_phase("finalization", "reusing exact family support checkpoint")
        return
    with publish_database(database) as connection:
        connection.execute(
            "CREATE TABLE support (edge INTEGER, run INTEGER, parent INTEGER, child INTEGER, "
            "p0 INTEGER, p1 INTEGER, q0 INTEGER, q1 INTEGER, eligible INTEGER, reverse INTEGER)",
        )
        started = perf_counter()
        log_memory_phase("finalization", "spooling exact family support")
        row_ranges = _spool_exact_support(connection, refinements, edge_runs, piece_ids, block_aware)
        log_memory_phase("finalization", f"spooled {connection.total_changes:,} exact support rows", started=started)
        started = perf_counter()
        connection.execute("CREATE INDEX eligible_by_parent ON support (parent, p0, p1, child) WHERE eligible")
        log_memory_phase("finalization", "indexed family support", started=started)
        connection.execute("CREATE TABLE support_ranges (edge INTEGER PRIMARY KEY, first_row INTEGER, last_row INTEGER)")
        connection.executemany("INSERT INTO support_ranges VALUES (?, ?, ?)",
                               ((edge, *bounds) for edge, bounds in row_ranges.items()))


def _read_fine_links(path):
    with open_index(path) as saved:
        yield from saved.execute("SELECT parent, child FROM links ORDER BY rowid")


def _saved_fine_links(connection, phases, block_aware):
    checkpoint = phases / "fine-links.sqlite"
    disconnected = set()
    if not checkpoint.is_file():
        with publish_database(checkpoint) as saved:
            saved.executescript("CREATE TABLE links (parent INTEGER, child INTEGER); "
                                "CREATE TABLE disconnected (parent INTEGER PRIMARY KEY);")
            saved.executemany("INSERT INTO links VALUES (?, ?)", _fine_links(connection, disconnected, block_aware))
            saved.executemany("INSERT INTO disconnected VALUES (?)", ((parent,) for parent in disconnected))
    else:
        log_memory_phase("finalization", "reusing fine family links checkpoint")
        with open_index(checkpoint) as saved:
            disconnected.update(parent for (parent,) in saved.execute("SELECT parent FROM disconnected"))
    return _read_fine_links(checkpoint), disconnected


def _ensure_exact_index(connection, edge_keys, piece_keys, disconnected, coarse_links):
    indexed = connection.execute("SELECT 1 FROM sqlite_master WHERE type='view' AND name='exact_rows'").fetchone()
    if indexed:
        log_memory_phase("finalization", "reusing compact exact support index")
        return
    started = perf_counter()
    ranges = {edge: (first, last) for edge, first, last in connection.execute("SELECT * FROM support_ranges")}
    with connection:
        save_index(connection, edge_keys, ranges, piece_keys, disconnected, coarse_links)
    log_memory_phase("finalization", "indexed compact exact support", started=started)


def family_writers(packages, refinements, edges, node_order, min_length, *, scratch, inputs,
                   coarse_refinements=None, compact_evidence=False, phases=None):
    """Build families with disk-backed support and output rows."""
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
    edge_keys = sorted(edges)
    edge_runs = tuple(edges[key] for key in edge_keys)
    database = (phases or scratch) / "family-support.sqlite"
    spool = scratch / "family-tables.sqlite"
    disconnected = set()
    root = node_order[0]
    coarse_writers = {}
    coarse_links = None
    support_fields = _SUPPORT_FIELDS
    family_fields = ("family_id", "scope", "anchor_nodes", "pieces", "anchor_span_bp", "passes_minimum_size")
    piece_fields = ("family_id", "node", "piece_id", "chrom", "start", "end", "mapping_status",
                    "classification", "original_block_id", "anchor")
    if block_aware:
        piece_fields += ("family_eligible", "coarse_family_id", "coarse_block_id")
    _stage_support(database, refinements, edge_runs, piece_ids, block_aware)
    del piece_ids
    with closing(sqlite3.connect(database)) as connection, closing(sqlite3.connect(spool)) as staging:
        tune_sqlite(connection, durable=phases is not None)
        staging.executescript(
            "PRAGMA journal_mode = OFF; PRAGMA synchronous = OFF; "
            "PRAGMA cache_size = -65536; PRAGMA temp_store = FILE; "
            "CREATE TABLE families (family TEXT, raw TEXT); "
            "CREATE TABLE pieces (family TEXT, raw TEXT); "
            "CREATE TABLE coarse_families (family TEXT, raw TEXT);",
        )
        started = perf_counter()
        # Fine connectivity identifies disconnected evidence used by coarse linking.
        if phases is None:
            links = _fine_links(connection, disconnected, block_aware)
        else:
            links, disconnected = _saved_fine_links(connection, phases, block_aware)
        components = _components(piece_keys, links)
        first = next(components, None)
        log_memory_phase("finalization", "resolved fine family connectivity", started=started)
        if block_aware:
            started = perf_counter()
            coarse_families, coarse_writers, coarse_links = _coarse_tables(
                coarse_refinements, pieces, origins, piece_keys, connection, disconnected, depths, root,
                min_length, spool, staging, phases=phases,
            )
            coarse_keys, coarse_by_piece, _ = coarse_links
            support_fields += _COARSE_FIELDS
            log_memory_phase("finalization", "resolved coarse family connectivity", started=started)
        if compact_evidence:
            _ensure_exact_index(connection, edge_keys, piece_keys, disconnected, coarse_links)
        connection.commit()

        started = perf_counter()
        family_buffer = []
        pending = () if first is None else (first,)

        def piece_rows():
            for component in chain(pending, components):
                members = [piece_keys[index] for index in component]
                family = _family_values("family-", members, pieces, depths, root, min_length)
                family_id, _, _, _, _, _, depth = family
                family_buffer.append((family_id, family[:-1]))
                if len(family_buffer) == 4096:
                    _stage_rows(staging, "families", family_buffer)
                    family_buffer.clear()
                for index in sorted(component, key=lambda i: (
                    rank[piece_keys[i][0]], pieces[piece_keys[i]].chrom, pieces[piece_keys[i]].start, piece_keys[i][1],
                )):
                    key = piece_keys[index]
                    block = pieces[key]
                    row = (family_id, *key, block.chrom, block.start, block.end, block.mapping_status,
                           block.classification, origins[key]["original_block_id"],
                           "yes" if depths[key[0]] == depth else "no")
                    if block_aware:
                        coarse = coarse_by_piece[index]
                        row += ("yes" if family_eligible(block) else "no", coarse_families[coarse], coarse_keys[coarse][1])
                    yield family_id, row

        # Stage both tables a component at a time. The writer streams them in
        # family-ID order while preserving each component's canonical row order.
        for batch in _batches(piece_rows(), 16384):
            _stage_rows(staging, "pieces", batch)
        _stage_rows(staging, "families", family_buffer)
        staging.commit()
        log_memory_phase("finalization", "staged family and piece tables", started=started)

    writers = {
        **coarse_writers,
        "families.tsv": lambda p: _write_staged(p, spool, "families", family_fields),
        "pieces.tsv": lambda p: _write_staged(p, spool, "pieces", piece_fields),
    }
    if compact_evidence:
        from .runner import _link_or_copy

        return {**writers, SUPPORT_DATABASE: partial(_link_or_copy, database)}
    return {
        **writers,
        "edge_support.tsv": lambda p: _table(
            p, support_fields, _support_rows(database, edge_runs, piece_keys, disconnected, coarse_links),
        ),
        "unresolved.tsv": lambda p: _table(p, _EDGE_FIELDS, _unresolved_rows(edge_runs)),
        "unmapped.tsv": lambda p: _table(p, tuple(UnmappedEdgeEvidence.__dataclass_fields__), _missing_rows(
            edges, lambda child: packages[child].blocks, lambda parent: _unmapped_tables(inputs[parent]),
        )),
    }


def _read_indexed_input(root, node, identity):
    directory = root / "nodes" / node
    manifest, digest = read_checkpoint_manifest(directory)
    if digest != identity[node]:
        raise ValueError(f"finalized checkpoint no longer matches upward input {node}")
    return manifest


def _indexed_sources(root, connection, identity):
    from .downward import _StoredEdgeRuns
    from .tree import incoming_edges

    edges = {}
    manifests = {}
    for parent, child in connection.execute("SELECT parent, child FROM edge ORDER BY id"):
        directory = root / "nodes" / parent
        if parent not in manifests:
            manifests[parent] = _read_indexed_input(root, parent, identity)
        manifest = manifests[parent]
        side = {node: label for label, node in incoming_edges(manifest["children"])}[child]
        edges[parent, child] = _StoredEdgeRuns(
            checkpoint_table(directory, manifest, f"{side}_edge_runs.tsv"),
            checkpoint_table(directory, manifest, "projection_issues.tsv"),
        )
    return edges, manifests


def _indexed_support(connection, edges, *, links_only=False):
    filter_sql = " WHERE fine_link" if links_only else ""
    rows = connection.execute(
        "SELECT edge, run, parent_piece, child_piece, p0, p1, q0, q1, fine_link, "
        "parent_coarse, child_coarse, coarse_link FROM exact_rows" + filter_sql + " ORDER BY ordinal",
    )
    yield from _rows_with_provenance(rows, tuple(edges.values()), verify_source=True)


def _finalized_links(root, finalized):
    if has_index(finalized):
        manifest, _ = read_checkpoint_manifest(finalized)
        with open_index(finalized / SUPPORT_DATABASE) as connection:
            edges, _ = _indexed_sources(root, connection, manifest["identity"]["upward_manifests"])
            yield from _indexed_support(connection, edges, links_only=True)
    else:
        yield from (row for row in _rows(finalized / "edge_support.tsv") if row["family_link"] == "yes")


def _export_indexed_evidence(root, finalized, manifest, output, table, child):
    from .downward import _iter_clipped_runs

    identity = manifest["identity"]["upward_manifests"]
    with open_index(finalized / SUPPORT_DATABASE) as connection:
        edges, manifests = _indexed_sources(root, connection, identity)
        if table == "edge-support":
            _table(output, _SUPPORT_FIELDS + _COARSE_FIELDS, _indexed_support(connection, edges))
        elif table == "unresolved":
            _table(output, _EDGE_FIELDS, _unresolved_rows(edges.values()))
        elif table == "unmapped":
            from .tree import incoming_edges

            def blocks_for(node):
                directory = root / "nodes" / node
                upstream = _read_indexed_input(root, node, identity)
                return iter_node_blocks(checkpoint_table(directory, upstream, "blocks.tsv"))

            def unmapped_for(parent):
                for side, _ in incoming_edges(manifests[parent]["children"]):
                    name = f"{side}_unmapped_edge_evidence.tsv"
                    table = checkpoint_table(root / "nodes" / parent, manifests[parent], name, required=False)
                    if table is not None:
                        yield table

            fields = tuple(UnmappedEdgeEvidence.__dataclass_fields__)
            _table(output, fields, _missing_rows(edges, blocks_for, unmapped_for))
        else:
            runs = next((runs for (_, node), runs in edges.items() if node == child), None)
            if runs is None:
                raise ValueError(f"no finalized parent edge for {child}")
            blocks = tuple(iter_node_blocks(checkpoint_table(finalized, manifest, f"nodes/{child}/blocks.tsv")))
            lineage = checkpoint_table(finalized, manifest, f"nodes/{child}/lineage.json")
            with lineage.open_text() as stream:
                write_edge_mapping_runs(output, _iter_clipped_runs(runs, blocks, json.load(stream)))


_EVIDENCE_FILES = {"edge-support": "edge_support.tsv", "unresolved": "unresolved.tsv", "unmapped": "unmapped.tsv"}


def export_finalized_evidence(run_dir, output, table, *, child=None):
    """Materialize one detailed TSV from a finalized checkpoint."""
    root, output = Path(run_dir).resolve(), Path(output).resolve()
    finalized = finalized_checkpoint(root)
    if finalized is None:
        raise ValueError("run has no finalized families. Run refine-downward first.")
    if any(output.is_relative_to(root / name) for name in ("nodes", "projections", "sequences", "downward", "final")):
        raise ValueError("evidence export must be outside immutable checkpoints")
    manifest, _ = read_checkpoint_manifest(finalized)
    if table == "edge-runs":
        if not child or child not in manifest["identity"]["upward_manifests"]:
            raise ValueError("edge-runs export requires a child node in the finalized tree")
        source = finalized / "nodes" / child / "parent_edge_runs.tsv"
    elif table in _EVIDENCE_FILES and child is None:
        source = finalized / _EVIDENCE_FILES[table]
    else:
        raise ValueError("select edge-support, unresolved, unmapped, or edge-runs with a child node")
    output.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=output.parent, prefix=f".{output.name}.", delete=False) as stream:
        temporary = Path(stream.name)
    try:
        if has_index(finalized):
            _export_indexed_evidence(root, finalized, manifest, temporary, table, child)
        else:
            evidence = checkpoint_table(finalized, manifest, str(source.relative_to(finalized)))
            with evidence.open_binary() as stream, temporary.open("wb") as dest:
                shutil.copyfileobj(stream, dest, length=1024 * 1024)
        temporary.replace(output)
    finally:
        temporary.unlink(missing_ok=True)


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
    for run in _finalized_links(root, finalized):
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
