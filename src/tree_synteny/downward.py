"""Split-only root-to-leaf refinement using immutable, stored direct-edge runs."""

from __future__ import annotations

import json
import os
import shutil
import sqlite3
from array import array
from bisect import bisect_right
from collections import defaultdict, deque
from contextlib import closing
from dataclasses import asdict, dataclass, replace
from functools import partial
from heapq import heappop, heappush
from itertools import islice, pairwise
from pathlib import Path
from statistics import mean, median
from tempfile import TemporaryDirectory
from textwrap import indent
from time import perf_counter

from .checkpoints import (
    CheckpointError,
    CheckpointTable,
    checkpoint_table,
    read_checkpoint_manifest,
)
from .exact_evidence import SUPPORT_FORMAT
from .finalization_edges import edge_accepted, edge_ambiguous_barrier, pack_edge
from .finalization_stages import phase_tables, stage_root
from .io import (
    iter_edge_mapping_runs,
    iter_leaf_occurrences,
    iter_node_blocks,
    iter_node_occurrences,
    read_projection_issues,
    write_edge_mapping_runs,
    write_leaf_occurrences,
    write_node_blocks,
    write_node_occurrences,
    write_node_statistics,
)
from .local_evidence import LocalEvidence, apply_placement_conflicts
from .projection import RefinedPieces, index_issues
from .refined_lineage import RefinedLineage
from .tree import incoming_edges
from .utils import WrittenDigest, hashed_text_writer, log_memory_phase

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


def _ordered_blocks(blocks):
    return sorted(blocks, key=lambda block: (block.chrom, block.start, block.end, block.block_id))


def refine_blocks(blocks, cuts, ambiguous_cuts=(), *, local_evidence=None):
    """Refine each original interval independently; validate its exact partition."""
    pieces, lineage = _refine_ordered(_ordered_blocks(blocks), cuts, ambiguous_cuts,
                                      local_evidence=local_evidence)
    return pieces, list(lineage)


def _refine_ordered(blocks, cuts, ambiguous_cuts=(), *, local_evidence=None):
    output = []
    offsets = array("Q", [0])
    ambiguous_cuts = set(ambiguous_cuts)
    ambiguities = bytearray() if ambiguous_cuts else None
    for block in blocks:
        points = sorted(
            {block.start, block.end}
            | {point for point in cuts.get(block.block_id, ()) if block.start < point < block.end}
        )
        pieces = []
        for start, end in pairwise(points):
            block_id = (
                block.block_id if len(points) == 2 else f"{block.block_id}.down.{start}-{end}"
            )
            ambiguous = ambiguities is not None and (
                (block.block_id, start) in ambiguous_cuts or (block.block_id, end) in ambiguous_cuts
            )
            classification, status = block.classification, block.mapping_status
            if local_evidence is not None:
                classification, status = local_evidence.summarize(block, start, end)
            if ambiguous:
                status = "ambiguous"
            if len(points) == 2 and (classification, status) == (block.classification, block.mapping_status):
                piece = block
            else:
                piece = replace(block, block_id=block_id, start=start, end=end,
                                classification=classification, mapping_status=status)
            pieces.append(piece)
            if ambiguities is not None:
                ambiguities.append(ambiguous)
        if (
            not pieces
            or pieces[0].start != block.start
            or pieces[-1].end != block.end
            or any(a.end != b.start for a, b in pairwise(pieces))
            or sum(p.end - p.start for p in pieces) != block.end - block.start
        ):
            raise ValueError(f"downward interval conservation failed: {block.block_id}")
        output.extend(pieces)
        offsets.append(len(output))
    if len({b.block_id for b in output}) != len(output):
        raise ValueError("downward block ID collision")
    pieces = tuple(output)
    return pieces, RefinedLineage(blocks, pieces, offsets, ambiguities)


def _split_node_occurrences(rows, index):
    for row in rows:
        for piece in index.overlaps(row.block_id, row.node_chrom, row.node_start, row.node_end):
            start, end = max(row.node_start, piece.start), min(row.node_end, piece.end)
            yield replace(
                row,
                block_id=piece.block_id,
                node_start=start,
                node_end=end,
                status="ambiguous" if piece.mapping_status == "ambiguous" else row.status,
            )


def _split_leaf_occurrences(rows, index):
    for row in rows:
        for piece in index.overlaps(row.block_id, row.node_chrom, row.node_start, row.node_end):
            start, end = max(row.node_start, piece.start), min(row.node_end, piece.end)
            if row.strand == "+":
                a, b = row.start + start - row.node_start, row.start + end - row.node_start
            else:
                a, b = row.end - (end - row.node_start), row.end - (start - row.node_start)
            yield replace(
                row,
                block_id=piece.block_id,
                node_start=start,
                node_end=end,
                start=a,
                end=b,
                status="ambiguous" if piece.mapping_status == "ambiguous" else row.status,
            )


def _iter_clipped_runs(runs, pieces, lineage):
    index = RefinedPieces(pieces, lineage)
    for run in runs:
        for piece in index.overlaps(run.child_block_id, run.child_chrom, run.child_start, run.child_end):
            start, end = max(run.child_start, piece.start), min(run.child_end, piece.end)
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
            yield replace(
                run,
                child_block_id=piece.block_id,
                source_block_id=run.source_block_id or run.child_block_id,
                child_start=start,
                child_end=end,
                parent_start=a,
                parent_end=b,
            )


def _clip_runs(runs, pieces, lineage):
    return tuple(_iter_clipped_runs(runs, pieces, lineage))


def _project_events(parent, child, runs, boundaries, local_evidence, cuts=None, ambiguous_cuts=None,
                    *, details=True):
    """Yield provenance in coordinate order using only the active overlapping runs."""
    blocks = {block.block_id: block for block in child.blocks}
    by_chrom = defaultdict(list)
    for run in runs:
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
        by_chrom[run.parent_chrom].append(run)

    last_chrom = None
    for (chrom, point), origins in boundaries:
        if chrom != last_chrom:
            last_chrom = chrom
            ordered = by_chrom.pop(chrom, [])
            ordered.sort(key=lambda row: row.parent_start)
            next_run = 0
            active = {}
            ends = []
        while next_run < len(ordered) and ordered[next_run].parent_start <= point:
            run = ordered[next_run]
            if run.parent_end >= point:
                active[next_run] = run
                heappush(ends, (run.parent_end, next_run))
            next_run += 1
        while ends and ends[0][0] < point:
            _, expired = heappop(ends)
            del active[expired]
        rows = [
            (run, run.child_start + point - run.parent_start if run.strand == "+"
             else run.child_end - (point - run.parent_start))
            for run in active.values()
        ]
        if not details:
            # Summary counts depend on the outcome and ambiguity, not the
            # number or identities of origins supporting that outcome.
            origins = [{"ambiguous": flag} for flag in sorted({origin["ambiguous"] for origin in origins})]
        # Known copies are independent. Multiple projections within one unresolved
        # occurrence/copy retain every coordinate, never a selected representative.
        if local_evidence is None:
            alternatives = defaultdict(set)
            for run, coordinate in rows:
                alternatives[(run.child_block_id, run.child_occurrence_id, run.copy_id)].add(
                    (run.child_chrom, coordinate)
                )
        if not rows:
            if not details:
                if origins:
                    yield {"parent_chrom": chrom, "parent_coordinate": point, "child_coordinate": None}
                continue
            for origin in origins:
                yield {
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
        for run, coordinate in rows:
            block = blocks[run.child_block_id]
            classification, status = block.classification, block.mapping_status
            if local_evidence is not None:
                base = min(coordinate, run.child_end - 1)
                classification, status = local_evidence.summarize(block, base, base + 1)
            uncertain = (
                status in {"ambiguous", "unaligned"}
                or classification in {"ambiguous", "complex"}
                or not edge_accepted(run)
                or edge_ambiguous_barrier(run)
                or (local_evidence is None
                    and len(alternatives[(run.child_block_id, run.child_occurrence_id, run.copy_id)]) > 1)
            )
            for origin in origins:
                ambiguous = uncertain or origin["ambiguous"]
                event = {
                    "ambiguous": ambiguous,
                    "child_block_id": block.block_id,
                    "child_coordinate": coordinate,
                    "outcome": ("unresolved" if ambiguous else "already_present"
                                    if coordinate in (block.start, block.end) else "projected"),
                }
                if details:
                    event = {
                        **origin,
                        **event,
                        "parent_node": parent.node_id,
                        "parent_chrom": chrom,
                        "parent_coordinate": point,
                        "child_node": child.node_id,
                        "child_chrom": run.child_chrom,
                        "orientation": run.strand,
                        "mapping_run": asdict(run),
                    }
                yield event
                if ambiguous and ambiguous_cuts is not None:
                    ambiguous_cuts.add((block.block_id, coordinate))
            if (
                cuts is not None
                and not uncertain
                and any(not origin["ambiguous"] for origin in origins)
                and block.start < coordinate < block.end
            ):
                cuts[block.block_id].add(coordinate)



def _project(parent, child, runs, boundaries, *, local_evidence=None):
    cuts, ambiguous_cuts = defaultdict(set), set()
    events = _project_events(
        parent, child, runs, sorted(boundaries.items()), local_evidence, cuts, ambiguous_cuts,
    )
    # Preserve deterministic ordering and collapse duplicate evidence.
    return [json.loads(key) for key in sorted({_key(event) for event in events})], cuts, ambiguous_cuts


def _boundary_origins(parent, pieces, origins):
    points = {(b.chrom, point) for b in pieces for point in (b.start, b.end)}
    compact_origin = ({"ambiguous": False},)
    for chrom, point in sorted(points):
        if origins is None:
            # Every piece boundary was reached by closure. Its seed identities
            # do not affect the compact projection summary.
            yield (chrom, point), compact_origin
            continue
        yield (chrom, point), [
            {"origin_node": node, "origin_block": block, "origin_chrom": source_chrom,
             "origin_coordinate": coordinate, "ambiguous": False}
            for node, block, source_chrom, coordinate in sorted(origins[(parent, chrom), point])
        ]


def _breakpoint_statistics(events):
    requests, unprojectable = {}, set()
    for event in events:
        if event["child_coordinate"] is None:
            unprojectable.add((event["parent_chrom"], event["parent_coordinate"]))
        else:
            request = event["child_block_id"], event["child_coordinate"]
            flags = (1 if event["outcome"] == "projected" else
                     2 if event["outcome"] == "already_present" else 0)
            requests[request] = requests.get(request, 0) | flags | (4 if event["ambiguous"] else 0)
    return {
        "projected_breakpoints": sum(bool(flags & 1) for flags in requests.values()),
        "already_present_breakpoints": sum(bool(flags & 2) for flags in requests.values()),
        "ambiguous_breakpoints": sum(bool(flags & 4) for flags in requests.values()),
        "unprojectable_breakpoints": len(unprojectable),
        "distinct_projected_requests": len(requests),
    }


def _write_breakpoint_audit(path, events):
    """Write the sorted, deduplicated JSON array and count distinct requests."""
    database = path.with_suffix(".sqlite")
    with closing(sqlite3.connect(database)) as connection:
        connection.execute("PRAGMA journal_mode = OFF")
        connection.execute("PRAGMA synchronous = OFF")
        connection.execute("PRAGMA cache_size = -32768")
        connection.execute("CREATE TABLE events (key TEXT PRIMARY KEY) WITHOUT ROWID")
        connection.executemany("INSERT OR IGNORE INTO events VALUES (?)", ((_key(e),) for e in events))
        def write_events():
            with path.open("w", encoding="utf-8") as stream:
                separator = "["
                for key, in connection.execute("SELECT key FROM events ORDER BY key"):
                    event = json.loads(key)
                    stream.write(separator + "\n" + indent(json.dumps(event, sort_keys=True, indent=2), "  "))
                    separator = ","
                    yield event
                stream.write("[]\n" if separator == "[" else "\n]\n")

        counts = _breakpoint_statistics(write_events())
    database.unlink()
    return counts


def _statistics(package, pieces, cuts, breakpoint_counts):
    lengths = sorted(block.end - block.start for block in pieces)
    before = sum(b.end - b.start for b in package.blocks)
    after = sum(lengths)
    return {
        "node": package.node_id,
        "blocks_before": len(package.blocks),
        "blocks_after": len(pieces),
        "newly_introduced_breakpoints": sum(len(points) for points in cuts.values()),
        **breakpoint_counts,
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


class _BoundaryLinks:
    """Point queries over closed mapping endpoints, stored in parallel arrays."""

    __slots__ = ("ends", "max_ends", "starts", "target_ids", "target_starts")

    def __init__(self):
        self.starts = array("Q")
        self.ends = array("Q")
        self.target_starts = array("Q")
        self.target_ids = array("q")

    def append(self, start, end, target_start, target_id):
        if isinstance(self.starts, array) and max(end, target_start) >= 2**64:
            # Supplied mappings can use Python integers beyond HAL's coordinate range.
            self.starts = list(self.starts)
            self.ends = list(self.ends)
            self.target_starts = list(self.target_starts)
        self.starts.append(start)
        self.ends.append(end)
        self.target_starts.append(target_start)
        self.target_ids.append(target_id)

    def build(self):
        order = sorted(range(len(self.starts)), key=self.starts.__getitem__)

        def reorder(column, indices):
            values = (column[index] for index in indices)
            return array(column.typecode, values) if isinstance(column, array) else list(values)

        self.starts = reorder(self.starts, order)
        self.ends = reorder(self.ends, order)
        self.target_starts = reorder(self.target_starts, order)
        self.target_ids = reorder(self.target_ids, order)
        del order
        self.max_ends = self.ends[:]

        def subtree_max(first, stop):
            mid = (first + stop) // 2
            high = self.ends[mid]
            if first < mid:
                high = max(high, subtree_max(first, mid))
            if mid + 1 < stop:
                high = max(high, subtree_max(mid + 1, stop))
            self.max_ends[mid] = high
            return high

        if self.ends:
            subtree_max(0, len(self.ends))

    def images(self, point):
        # Starts are sorted. Each subtree also stores its maximum endpoint
        # so even a long, overlapping interval cannot force a linear scan.
        last = bisect_right(self.starts, point)
        pending = [(0, len(self.starts))] if last else []
        while pending:
            first, stop = pending.pop()
            mid = (first + stop) // 2
            if self.max_ends[mid] < point:
                continue
            if mid < last:
                end = self.ends[mid]
                if point <= end:
                    code = self.target_ids[mid]
                    offset = point - self.starts[mid] if code > 0 else end - point
                    yield abs(code) - 1, self.target_starts[mid] + offset
                if mid + 1 < min(stop, last):
                    pending.append((mid + 1, stop))
            if first < mid:
                pending.append((first, mid))


def _boundary_indexes(packages, edges):
    from .extract import _IntervalIndex

    started = perf_counter()
    _memory_log("indexing boundary blocks")
    blocks = defaultdict(list)
    for node, package in packages.items():
        for block in package.blocks:
            blocks[node, block.chrom].append(_BoundaryInterval(block.start, block.end + 1, block.block_id))
    block_idx = {key: _IntervalIndex(blocks.pop(key)) for key in tuple(blocks)}
    _memory_log("indexed boundary blocks", started=started)

    started = perf_counter()
    _memory_log("indexing accepted boundary mappings")
    links = []
    sequence_keys = []
    sequence_ids = {}

    def sequence_id(key):
        index = sequence_ids.get(key)
        if index is None:
            index = sequence_ids[key] = len(sequence_keys)
            sequence_keys.append(key)
            links.append(_BoundaryLinks())
        return index

    for source, lo, hi, target, start, strand in _accepted_boundary_mappings(edges):
        source_id, target_id = sequence_id(source), sequence_id(target)
        links[source_id].append(lo, hi, start, strand * (target_id + 1))
    for index in links:
        index.build()
    _memory_log("indexed accepted boundary mappings", started=started)
    return block_idx, (dict(zip(sequence_keys, links, strict=True)), sequence_keys)


def _accepted_boundary_mappings(edges):
    for runs in edges.values():
        for run in runs:
            if not edge_accepted(run):
                continue
            child, parent = (run.child_node, run.child_chrom), (run.parent_node, run.parent_chrom)
            strand = 1 if run.strand == "+" else -1
            yield child, run.child_start, run.child_end, parent, run.parent_start, strand
            yield parent, run.parent_start, run.parent_end, child, run.child_start, strand


def _boundary_images(link_idx, key, point):
    links, sequence_keys = link_idx
    index = links.get(key)
    if index is not None:
        for target, image in index.images(point):
            yield sequence_keys[target], image


def _boundary_seeds(packages, eligibility_cuts, *, structural):
    for node, package in packages.items():
        if structural:
            for block in package.blocks:
                yield (node, block.chrom), block.block_id, block.start
                yield (node, block.chrom), block.block_id, block.end
        else:
            for block_id, chrom, point in eligibility_cuts.get(node, ()):
                yield (node, chrom), block_id, point


def _interior_cuts(block_idx, points):
    for key, positions in points.items():
        for point in positions:
            for item in block_idx[key].query(point, point + 1):
                if item.start < point < item.end - 1:
                    yield key, item.block_id, point


def close_boundary_partitions(packages, edges, *, with_origins=False, eligibility_cuts=None):
    """Propagate cuts in both directions and retain their identities for detailed audits."""
    block_idx, link_idx = _boundary_indexes(packages, edges)
    started = perf_counter()
    _memory_log("propagating detailed boundary origins")
    points, origins = defaultdict(set), defaultdict(set)
    for structural in (True, False):
        for (node, chrom), block_id, point in _boundary_seeds(packages, eligibility_cuts or {}, structural=structural):
            points[node, chrom].add(point)
            origins[(node, chrom), point].add((node, block_id, chrom, point))
    pending = deque((key, point, origin) for (key, point), seed_origins in sorted(origins.items())
                    for origin in sorted(seed_origins))
    while pending:
        key, point, origin = pending.popleft()
        for target, image in _boundary_images(link_idx, key, point):
            if (target in block_idx and origin not in origins.get((target, image), ())
                    and block_idx[target].query(image, image + 1)):
                points[target].add(image)
                origins[target, image].add(origin)
                pending.append((target, image, origin))

    cuts = {node: defaultdict(set) for node in packages}
    for (node, _), block_id, point in _interior_cuts(block_idx, points):
        cuts[node][block_id].add(point)
    _memory_log("propagated detailed boundary origins", started=started)
    return (cuts, origins) if with_origins else cuts


def _close_compact_boundary_partitions(packages, edges, eligibility_cuts):
    """Track one mark per reached coordinate; structural reach takes precedence."""
    block_idx, link_idx = _boundary_indexes(packages, edges)
    reached = defaultdict(dict)
    pending = []
    # Close structural cuts first. Any route through an already reached
    # structural coordinate has also reached all its images downstream.
    for structural in (True, False):
        label = "structural" if structural else "eligibility"
        started = perf_counter()
        _memory_log(f"propagating compact {label} boundaries")
        for key, _, point in _boundary_seeds(packages, eligibility_cuts, structural=structural):
            if point in reached[key]:
                continue
            reached[key][point] = structural
            pending.append((key, point))
            while pending:
                current, coordinate = pending.pop()
                for target, image in _boundary_images(link_idx, current, coordinate):
                    target_index = block_idx.get(target)
                    if (target_index is not None and image not in reached[target]
                            and target_index.query(image, image + 1)):
                        reached[target][image] = structural
                        pending.append((target, image))
        count = sum(len(positions) for positions in reached.values())
        _memory_log(f"propagated compact {label} boundaries ({count:,} coordinates reached)", started=started)
    del link_idx
    _memory_log("materializing compact boundary cuts")
    cuts = {node: defaultdict(set) for node in packages}
    structural_cuts = {node: defaultdict(set) for node in packages}
    for key, block_id, point in _interior_cuts(block_idx, reached):
        cuts[key[0]][block_id].add(point)
        if reached[key][point]:
            structural_cuts[key[0]][block_id].add(point)
    return cuts, structural_cuts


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


def _occurrence_writers(prefix, tables, pieces, lineage):
    def write_nodes(path):
        index = RefinedPieces(pieces, lineage)
        rows = iter_node_occurrences(tables["node_occurrences.tsv"])
        return write_node_occurrences(path, _split_node_occurrences(rows, index), checksum=True)

    def write_leaves(path):
        index = RefinedPieces(pieces, lineage)
        rows = iter_leaf_occurrences(tables["leaf_occurrences.tsv"])
        return write_leaf_occurrences(path, _split_leaf_occurrences(rows, index), checksum=True)

    return {prefix + "node_occurrences.tsv": write_nodes,
            prefix + "leaf_occurrences.tsv": write_leaves}


def _write_json(path, value):
    with hashed_text_writer(path) as (stream, digest):
        json.dump(value, stream, sort_keys=True, indent=2)
        stream.write("\n")
    return WrittenDigest(digest.hexdigest())


def _write_lineage(path, lineage):
    """Stream bounded batches with the existing canonical JSON whitespace."""
    with hashed_text_writer(path) as (stream, digest):
        rows = iter(lineage)
        separator = "[\n"
        while batch := list(islice(rows, 4096)):
            encoded = json.dumps(batch, sort_keys=True, indent=2)
            stream.write(separator + encoded[2:-2])
            separator = ",\n"
        stream.write("[]\n" if separator == "[\n" else "\n]\n")
    return WrittenDigest(digest.hexdigest())


def _memory_log(phase, *, started=None):
    log_memory_phase("finalization", phase, started=started)


@dataclass(frozen=True, slots=True)
class _StoredEdgeRuns:
    """Replay the same immutable edge evidence without retaining provenance in RAM."""

    runs_path: Path | CheckpointTable
    issues_path: Path | CheckpointTable

    def __iter__(self):
        issues = index_issues(read_projection_issues(self.issues_path))
        yield from apply_placement_conflicts(iter_edge_mapping_runs(self.runs_path), issues)


def _input_tables(plan, directories, manifests, block_aware):
    internal = {step.node_id: step.child_ids for step in plan.steps}
    inputs = {}
    for node, directory in directories.items():
        required = ["blocks.tsv", "node_occurrences.tsv", "leaf_occurrences.tsv"]
        optional = []
        if node in internal:
            for side, _ in incoming_edges(internal[node]):
                required.append(f"{side}_edge_runs.tsv")
                optional.append(f"{side}_unmapped_edge_evidence.tsv")
            if block_aware:
                required.append("projection_issues.tsv")
        if block_aware:
            optional.append("local_evidence.tsv")
        inputs[node] = {name: checkpoint_table(directory, manifests[node], name) for name in required}
        for name in optional:
            if (table := checkpoint_table(directory, manifests[node], name, required=False)) is not None:
                inputs[node][name] = table
    return inputs


def _edge_sources(plan, inputs, scratch, block_aware, *, packed=None):
    from .block_inputs import normalize_edge_runs
    from .runner import _link_or_copy

    edges = {}
    for ordinal, step in enumerate(plan.steps):
        tables = inputs[step.node_id]
        if block_aware:
            directory = scratch / f"edge-{ordinal}"
            directory.mkdir()
            issues = tables["projection_issues.tsv"]
            snapshot = directory / issues.path.name
            _link_or_copy(issues.path, snapshot)
            issues = replace(issues, path=snapshot)
        for side, child in incoming_edges(step.child_ids):
            table = tables[f"{side}_edge_runs.tsv"]
            if block_aware:
                # Checkpoints may be replaced atomically. Hold an immutable
                # snapshot so every pass sees the same run ordinals.
                snapshot = directory / table.path.name
                _link_or_copy(table.path, snapshot)
                runs = _StoredEdgeRuns(replace(table, path=snapshot), issues)
                if packed is not None:
                    runs = pack_edge(packed, f"edge-{ordinal}-{side}", step.node_id, child, runs)
            else:
                runs = normalize_edge_runs(iter_edge_mapping_runs(table))
            edges[step.node_id, child] = runs
            _memory_log(f"prepared edge {child} → {step.node_id}")
    return edges


@dataclass(frozen=True, slots=True)
class _SavedCuts:
    tables: dict[str, CheckpointTable]
    structural: bool

    def __getitem__(self, node):
        cuts = defaultdict(set)
        with self.tables[node].open_text() as stream:
            for line in stream:
                block, coordinate, marked = line.rstrip("\n").split("\t")
                if not self.structural or marked == "1":
                    cuts[block].add(int(coordinate))
        return cuts


def _compact_cuts(packages, edges, seeds, scratch, phases):
    disk = os.environ.get("TREE_SYNTENY_BOUNDARY_BACKEND") == "sqlite"
    if disk:
        from .boundary_store import close_disk_boundaries

        close = partial(
            close_disk_boundaries, packages, _accepted_boundary_mappings(edges),
            partial(_boundary_seeds, packages, seeds), scratch,
        )
    else:
        close = partial(_close_compact_boundary_partitions, packages, edges, seeds)
    result = None

    def write(path, node):
        nonlocal result
        if result is None:
            result = close()
        cuts, structural = result
        with hashed_text_writer(path) as (stream, digest):
            structural_cuts = structural[node]
            for block, points in cuts[node].items():
                retained = structural_cuts.get(block, ())
                for point in sorted(points):
                    stream.write(f"{block}\t{point}\t{int(point in retained)}\n")
        return WrittenDigest(digest.hexdigest())

    names = {node: f"cuts-{index}.tsv" for index, node in enumerate(packages)}
    tables = phase_tables(phases, "boundary-cuts", {name: partial(write, node=node) for node, name in names.items()})
    if result is not None and not disk:
        return result
    by_node = {node: tables[name] for node, name in names.items()}
    return _SavedCuts(by_node, False), _SavedCuts(by_node, True)


def _summarize_breakpoints(packages, refinements, edges, evidence, cut_origins, root, scratch, *, compact):
    counts = {}
    for (parent, child), runs in edges.items():
        phase = "summarizing breakpoints" if compact else "writing breakpoint audit"
        _memory_log(f"{phase} for {child}")
        boundaries = _boundary_origins(parent, refinements[parent][0], cut_origins)
        events = _project_events(packages[parent], packages[child], runs, boundaries, evidence.get(child),
                                 details=not compact)
        counts[child] = (_breakpoint_statistics(events) if compact
                         else _write_breakpoint_audit(scratch / f"{child}.json", events))
    counts[root] = (_breakpoint_statistics(()) if compact
                    else _write_breakpoint_audit(scratch / f"{root}.json", ()))
    return counts


def refine_tree(*, tree_path, node_map_path, output_dir, resume=False, compact_output=False, allow_polytomy=False):
    """Read upward checkpoints; atomically write an independent downward tree.

    Repeated execution always starts from immutable upward inputs, making both
    recomputation and validated resume byte-identical. No HAL tools are called.
    """
    from .workflow import _lock

    output = Path(output_dir)
    with _lock(output / ".locks" / "downward.lock"):
        return _refine_tree(tree_path, node_map_path, output, resume, compact_output, allow_polytomy)


def _refine_tree(tree_path, node_map_path, output, resume, compact_output, allow_polytomy):
    from .runner import (
        CHECKPOINT_SCHEMA_VERSION,
        NodePackage,
        _validate_output_checksums,
        _write_checkpoint_files,
    )
    from .tree import build_traversal_plan

    plan = build_traversal_plan(tree_path, node_map_path, allow_polytomy=allow_polytomy)
    _memory_log("loading upward checkpoint manifests")
    directories = {node: output / "nodes" / node for node in plan.node_to_hal}
    manifests, input_checksums = {}, {}
    for node, path in sorted(directories.items()):
        manifests[node], input_checksums[node] = read_checkpoint_manifest(path)
    for manifest in manifests.values():
        if manifest.get("schema_version") != CHECKPOINT_SCHEMA_VERSION:
            raise CheckpointError("stale upward checkpoint schema for downward refinement")
        identity = manifest.get("run_identity", {})
        if identity.get("downward") != downward_identity():
            raise CheckpointError(
                "stale upward policy: downward refinement requires local eligibility closure"
            )
        if (
            identity.get("tree_sha256") != plan.tree_sha256
            or identity.get("node_map_sha256") != plan.node_map_sha256
        ):
            raise CheckpointError("stale downward tree/node-map identity")
    common_identity = manifests[plan.root.node_id]["run_identity"]
    for manifest in manifests.values():
        if manifest["run_identity"] != common_identity:
            raise CheckpointError("stale mixed upward run identities")
    for step in plan.steps:
        expected = {child: input_checksums[child] for child in step.child_ids}
        if manifests[step.node_id].get("input_checkpoint_checksums") != expected:
            raise CheckpointError("stale upward child checkpoint identity")
    identity = {
        **downward_identity(),
        "tree_sha256": plan.tree_sha256,
        "node_map_sha256": plan.node_map_sha256,
        "upward_manifests": input_checksums,
    }
    if compact_output:
        identity["output_mode"] = "compact"
    block_aware = common_identity.get("reconciliation_policy") == "block-aware"
    compact_evidence = compact_output and block_aware
    inputs = _input_tables(plan, directories, manifests, block_aware)
    final = output / "downward"
    # On resume, validate the inputs to the saved calculation without parsing
    # their rows. Completed downward artifacts still receive a full check.
    if resume and (final / "COMPLETE").exists():
        manifest = json.loads((final / "manifest.json").read_text())
        if (
            manifest.get("schema_version") != DOWNWARD_SCHEMA_VERSION
            or manifest.get("kind") != "downward"
            or manifest.get("identity") != identity
        ):
            raise CheckpointError("stale downward checkpoint identity")
        for tables in inputs.values():
            for table in tables.values():
                table.verify()
        _validate_output_checksums(final, manifest)
        return json.loads((final / "statistics.json").read_text())
    from .families import family_writers

    _memory_log("loading checked upward block tables")
    packages = {
        node: NodePackage(node, genome, directories[node],
                          tuple(iter_node_blocks(inputs[node]["blocks.tsv"])), (), (), manifests[node])
        for node, genome in plan.node_to_hal.items()
    }
    _memory_log("loaded upward checkpoint blocks")
    evidence = {}
    if block_aware:
        for node, tables in inputs.items():
            table = tables.get("local_evidence.tsv")
            evidence[node] = LocalEvidence(iter_node_blocks(table) if table is not None else ())
    _memory_log("indexed local evidence")
    persistent = stage_root(output, identity, inputs) if compact_evidence and resume else None
    if persistent is not None:
        persistent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".downward-events-", dir=persistent or output) as temporary:
        scratch = Path(temporary)
        phases = (persistent or scratch) if compact_evidence else None
        edges = _edge_sources(plan, inputs, scratch, block_aware, packed=phases)
        seeds = {node: local.eligibility_cuts(packages[node].blocks) for node, local in evidence.items()}
        _memory_log("starting boundary closure")
        cut_origins = structural = None
        if phases is not None:
            cuts, structural = _compact_cuts(packages, edges, seeds, scratch, phases)
        elif compact_output and os.environ.get("TREE_SYNTENY_BOUNDARY_BACKEND") == "sqlite":
            from .boundary_store import close_disk_boundaries

            cuts, structural = close_disk_boundaries(
                packages, _accepted_boundary_mappings(edges), partial(_boundary_seeds, packages, seeds), scratch,
            )
        elif compact_output:
            cuts, structural = _close_compact_boundary_partitions(packages, edges, seeds)
        else:
            cuts, cut_origins = close_boundary_partitions(packages, edges, with_origins=True, eligibility_cuts=seeds)
            if block_aware:
                structural = _structural_cuts(packages, cuts, cut_origins)
        _memory_log("closed boundary partitions")
        del seeds
        refinements = {}
        coarse_refinements = {} if block_aware else None
        for node, package in packages.items():
            blocks = _ordered_blocks(package.blocks)
            refinements[node] = _refine_ordered(blocks, cuts[node], local_evidence=evidence.get(node))
            if block_aware:
                coarse_refinements[node] = _refine_ordered(blocks, structural[node], local_evidence=evidence[node])
        del structural
        _memory_log("built fine and coarse refinements")
        root = plan.root.node_id
        summarize = partial(_summarize_breakpoints, packages, refinements, edges, evidence,
                            cut_origins, root, scratch, compact=compact_output)
        if phases is None:
            breakpoint_counts = summarize()
        else:
            table = phase_tables(phases, "breakpoint-counts", {
                "counts.json": lambda p, summarize=summarize: _write_json(p, summarize()),
            })
            with table["counts.json"].open_text() as stream:
                breakpoint_counts = json.load(stream)
        del summarize
        del cut_origins, evidence

        node_rows, writers = [], {}
        node_order = [plan.root.node_id]
        by_parent = {step.node_id: step.child_ids for step in plan.steps}
        for node in node_order:
            node_order.extend(by_parent.get(node, ()))
            package = packages[node]
            pieces, lineage = refinements[node]
            stats = _statistics(package, pieces, cuts[node], breakpoint_counts[node])
            if not stats["interval_count_conserved"] or not stats["covered_length_conserved"]:
                raise ValueError("downward conservation failed")
            node_rows.append(stats)
            prefix = f"nodes/{node}/"
            writers[prefix + "blocks.tsv"] = lambda p, rows=pieces: write_node_blocks(p, rows, checksum=True)
            writers.update(_occurrence_writers(prefix, inputs[node], pieces, lineage))
            if not compact_output:
                writers[prefix + "breakpoints.json"] = lambda p, source=scratch / f"{node}.json": source.replace(p)
            writers[prefix + "lineage.json"] = lambda p, rows=lineage: _write_lineage(p, rows)
            writers[prefix + "statistics.json"] = lambda p, value=stats: _write_json(p, value)
            if not compact_evidence:
                for child in by_parent.get(node, ()):
                    child_pieces, child_lineage = refinements[child]
                    writers[f"nodes/{child}/parent_edge_runs.tsv"] = (
                        lambda p, runs=edges[node, child], ps=child_pieces, ls=child_lineage:
                        write_edge_mapping_runs(p, _iter_clipped_runs(runs, ps, ls), checksum=True)
                    )
        del cuts
        minimum = packages[plan.root.node_id].manifest.get("parameters", {}).get("min_block_length", 1)
        family_started = perf_counter()
        _memory_log("building block families")
        writers.update(family_writers(
            packages, refinements, edges, node_order, minimum, scratch=scratch, inputs=inputs,
            coarse_refinements=coarse_refinements, compact_evidence=compact_evidence, phases=phases,
        ))
        del coarse_refinements, refinements, packages
        _memory_log("built block families", started=family_started)
        writers["statistics.json"] = lambda p: _write_json(p, node_rows)
        writers["statistics.tsv"] = lambda p: write_node_statistics(p, node_rows)
        # A crash cannot leave a COMPLETE marker for only part of the refined tree.
        wrapped = {}
        for name, writer in writers.items():

            def write(path, writer=writer):
                path.parent.mkdir(parents=True, exist_ok=True)
                return writer(path)

            wrapped[name] = write

        write_started = perf_counter()
        _memory_log("writing downward checkpoint")
        manifest = {"identity": identity, "kind": "downward", "schema_version": DOWNWARD_SCHEMA_VERSION}
        if compact_evidence:
            manifest["evidence_format"] = SUPPORT_FORMAT
        _write_checkpoint_files(final, wrapped, manifest)
    if persistent is not None:
        shutil.rmtree(persistent, ignore_errors=True)
    _memory_log("published downward checkpoint", started=write_started)
    return node_rows
