"""Import supplied block groupings and their exact child–parent components."""

from __future__ import annotations

import gzip
import hashlib
import json
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, replace
from itertools import pairwise
from pathlib import Path

from .extract import EdgeExtractionResult, ExtractionError, _IntervalIndex, iter_halsynteny_rows
from .io import iter_edge_mapping_runs
from .models import EdgeMappingRun, UnmappedEdgeEvidence
from .projection import source_occurrence, union_intervals
from .utils import compatible_copies, effective_status, project_interval, sha256_file

_encode_stable_id = json.JSONEncoder(sort_keys=True).encode


def stable_id(prefix, value):
    return prefix + hashlib.sha256(_encode_stable_id(value).encode()).hexdigest()[:24]


def _open(path):
    return gzip.open(path, "rt", encoding="utf-8") if path.suffix == ".gz" else path.open(encoding="utf-8")


@dataclass(frozen=True, slots=True)
class PairedComponent:
    child_chrom: str
    child_start: int
    child_end: int
    parent_chrom: str
    parent_start: int
    parent_end: int
    strand: str

    def __post_init__(self):
        if (not self.child_chrom or not self.parent_chrom or self.strand not in {"+", "-"}
                or min(self.child_start, self.parent_start) < 0
                or self.child_end <= self.child_start
                or self.child_end - self.child_start != self.parent_end - self.parent_start):
            raise ValueError("expected a nonempty, length-preserving paired component")

    def clip(self, side, start, end):
        first, second = (("child", "parent") if side == "child" else ("parent", "child"))
        source_start, source_end = getattr(self, first + "_start"), getattr(self, first + "_end")
        lo, hi = max(start, source_start), min(end, source_end)
        if lo >= hi:
            return None
        a, b = project_interval(lo, hi, source_start, source_end,
                                getattr(self, second + "_start"), self.strand)
        return replace(self, **{first + "_start": lo, first + "_end": hi,
                                second + "_start": a, second + "_end": b})


@dataclass(frozen=True, slots=True)
class Placement:
    components: tuple[PairedComponent, ...]
    provenance: str
    hypothesis_id: str = ""


@dataclass(frozen=True, slots=True)
class SuppliedBlock:
    block_id: str
    occurrence_id: str
    placements: tuple[Placement, ...]
    copy_id: str = "1"


@dataclass(frozen=True, slots=True)
class _SearchComponent:
    start: int
    end: int
    block_id: str
    run: EdgeMappingRun


def _psl_blocks(path):
    with _open(path) as handle:
        yield from _psl_blocks_from_rows(iter_halsynteny_rows(handle, oriented_arrays=True), str(path))


def psl_blocks_from_text(text, source):
    yield from _psl_blocks_from_rows(iter_halsynteny_rows(text.splitlines(), oriented_arrays=True), source)


def _psl_blocks_from_rows(rows, source):
    groups = defaultdict(lambda: defaultdict(set))
    for row in rows:
        pairs = tuple(sorted((PairedComponent(row["qname"], q0, q1, row["tname"], t0, t1,
                                              row["strand"])
                              for (q0, q1), (t0, t1) in zip(row["q_intervals"], row["t_intervals"], strict=True)),
                             key=lambda pair: pair.child_start))
        key = (row["qname"], tuple((pair.child_start, pair.child_end) for pair in pairs))
        groups[key][pairs].add(stable_id("psl-", row["fields"]))
    for key, placements in sorted(groups.items()):
        block_id = stable_id("psl-block-", key)
        records = tuple(Placement(pairs, json.dumps({"format": "halSynteny PSL", "path": source,
                                  "record_ids": sorted(records)}, sort_keys=True),
                                  stable_id("placement-", [asdict(p) for p in pairs])
                                  if len(placements) > 1 else "")
                        for pairs, records in sorted(placements.items(), key=lambda item: repr(item[0])))
        yield SuppliedBlock(block_id, stable_id("occurrence-", block_id), records)


def _read_chains(path, needed):
    chains = {}
    seen = set()
    with _open(path) as stream:
        for raw in stream:
            if not raw.strip() or raw.lstrip().startswith("#"):
                continue
            parts = raw.split()
            if len(parts) != 13 or parts[0] != "chain":
                raise ExtractionError(f"{path}: invalid chain header")
            _, _, target, tsize, ts, t0, t1, query, qsize, qs, q0, q1, chain_id = parts
            tsize, t0, t1, qsize, q0, q1 = map(int, (tsize, t0, t1, qsize, q0, q1))
            if (ts != "+" or qs not in {"+", "-"} or chain_id in seen
                    or not (0 <= q0 < q1 <= qsize and 0 <= t0 < t1 <= tsize)):
                raise ExtractionError(f"{path}: invalid coordinates or strand for chain {chain_id}")
            seen.add(chain_id)
            keep = chain_id in needed
            q, t = q0, t0
            pairs = []
            for block in stream:
                values = tuple(map(int, block.split()))
                if len(values) not in {1, 3} or values[0] <= 0 or min(values) < 0:
                    raise ExtractionError(f"{path}: malformed component in chain {chain_id}")
                size = values[0]
                if keep:
                    forward_q = q if qs == "+" else qsize - q - size
                    pairs.append(PairedComponent(query, forward_q, forward_q + size, target, t, t + size, qs))
                q, t = q + size, t + size
                if len(values) == 1:
                    break
                t, q = t + values[1], q + values[2]
            if (q, t) != (q1, t1):
                raise ExtractionError(f"{path}: components disagree with chain {chain_id} endpoints")
            if keep:
                chains[chain_id] = (qsize, tsize, pairs)
    return chains


def _net_blocks(chain_path, path, side):
    if side not in {"query", "target"}:
        raise ValueError("net side must be query or target")
    with _open(path) as stream:
        needs = Counter(dict(zip(fields[7::2], fields[8::2], strict=True))["id"]
                        for raw in stream if (fields := raw.split()) and fields[0] == "fill")
    chains = _read_chains(chain_path, needs)
    axis = "child" if side == "query" else "parent"
    parents = []
    name = None
    with _open(path) as stream:
        for raw in stream:
            fields = raw.split()
            if not fields or raw.lstrip().startswith("#"):
                continue
            if fields[0] == "net":
                _, name, length = fields
                length = int(length)
                parents = []
                continue
            if fields[0] not in {"fill", "gap"}:
                continue
            if name is None:
                raise ExtractionError(f"{path}: net record precedes a sequence header")
            depth = len(raw) - len(raw.lstrip())
            while parents and parents[-1][0] >= depth:
                parents.pop()
            if not depth or (parents and depth != parents[-1][0] + 1):
                raise ExtractionError(f"{path}: malformed nested net record")
            start, span = map(int, fields[1:3])
            if not 0 <= start < start + span <= length:
                raise ExtractionError(f"{path}: net feature outside sequence bounds")
            tag = fields[0]
            if tag == "gap":
                if not parents or parents[-1][1] != "fill":
                    raise ExtractionError(f"{path}: gap outside fill")
                parents.append((depth, tag, (start, start + span)))
                continue
            if parents and parents[-1][1] != "gap":
                raise ExtractionError(f"{path}: nested fill outside gap")
            if parents and not parents[-1][2][0] <= start < start + span <= parents[-1][2][1]:
                raise ExtractionError(f"{path}: nested fill outside its gap coordinates")
            attributes = dict(zip(fields[7::2], fields[8::2], strict=True))
            chain_id = attributes["id"]
            qsize, tsize, chain = chains[chain_id]
            needs[chain_id] -= 1
            if not needs[chain_id]:
                del chains[chain_id]
            source = chain[0]
            other = "parent" if axis == "child" else "child"
            if (name != getattr(source, axis + "_chrom") or fields[3] != getattr(source, other + "_chrom")
                    or fields[4] != source.strand or length != (qsize if side == "query" else tsize)):
                raise ExtractionError(f"{path}: net fill disagrees with chain {chain_id}")
            pairs = tuple(p for component in chain if (p := component.clip(axis, start, start + span)) is not None)
            alt_start, alt_span = map(int, fields[5:7])
            if (not pairs or sum(p.child_end - p.child_start for p in pairs) != int(attributes["ali"])
                    or (min(getattr(p, other + "_start") for p in pairs),
                        max(getattr(p, other + "_end") for p in pairs)) != (alt_start, alt_start + alt_span)
                    or (min(getattr(p, axis + "_start") for p in pairs),
                        max(getattr(p, axis + "_end") for p in pairs)) != (start, start + span)):
                raise ExtractionError(f"{path}: exact chain pairs disagree with declared net fill")
            parent = next((entry[2] for entry in reversed(parents) if entry[1] == "fill"), "")
            block_id = stable_id("net-block-", (side, name, start, span, chain_id, parent))
            provenance = json.dumps({"format": "ChainNet", "net": str(path), "chains": str(chain_path),
                                     "chain_id": chain_id, "net_side": side, "depth": (depth - 1) // 2,
                                     "parent_fill": parent, "gap": parents[-1][2] if parents else None,
                                     "tags": attributes}, sort_keys=True)
            parents.append((depth, tag, block_id))
            yield SuppliedBlock(block_id, stable_id("occurrence-", block_id), (Placement(pairs, provenance),))


def block_runs(blocks, child, parent):
    for block in sorted(blocks, key=lambda item: item.block_id):
        for placement in block.placements:
            for pair in placement.components:
                signature = [placement.hypothesis_id, asdict(pair)]
                anchor = block.block_id + ":" + stable_id("component-", signature)
                yield EdgeMappingRun(
                    child, block.block_id, block.occurrence_id, pair.child_chrom,
                    pair.child_start, pair.child_end, parent, pair.parent_chrom, pair.parent_start,
                    pair.parent_end, pair.strand, "" if placement.hypothesis_id else block.copy_id,
                    "ambiguous" if placement.hypothesis_id else "unique", anchor,
                    "saved", placement.provenance, placement.hypothesis_id, component_id=anchor,
                )


def read_block_source(spec, base):
    """Load the blocks and resolved source files for a PSL or ChainNet result."""
    path = (base / spec["path"]).resolve()
    if spec["format"] == "psl":
        return tuple(_psl_blocks(path)), (path,)
    if spec["format"] == "chain-net":
        chains = (base / spec["chains"]).resolve()
        return tuple(_net_blocks(chains, path, spec.get("net_side", "query"))), (path, chains)
    raise ValueError(f"unknown supplied block format {spec['format']!r}")


def read_source(spec, base, child, parent):
    """Return supplied blocks, exact runs, and the source files used."""
    if spec["format"] == "edge-tsv":
        if "paths" in spec:
            if "path" in spec or not isinstance(spec["paths"], list) or not spec["paths"]:
                raise ValueError("edge-tsv descriptor requires one path or a nonempty paths list")
            paths = tuple((base / filename).resolve() for filename in spec["paths"])
        else:
            paths = ((base / spec["path"]).resolve(),)
        runs = tuple(run for path in paths for run in iter_edge_mapping_runs(path))
        if any((row.child_node, row.parent_node) != (child, parent) for row in runs):
            raise ValueError(f"saved edge {child}->{parent}: rows belong to a different edge")
        return (), runs, paths
    blocks, files = read_block_source(spec, base)
    return blocks, tuple(block_runs(blocks, child, parent)), files


class SavedEdgeExtractor:
    """Project current child blocks through saved exact mappings on each edge."""

    backend = "saved"

    def __init__(self, path, *, preserve_occurrences=False):
        path = Path(path)
        self.datasets = {}
        self.identity = {}
        self.preserve_occurrences = preserve_occurrences
        for spec in json.loads(path.read_text())["edges"]:
            child, parent = spec["child"], spec["parent"]
            if (child, parent) in self.datasets:
                raise ValueError(f"duplicate saved edge {child}->{parent}")
            blocks, runs, files = read_source(spec, path.parent, child, parent)
            self.datasets[child, parent] = (blocks, runs)
            self.identity[f"{child}->{parent}"] = {
                "format": spec["format"], "net_side": spec.get("net_side", ""),
                "files": {str(file): sha256_file(file) for file in files},
            }

    def seed_blocks(self, child, parent):
        blocks, _ = self.datasets[child, parent]
        return blocks

    def extract(self, child_node_id, parent_node_id, child_hal_genome, parent_hal_genome, child_blocks,
                *, preserve_supplied=False):
        edge = (child_node_id, parent_node_id)
        if edge not in self.datasets:
            raise ExtractionError(f"missing saved edge {edge[0]}->{edge[1]}")
        supplied, rows = self.datasets[edge]
        by_chrom = defaultdict(list)
        for row in rows:
            by_chrom[row.child_chrom].append(
                _SearchComponent(row.child_start, row.child_end, row.source_anchor_id, row))
        indices = {chrom: _IntervalIndex(items) for chrom, items in by_chrom.items()}
        supplied_ids = {block.block_id for block in supplied}
        runs, missing = [], []
        for block in sorted(child_blocks, key=lambda b: (b.chrom, b.start, b.end, b.block_id)):
            index = indices.get(block.chrom)
            candidates = index.query(block.start, block.end) if index else ()
            projected = []
            for entry in candidates:
                row = entry.run
                if preserve_supplied and block.block_id in supplied_ids and row.child_block_id != block.block_id:
                    continue
                pair = PairedComponent(row.child_chrom, row.child_start, row.child_end, row.parent_chrom,
                                       row.parent_start, row.parent_end, row.strand).clip("child", block.start, block.end)
                if self.preserve_occurrences:
                    projected.append(replace(
                        row, child_block_id=block.block_id,
                        source_block_id=row.source_block_id or row.child_block_id, **asdict(pair),
                    ))
                    continue
                preserve = preserve_supplied and row.child_block_id == block.block_id
                status = effective_status(block.mapping_status, row.status)
                occurrence = f"{block.block_id}:{row.copy_id or 'unresolved'}"
                if preserve:
                    occurrence = row.child_occurrence_id
                projected.append(replace(
                    row, child_block_id=block.block_id, child_start=pair.child_start,
                    child_end=pair.child_end, parent_start=pair.parent_start, parent_end=pair.parent_end,
                    child_occurrence_id=occurrence,
                    status=status, copy_id="" if row.hypothesis_id and status != "unique" else row.copy_id,
                    source_anchor_id=stable_id("anchor-", (block.block_id, row.source_anchor_id, asdict(pair))),
                ))
            if not projected:
                missing.append(UnmappedEdgeEvidence(*edge, block.block_id, block.chrom, block.start,
                    block.end, "unaligned", "no saved mapping covers this interval", block.block_id, "saved"))
            runs.extend(projected)
        return EdgeExtractionResult(tuple(runs), tuple(missing), "saved", {"saved": "1"}, ())


def namespace_hypothesis(run):
    if not run.hypothesis_id:
        return run
    prefix = f"{run.child_node}->{run.parent_node}:"
    return run if run.hypothesis_id.startswith(prefix) else replace(run, hypothesis_id=prefix + run.hypothesis_id)


def _placement_key(run):
    offset = (run.parent_start - run.child_start if run.strand == "+"
              else run.parent_start + run.child_end)
    return run.parent_chrom, run.strand, offset


def normalize_edge_runs(runs):
    """Identify competing placements within an occurrence without inventing copies."""
    tracks = defaultdict(list)
    for run in runs:
        tracks[run.parent_node, source_occurrence(run), run.child_chrom].append(run)
    normalized = []
    for identity, track in tracks.items():
        active = []
        competing = defaultdict(list)
        for run in sorted(track, key=lambda r: (r.child_start, r.child_end, r.source_anchor_id)):
            active = [other for other in active if other.child_end > run.child_start]
            for other in active:
                if compatible_copies(run.copy_id, other.copy_id) and _placement_key(run) != _placement_key(other):
                    overlap = (max(run.child_start, other.child_start), min(run.child_end, other.child_end))
                    for alternative in (run, other):
                        competing[alternative].append(overlap)
            active.append(run)
        for run in track:
            overlaps = union_intervals(competing.get(run, ()))
            if not overlaps:
                normalized.append(namespace_hypothesis(run))
                continue
            points = sorted({run.child_start, run.child_end, *(x for overlap in overlaps for x in overlap)})
            component = PairedComponent(run.child_chrom, run.child_start, run.child_end, run.parent_chrom,
                                       run.parent_start, run.parent_end, run.strand)
            hypothesis = run.hypothesis_id
            if not hypothesis and (not run.copy_id or run.status == "unique"):
                hypothesis = stable_id("alternative-", (identity, run.copy_id, _placement_key(run)))
            for start, end in pairwise(points):
                pair = component.clip("child", start, end)
                ambiguous = any(start < hi and lo < end for lo, hi in overlaps)
                clipped = replace(
                    run, **asdict(pair),
                    fragment_id=(run.fragment_id if (start, end) == (run.child_start, run.child_end)
                                 else f"{run.fragment_id}:{start}-{end}"),
                    hypothesis_id=hypothesis if ambiguous else run.hypothesis_id,
                    current_edge_barrier_status="ambiguous" if ambiguous else run.current_edge_barrier_status,
                    current_edge_barrier_reason=(
                        run.current_edge_barrier_reason or "competing source placement"
                        if ambiguous else run.current_edge_barrier_reason
                    ),
                )
                normalized.append(namespace_hypothesis(clipped))
    return tuple(sorted(normalized, key=lambda row: (
        row.parent_chrom, row.parent_start, row.parent_end, row.child_block_id, row.source_anchor_id
    )))
