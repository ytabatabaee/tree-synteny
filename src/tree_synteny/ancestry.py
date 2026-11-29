"""Lazy reconstruction of extant occurrences from compact checkpoints."""

from __future__ import annotations

import json
from dataclasses import asdict, replace
from hashlib import sha256
from pathlib import Path

from .io import read_leaf_occurrences, read_node_blocks, read_reconciled_occurrences
from .utils import compose_strands, effective_status, project_interval, sha256_file


def clip_leaf(row, start, end):
    start, end = max(start, row.node_start), min(end, row.node_end)
    if start >= end:
        return None
    a, b = project_interval(start, end, row.node_start, row.node_end, row.start, row.strand)
    return replace(row, start=a, end=b, node_start=start, node_end=end)


def project_leaf_link(row, link):
    clipped = clip_leaf(row, link.start, link.end)
    if clipped is None or row.node_chrom != link.chrom:
        return None
    a, b = project_interval(clipped.node_start, clipped.node_end, link.start, link.end,
                            link.anc_start, link.strand)
    strand = compose_strands(row.strand, link.strand)
    key = (link.ancestor, link.block_id, link.child_node, link.child_block_id,
           link.child_occurrence_id, row.occurrence_id, row.chrom, link.anc_chrom,
           strand, row.copy_id, link.copy_id)
    digest = sha256(json.dumps(key).encode()).hexdigest()[:24]
    return replace(clipped, block_id=link.block_id, occurrence_id=f"occ-{digest}",
                   node=link.ancestor, node_chrom=link.anc_chrom, node_start=a, node_end=b,
                   strand=strand,
                   copy_id=(link.copy_id if row.copy_id in {"", "1"} and link.copy_id else row.copy_id),
                   status=effective_status(row.status, link.status))


class AncestryReader:
    """Resolve one block at a time through the same links used upward."""

    def __init__(self, root, leaves=None):
        self.root = Path(root)
        self.leaves = set(leaves) if leaves is not None else None
        self._links = {}
        self._seeds = {}

    def links(self, node):
        if node in self._links:
            return self._links[node]
        result = {}
        for link in read_reconciled_occurrences(self.root / "nodes" / node / "ancestry_links.tsv"):
            result.setdefault(link.block_id, []).append(link)
        self._links[node] = result
        return result

    def seeds(self, node):
        if node in self._seeds:
            return self._seeds[node]
        result = {}
        for row in read_leaf_occurrences(self.root / "nodes" / node / "leaf_occurrences.tsv"):
            result.setdefault(row.block_id, []).append(row)
        self._seeds[node] = result
        return result

    def visit(self, node, block_id):
        path = self.root / "nodes" / node / "ancestry_links.tsv"
        if not path.exists():
            if _manifest(self.root, node).get("children"):
                raise ValueError("checkpoint is missing reconciled ancestry links")
            if self.leaves is None or node in self.leaves:
                yield from self.seeds(node).get(block_id, ())
            return
        for link in self.links(node).get(block_id, ()):
            for row in self.visit(link.child_node, link.child_block_id):
                projected = project_leaf_link(row, link)
                if projected is not None:
                    yield projected


def finalized_checkpoint(root):
    from .downward import DOWNWARD_SCHEMA_VERSION

    directory = root / "downward"
    if not (directory / "COMPLETE").is_file():
        return None
    manifest = json.loads((directory / "manifest.json").read_text(encoding="utf-8"))
    if manifest.get("schema_version") != DOWNWARD_SCHEMA_VERSION:
        raise ValueError("incompatible finalized checkpoint schema")
    for node, digest in manifest["identity"]["upward_manifests"].items():
        if sha256_file(root / "nodes" / node / "manifest.json") != digest:
            raise ValueError("finalized checkpoint no longer matches upward inputs")
    return directory


def get_descendant_occurrences(
    run_dir: str | Path,
    node: str,
    block_id: str,
    leaves: set[str] | tuple[str, ...] | list[str] | None = None,
    interval: tuple[int, int] | None = None,
) -> list[dict[str, object]]:
    """Project current checkpoint ancestry links into extant coordinates."""
    from .runner import CHECKPOINT_SCHEMA_VERSION

    root = Path(run_dir)
    if _manifest(root, node).get("schema_version") != CHECKPOINT_SCHEMA_VERSION:
        raise ValueError("incompatible ancestry checkpoint schema; rerun reconciliation")
    finalized = finalized_checkpoint(root)
    use_finalized = finalized is not None
    directory = (finalized or root) / "nodes" / node
    block = next((b for b in read_node_blocks(directory / "blocks.tsv")
                  if b.block_id == block_id), None)
    if block is None:
        raise KeyError(f"block {block_id!r} not found in node {node!r}")
    original = block_id
    if use_finalized:
        lineage = json.loads((directory / "lineage.json").read_text())
        original = next(item["original_block_id"] for item in lineage if item["block_id"] == block_id)
    if interval is not None and interval[0] >= interval[1]:
        raise ValueError("interval must be non-empty")
    lo, hi = interval or (block.start, block.end)
    records = []
    for row in AncestryReader(root, leaves).visit(node, original):
        clipped = clip_leaf(row, max(lo, block.start), min(hi, block.end))
        if clipped is not None:
            records.append(asdict(replace(clipped, block_id=block_id,
                status="ambiguous" if use_finalized and block.mapping_status == "ambiguous"
                else clipped.status)))
    return sorted(records, key=lambda row: (row["leaf"], row["chrom"], row["start"],
                                             row["end"], row["occurrence_id"]))


def _manifest(run_dir: Path, node: str) -> dict[str, object]:
    path = run_dir / "nodes" / node / "manifest.json"
    return json.loads(path.read_text(encoding="utf-8"))
