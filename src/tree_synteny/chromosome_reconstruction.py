"""Infer ancestral marker adjacencies from a completed TreeSynteny run."""

from __future__ import annotations

import csv
import json
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from functools import partial
from hashlib import sha256
from itertools import groupby
from math import isclose, isfinite
from operator import itemgetter
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import NamedTuple

from .adjacency_likelihood import adjacency_posterior, transition_probabilities
from .ancestry import finalized_checkpoint
from .checkpoints import checkpoint_table, read_checkpoint_manifest
from .exact_evidence import SUPPORT_DATABASE, coarse_projections, has_index, open_index
from .final_blocks import _legacy_projections, _partition_edges, _table
from .flank_joins import candidate_pairs, read_masks, score_flank_joins, stage_flank_inputs
from .intervening_paths import accept_paths, candidate_paths, occurrences, score_paths
from .runner import _write_checkpoint_files
from .tree import _leaves, _postorder, normalize_newick, parse_newick
from .utils import project_interval


class Block(NamedTuple):
    block_id: str
    family: str
    chrom: str
    start: int
    end: int


End = tuple[str, str]
Join = tuple[End, End]


@dataclass(frozen=True, slots=True)
class ReconstructionConfig:
    gain_rate: float = 0.1
    loss_rate: float = 1.0
    min_posterior: float = 0.90
    min_support: int = 2
    min_marker_span: int = 1
    max_gap: int = 10_000
    default_branch_length: float | None = None
    flank_path_joins: bool = False
    flank_window: int = 250
    min_flank_bp: int = 25
    max_flank_gap: int = 100_000
    holdout_leaves: tuple[str, ...] = ()
    intervening_path_joins: bool = False
    max_path_blocks: int = 64
    max_unobserved_path_bp: int = 50

    def __post_init__(self):
        if not all(isfinite(rate) and rate > 0 for rate in (self.gain_rate, self.loss_rate)):
            raise ValueError("adjacency gain and loss rates must be finite and positive")
        if not isfinite(self.gain_rate + self.loss_rate):
            raise ValueError("the sum of adjacency gain and loss rates must be finite")
        if not 0.5 < self.min_posterior <= 1:
            raise ValueError("minimum posterior must be above 0.5 and at most 1")
        if self.min_support < 1 or self.min_marker_span < 1 or self.max_gap < 0:
            raise ValueError("minimum support and marker span must be positive and maximum gap nonnegative")
        if self.default_branch_length is not None and (
            not isfinite(self.default_branch_length) or self.default_branch_length < 0
        ):
            raise ValueError("default branch length must be finite and nonnegative")
        if not 0 < self.min_flank_bp <= self.flank_window or self.max_flank_gap < 0:
            raise ValueError("flank support must fit within the window and flank gap must be nonnegative")
        if len(set(self.holdout_leaves)) != len(self.holdout_leaves):
            raise ValueError("held-out leaves must be distinct")
        if self.max_path_blocks < 3 or self.max_unobserved_path_bp < 0:
            raise ValueError("intervening paths need at least three blocks and a nonnegative missing-base limit")


def _target_tree(root, target, config):
    nodes = {node.node_id: node for node in _postorder(root)}
    if target not in nodes or nodes[target].is_leaf:
        raise ValueError(f"reconstruction target must be an internal guide-tree node: {target}")
    adjacency = defaultdict(list)
    for parent in nodes.values():
        for child in parent.children:
            length = config.default_branch_length if child.branch_length is None else float(child.branch_length)
            if length is None:
                raise ValueError(f"missing branch length for {child.node_id}; set --default-branch-length")
            if not isfinite(length) or length < 0:
                raise ValueError(f"invalid branch length for {child.node_id}: {length}")
            transitions = transition_probabilities(length, config.gain_rate, config.loss_rate)
            adjacency[parent.node_id].append((child.node_id, True, transitions))
            adjacency[child.node_id].append((parent.node_id, False, transitions))
    children = {}
    pending = [(target, None)]
    while pending:
        node, previous = pending.pop()
        children[node] = [edge for edge in adjacency[node] if edge[0] != previous]
        pending.extend((child, node) for child, _, _ in reversed(children[node]))
    return nodes, children


def _stage_blocks(table, target, leaf_files, min_span):
    markers = {}
    with table.open_text() as stream:
        for node, rows in groupby(csv.DictReader(stream, delimiter="\t"), key=itemgetter("node")):
            if node != target and node not in leaf_files:
                continue
            blocks = (Block(row["coarse_block_id"], row["coarse_family_id"], row["chrom"],
                            int(row["start"]), int(row["end"])) for row in rows)
            if node == target:
                markers.update((block.block_id, block) for block in blocks if block.end - block.start >= min_span)
            else:
                with leaf_files[node].open("a", newline="", encoding="utf-8") as leaf:
                    csv.writer(leaf, delimiter="\t", lineterminator="\n").writerows(blocks)
    return markers


def _family_members(table, markers):
    wanted = {block.family for block in markers.values()}
    members = defaultdict(set)
    with table.open_text() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["coarse_family_id"] in wanted:
                members[row["node"]].add(row["coarse_block_id"])
    return members


def _project_ends(positions, rows, forward):
    """Project the exact base next to each end, preserving its paired orientation."""
    hits = defaultdict(set)
    for parent, child, p0, p1, q0, q1, strand in rows:
        source, dest, lo, hi, target_lo = (
            (parent, child, p0, p1, q0) if forward else (child, parent, q0, q1, p0)
        )
        if source not in positions:
            continue
        if p1 - p0 != q1 - q0 or strand not in {"+", "-"}:
            raise ValueError("invalid exact coarse mapping in finalized evidence")
        for end, base, reversed_path in positions[source]:
            if lo <= base < hi:
                mapped, _ = project_interval(base, base + 1, lo, hi, target_lo, strand)
                hits[end].add((dest, mapped, reversed_path ^ (strand == "-")))
    result = defaultdict(list)
    for end, placements in hits.items():
        if len(placements) == 1:
            dest, base, reversed_path = next(iter(placements))
            result[dest].append((end, base, reversed_path))
    # Suppress copies or orientation disagreements across the two ends of a marker
    # as well as collisions between marker identities on one local block.
    destinations = defaultdict(set)
    blocked = set()
    for dest, ends in result.items():
        sources = {end[0] for end, _, _ in ends}
        if len(sources) > 1:
            blocked.add(dest)
        for end, _, reverse in ends:
            destinations[end[0]].add((dest, reverse))
    return {dest: ends for dest, ends in result.items()
            if dest not in blocked and all(len(destinations[end[0]]) == 1 for end, _, _ in ends)}


def _leaf_evidence(path, positions, max_gap):
    if not path.exists() or not positions:
        return set(), {}
    with path.open(newline="", encoding="utf-8") as stream:
        blocks = [Block(key, family, chrom, int(start), int(end))
                  for key, family, chrom, start, end in csv.reader(stream, delimiter="\t")]
    blocks.sort(key=lambda block: (block.chrom, block.start, block.end, block.block_id))
    visible, neighbors = set(), {}
    for _, chromosome in groupby(blocks, key=lambda block: block.chrom):
        ordered = list(chromosome)
        prefix_end = -1
        previous, previous_right = None, None
        for index, block in enumerate(ordered):
            overlap = block.start < prefix_end or (
                index + 1 < len(ordered) and ordered[index + 1].start < block.end
            )
            prefix_end = max(prefix_end, block.end)
            ends = {}
            if not overlap:
                for end, base, reverse in positions.get(block.block_id, ()):
                    left = (end[1] == "L") != reverse
                    if base == (block.start if left else block.end - 1):
                        ends["L" if left else "R"] = end
                visible.update(ends.values())
            left = ends.get("L")
            if (previous_right is not None and left is not None
                    and block.start - previous.end <= max_gap):
                neighbors[previous_right] = left
                neighbors[left] = previous_right
            previous, previous_right = block, ends.get("R")
    return visible, neighbors


def _collect_evidence(target, markers, children, leaf_files, rows_for_edge, max_gap):
    evidence = {}

    def visit(node, positions):
        if node in leaf_files:
            evidence[node] = _leaf_evidence(leaf_files[node], positions, max_gap)
        for next_node, forward, _ in children[node]:
            if positions:
                parent, child = (node, next_node) if forward else (next_node, node)
                projected = _project_ends(positions, rows_for_edge(parent, child), forward)
            else:
                projected = {}
            visit(next_node, projected)

    visit(target, {key: [((key, "L"), block.start, False), ((key, "R"), block.end - 1, False)]
                   for key, block in markers.items()})
    return evidence


def _score_joins(evidence, target, children, ingroup, config):
    choices = defaultdict(set)
    for leaf, (_, neighbors) in evidence.items():
        for a, b in neighbors.items():
            if a < b:
                choices[a, b].add(leaf)
    transitions = {node: [(child, *probabilities) for child, _, probabilities in edges]
                   for node, edges in children.items()}
    postorder = tuple(reversed(children))
    prior = config.gain_rate / (config.gain_rate + config.loss_rate)
    result = {}
    for join, present in sorted(choices.items()):
        a, b = join
        absent = {leaf for leaf, (visible, neighbors) in evidence.items()
                  if leaf not in present and a in visible and b in visible and (a in neighbors or b in neighbors)}
        posterior = adjacency_posterior(target, postorder, transitions, present, absent, prior)
        ingroup_count = len(present & ingroup)
        if not ingroup_count or len(present) < config.min_support:
            status = "insufficient_support"
        elif posterior is None:
            status = "incompatible_with_model"
        elif posterior < config.min_posterior:
            status = "low_posterior"
        else:
            status = "candidate"
        result[join] = {
            "posterior": "" if posterior is None else posterior,
            "ingroup_support": ingroup_count, "outgroup_support": len(present) - ingroup_count,
            "present_in": ",".join(sorted(present)), "absent_in": ",".join(sorted(absent)),
            "unknown_count": len(evidence) - len(present) - len(absent), "decision": status,
        }
    return result


def _choose_joins(scores, initial_links=None):
    candidates = sorted((join for join, score in scores.items() if score["decision"] == "candidate"),
                        key=lambda join: (-scores[join]["posterior"], join))
    best, tied = {}, set()
    for join in candidates:
        posterior = scores[join]["posterior"]
        for end in join:
            if end in best and isclose(best[end], posterior, rel_tol=0, abs_tol=1e-12):
                tied.add(end)
            best.setdefault(end, posterior)
    links, components = dict(initial_links or {}), {}

    def representative(marker):
        while marker in components:
            parent = components[marker]
            components[marker] = components.get(parent, parent)
            marker = components[marker]
        return marker

    for a, b in links.items():
        if a < b:
            left, right = representative(a[0]), representative(b[0])
            if left != right:
                components[right] = left
    for a, b in candidates:
        score = scores[a, b]
        if a in tied or b in tied:
            score["decision"] = "tied_end"
        elif a in links or b in links:
            score["decision"] = "competing_join"
        else:
            left, right = representative(a[0]), representative(b[0])
            if left == right:
                score["decision"] = "cycle"
            else:
                components[right] = left
                links[a], links[b] = b, a
                score["decision"] = "accepted"
    return links


def _fragment_rows(markers, links):
    seen = set()
    fragment = 0
    for marker in sorted(markers.values(), key=lambda block: (block.chrom, block.start, block.end, block.block_id)):
        for side in ("L", "R"):
            entrance = marker.block_id, side
            if marker.block_id in seen or entrance in links:
                continue
            fragment += 1
            position = 0
            while entrance is not None:
                key, face = entrance
                block = markers[key]
                seen.add(key)
                position += 1
                yield {"fragment": f"fragment-{fragment:06d}", "position": position, "marker": key,
                       "coarse_family_id": block.family, "orientation": "+" if face == "L" else "-",
                       "source_sequence": block.chrom, "source_start": block.start, "source_end": block.end}
                entrance = links.get((key, "R" if face == "L" else "L"))


def reconstruct_chromosomes(run_dir, output_dir, ancestor, *, tree=None, config=None):
    if config is None:
        config = ReconstructionConfig()
    root, output = Path(run_dir).resolve(), Path(output_dir).resolve()
    if output.exists():
        raise ValueError(f"reconstruction output directory already exists: {output}")
    if any(output.is_relative_to(root / name) for name in ("nodes", "projections", "sequences", "downward", "final")):
        raise ValueError("reconstruction output must be outside immutable checkpoints")
    finalized = finalized_checkpoint(root)
    if finalized is None:
        raise ValueError("run has no finalized families; run refine-downward first")
    manifest, digest = read_checkpoint_manifest(finalized)
    tree_path = Path(tree) if tree is not None else root / "hal-tree.nwk"
    tree_text = tree_path.read_text(encoding="utf-8")
    guide = parse_newick(tree_text, require_binary=False)
    topology = normalize_newick(guide) + ";"
    if sha256(topology.encode()).hexdigest() != manifest["identity"]["tree_sha256"]:
        raise ValueError("reconstruction tree topology does not match the finalized run")
    nodes, children = _target_tree(guide, ancestor, config)
    ingroup = {leaf.node_id for leaf in _leaves(nodes[ancestor])}
    leaf_names = {node.node_id for node in _leaves(guide)}
    if unknown := set(config.holdout_leaves) - leaf_names:
        raise ValueError(f"held-out taxa must be guide leaves: {sorted(unknown)}")
    if not ingroup.difference(config.holdout_leaves):
        raise ValueError("at least one ingroup leaf must remain available for scoring")
    inventory = checkpoint_table(finalized, manifest, "coarse_blocks.tsv")
    use_flanks = config.flank_path_joins or config.intervening_path_joins
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".chromosome-reconstruction-", dir=output.parent) as temporary:
        scratch = Path(temporary)
        leaf_files = {node.node_id: scratch / f"leaf-{index}.tsv"
                      for index, node in enumerate(_leaves(guide))}
        markers = _stage_blocks(inventory, ancestor, leaf_files, config.min_marker_span)
        if not markers:
            raise ValueError(f"no finalized coarse blocks meet the marker span at {ancestor}")

        def infer(projections):
            evidence = _collect_evidence(ancestor, markers, children, leaf_files, projections, config.max_gap)
            training = {leaf: observations for leaf, observations in evidence.items()
                        if leaf not in config.holdout_leaves}
            scores = _score_joins(training, ancestor, children, ingroup, config)
            direct = _choose_joins(scores)
            if not use_flanks:
                return scores, direct, {}, evidence, direct, {}
            masks = checkpoint_table(finalized, manifest, "uncertainty_masks.tsv")
            stage_flank_inputs(inventory, masks, ancestor, leaf_files, scratch)
            choices, target_families = candidate_pairs(
                scratch / "ancestor.blocks.tsv", read_masks(scratch / "ancestor.masks.tsv"),
                markers, direct, config,
            )
            paths = {leaf.node_id: node.node_id for node in nodes[ancestor].children for leaf in _leaves(node)}
            flank = score_flank_joins(
                ancestor, children, leaf_files, choices, target_families, paths, projections, config,
            )
            flank_links = _choose_joins(flank, initial_links=direct)
            if not config.intervening_path_joins:
                return scores, flank_links, flank, evidence, flank_links, {}
            blocks = occurrences(scratch / "ancestor.blocks.tsv")
            proposed = candidate_paths(
                blocks, read_masks(scratch / "ancestor.masks.tsv"), markers, flank_links, config,
            )
            scored_paths = score_paths(
                ancestor, children, leaf_files, proposed, target_families, paths, projections, config,
            )
            return scores, accept_paths(scored_paths, flank_links), flank, evidence, flank_links, scored_paths

        if has_index(finalized):
            database = checkpoint_table(finalized, manifest, SUPPORT_DATABASE)
            database.verify()
            with open_index(database.path) as connection:
                scores, links, flank, evidence, flank_links, scored_paths = infer(partial(coarse_projections, connection))
        else:
            edges = {(parent.node_id, child.node_id): index for index, (parent, child) in enumerate(
                (parent, child) for parent in nodes.values() for child in parent.children
            )}
            _partition_edges(checkpoint_table(finalized, manifest, "edge_support.tsv"), scratch, edges,
                             members=_family_members(inventory, markers))

            def projections(parent, child):
                return _legacy_projections(scratch / str(edges[parent, child]))

            scores, links, flank, evidence, flank_links, scored_paths = infer(projections)
        summary = {"ancestor": ancestor, "markers": len(markers), "candidate_joins": len(scores),
                   "accepted_joins": len(links) // 2, "fragments": len(markers) - len(links) // 2,
                   "ingroup_tips": sorted(ingroup), "outgroup_tips": sorted(evidence.keys() - ingroup),
                   "tips_with_observed_joins": sum(bool(neighbors) for _, neighbors in evidence.values()),
                   "join_decisions": dict(Counter(score["decision"] for score in scores.values()))}
        if use_flanks:
            summary["flank_path_decisions"] = dict(Counter(score["decision"] for score in flank.values()))
        if config.intervening_path_joins:
            summary["intervening_path_decisions"] = dict(Counter(score["decision"] for score in scored_paths.values()))
            summary["joins_before_intervening_paths"] = len(flank_links) // 2
            summary["joins_added_by_intervening_paths"] = (len(links) - len(flank_links)) // 2
        if config.holdout_leaves:
            summary["holdout_leaves"] = list(config.holdout_leaves)
            summary["heldout_direct"] = {
                leaf: dict(Counter(
                    "supported" if neighbors.get(a) == b else
                    "discordant" if a in visible and b in visible and (a in neighbors or b in neighbors) else
                    "unknown"
                    for (a, b), score in scores.items() if score["decision"] == "accepted"
                ))
                for leaf in config.holdout_leaves for visible, neighbors in (evidence[leaf],)
            }
        fields = ("marker_a", "end_a", "marker_b", "end_b", "posterior", "ingroup_support", "outgroup_support",
                  "present_in", "absent_in", "unknown_count", "decision")
        fragments = ("fragment", "position", "marker", "coarse_family_id", "orientation",
                     "source_sequence", "source_start", "source_end")
        writers = {
            "joins.tsv": lambda path: _table(path, fields, (
                {"marker_a": a[0], "end_a": a[1], "marker_b": b[0], "end_b": b[1], **score}
                for (a, b), score in scores.items()
            )),
            "fragments.tsv": lambda path: _table(path, fragments, _fragment_rows(markers, links)),
            "summary.json": lambda path: path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n"),
        }
        if use_flanks:
            direct_links = {end: other for a_b, score in scores.items() if score["decision"] == "accepted"
                            for end, other in (a_b, a_b[::-1])}
            writers["direct_fragments.tsv"] = lambda path: _table(
                path, fragments, _fragment_rows(markers, direct_links),
            )
            flank_fields = ("marker_a", "end_a", "marker_b", "end_b", "posterior", "ingroup_lineages",
                            "present_in", "absent_in", "holdout_observations", "decision")
            writers["flank_joins.tsv"] = lambda path: _table(path, flank_fields, (
                {"marker_a": a[0], "end_a": a[1], "marker_b": b[0], "end_b": b[1], **score}
                for (a, b), score in flank.items()
            ))
        if config.intervening_path_joins:
            writers["flank_fragments.tsv"] = lambda path: _table(
                path, fragments, _fragment_rows(markers, flank_links),
            )
            path_fields = ("blocks", "posterior", "ingroup_lineages", "interior_blocks_observed",
                           "present_in", "absent_in", "holdout_observations", "decision", "new_joins")
            writers["intervening_paths.tsv"] = lambda path: _table(path, path_fields, (
                {"blocks": ",".join(blocks), **score} for blocks, score in scored_paths.items()
            ))
        result = scratch / "result"
        _write_checkpoint_files(result, writers, {
            "schema_version": 1, "kind": "ancestral-chromosome-fragments", "ancestor": ancestor,
            "downward_manifest_sha256": digest, "tree_sha256": sha256(tree_text.encode()).hexdigest(),
            "model": "stationary-two-state-adjacency", "parameters": asdict(config),
        })
        result.rename(output)
    return summary
