"""Use replicated collinear paths to connect existing ancestral block orders."""

import csv
from collections import defaultdict
from itertools import groupby, pairwise
from operator import itemgetter
from typing import NamedTuple

from .adjacency_likelihood import adjacency_posterior
from .flank_joins import Slice, masked, project_flank_evidence, read_masks


class Occurrence(NamedTuple):
    chrom: str
    start: int
    end: int
    block_id: str
    family: str
    status: str


def occurrences(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return sorted(
            Occurrence(chrom, int(start), int(end), block, family, status)
            for block, family, chrom, start, end, status in csv.reader(stream, delimiter="\t")
        )


def links_for_path(path):
    return tuple(((a, "R"), (b, "L")) for a, b in pairwise(path))


def compatible_edge(left, right, links):
    return links.get(left, right) == right and links.get(right, left) == left


def candidate_paths(inventory, masks, markers, accepted, config):
    """At each open right end, test the shortest and longest compatible bounded paths."""
    choices = {}
    for chrom, rows in groupby(inventory, key=itemgetter(0)):
        rows = list(rows)
        prefix_end = -1
        clean = []
        for index, block in enumerate(rows):
            has_overlap = block.start < prefix_end or (
                index + 1 < len(rows) and rows[index + 1].start < block.end
            )
            prefix_end = max(prefix_end, block.end)
            clean.append(block.block_id in markers and not has_overlap and block.status == "unique")
        for i, first in enumerate(rows):
            if not clean[i] or first.end - first.start < config.min_flank_bp:
                continue
            if (first.block_id, "R") in accepted:
                continue
            if masked(masks, chrom, max(first.start, first.end - config.flank_window), first.end):
                continue
            families = {first.family}
            shortest, longest = None, None
            for j in range(i + 1, min(len(rows), i + config.max_path_blocks)):
                current, previous = rows[j], rows[j - 1]
                left, prior_right = (current.block_id, "L"), (previous.block_id, "R")
                if (not clean[j] or current.family in families
                        or current.start - first.end > config.max_flank_gap
                        or not compatible_edge(prior_right, left, accepted)
                        or masked(masks, chrom, previous.end, current.start)):
                    break
                if (j >= i + 2 and left not in accepted
                        and current.end - current.start >= config.min_flank_bp
                        and not masked(masks, chrom, current.start,
                                       min(current.end, current.start + config.flank_window))):
                    if shortest is None:
                        shortest = j
                    longest = j
                if masked(masks, chrom, current.start, current.end):
                    break
                families.add(current.family)
            for j in dict.fromkeys((shortest, longest)):
                if j is not None:
                    path = tuple(rows[i:j + 1])
                    choices[tuple(block.block_id for block in path)] = path
    return choices


class Anchor(NamedTuple):
    occurrence: Occurrence
    index: int
    reverse: bool
    tip: int


def leaf_anchors(inventory, projected, requirements, families):
    blocks_by_chrom = {}
    anchors, ambiguous = {}, set()
    for chrom, rows in groupby(inventory, key=itemgetter(0)):
        blocks = list(rows)
        blocks_by_chrom[chrom] = blocks
        prefix_end = -1
        for index, block in enumerate(blocks):
            overlap = block.start < prefix_end or (
                index + 1 < len(blocks) and blocks[index + 1].start < block.end
            )
            prefix_end = max(prefix_end, block.end)
            for end, slices in projected.get(block.block_id, {}).items():
                if overlap or block.status != "unique" or families[end[0]] != block.family:
                    ambiguous.add(end)
                    continue
                if sum(piece.end - piece.start for piece in slices) < requirements[end]:
                    continue
                reverse = slices[0].reverse
                right = (end[1] == "R") != reverse
                tip = max(p.end for p in slices) if right else min(p.start for p in slices)
                anchors[end] = Anchor(block, index, reverse, tip)
    return blocks_by_chrom, anchors, ambiguous


class Observation(NamedTuple):
    status: str
    seen: frozenset[str] = frozenset()


def observe_path(path, anchors, ambiguous, blocks_by_chrom, masks, target_families, config):
    first = (path[0].block_id, "R")
    last = (path[-1].block_id, "L")
    if first in ambiguous or last in ambiguous:
        return Observation("ambiguous_flank")
    if first not in anchors or last not in anchors:
        return Observation("unresolved_flank")
    a, b = anchors[first], anchors[last]
    if a.occurrence.chrom != b.occurrence.chrom:
        return Observation("different_sequence")
    if a.reverse != b.reverse:
        return Observation("discordant_order_or_orientation")
    reverse = a.reverse
    lo, hi = (b, a) if reverse else (a, b)
    if lo.index >= hi.index or lo.tip > hi.tip:
        return Observation("discordant_order_or_orientation")
    if hi.tip - lo.tip > config.max_flank_gap:
        return Observation("leaf_gap")
    chrom = lo.occurrence.chrom
    if masked(masks, chrom, lo.tip, hi.tip):
        return Observation("uncertain_bridge")

    observed = {}
    missing_bp = 0
    prior = a.index
    for block in path[1:-1]:
        ends = (block.block_id, "L"), (block.block_id, "R")
        if any(end in ambiguous for end in ends):
            return Observation("ambiguous_interior")
        left, right = (anchors.get(end) for end in ends)
        if left is None or right is None:
            if left is not None or right is not None:
                return Observation("unresolved_interior")
            size = block.end - block.start
            if size > config.max_unobserved_path_bp:
                return Observation("unresolved_interior")
            missing_bp += size
            continue
        if (left.occurrence.chrom != chrom or right.occurrence.chrom != chrom
                or left.reverse != reverse or right.reverse != reverse
                or left.index != right.index or left.occurrence.block_id != right.occurrence.block_id
                or not lo.index < left.index < hi.index or (left.index > prior) == reverse
                or left.index == prior or left.tip == right.tip or (left.tip > right.tip) != reverse):
            return Observation("discordant_order_or_orientation")
        prior = left.index
        observed[left.index] = block.block_id
    # Missing short pieces are unknown in one leaf and must be observed in
    # other supporting ingroup leaves before any edges can be added.
    if (not observed or missing_bp > config.max_unobserved_path_bp
            or missing_bp * 20 > path[-1].start - path[0].end):
        return Observation("unresolved_interior")

    region = blocks_by_chrom[chrom][lo.index:hi.index + 1]
    if any(block.status != "unique" for block in region) or any(x.end > y.start for x, y in pairwise(region)):
        return Observation("uncertain_bridge")
    missing_families = {block.family for block in path[1:-1] if block.block_id not in observed.values()}
    for index, block in enumerate(region[1:-1], lo.index + 1):
        if index in observed or block.family not in target_families:
            continue
        if block.family in missing_families:
            return Observation("unresolved_interior")
        return Observation("competing_ancestral_block")
    return Observation("collinear_partial" if missing_bp else "collinear_complete", frozenset(observed.values()))


SUPPORT = {"collinear_complete", "collinear_partial"}
CONFLICT = {"discordant_order_or_orientation", "competing_ancestral_block"}


def score_paths(target, children, leaf_files, choices, target_families, ingroup_paths, rows_for_edge, config):
    start, requirements, families = defaultdict(dict), {}, {}
    for path in choices.values():
        flanks = [(path[0], "R"), (path[-1], "L")]
        flanks.extend((block, end) for block in path[1:-1] for end in ("L", "R"))
        for block, side in flanks:
            end = block.block_id, side
            lo, hi = block.start, block.end
            if side == "R":
                lo = max(lo, hi - config.flank_window)
            else:
                hi = min(hi, lo + config.flank_window)
            start[block.block_id][end] = (Slice(lo, lo, hi, False),)
            requirements[end] = min(config.min_flank_bp, hi - lo)
            families[block.block_id] = block.family

    present, absent, coverage, lineages = (defaultdict(set) for _ in range(4))
    heldout = {}

    def visit(node, positions, rejected):
        if node in leaf_files and positions:
            leaf = leaf_files[node]
            masks = read_masks(leaf.with_suffix(".masks.tsv"))
            by_chrom, anchors, ambiguous = leaf_anchors(
                occurrences(leaf.with_suffix(".blocks.tsv")), positions, requirements, families,
            )
            ambiguous.update(rejected)
            for ids, path in choices.items():
                call = observe_path(path, anchors, ambiguous, by_chrom, masks, target_families, config)
                if node in config.holdout_leaves:
                    heldout.setdefault(ids, {})[node] = call.status
                elif call.status in SUPPORT:
                    present[ids].add(node)
                    if node in ingroup_paths:
                        lineages[ids].add(ingroup_paths[node])
                        coverage[ids].update(call.seen)
                elif call.status in CONFLICT:
                    absent[ids].add(node)
        if positions:
            for neighbor, forward, _ in children[node]:
                parent, child = (node, neighbor) if forward else (neighbor, node)
                projected, ambiguous = project_flank_evidence(
                    positions, rows_for_edge(parent, child), forward, 1,
                )
                if projected:
                    visit(neighbor, projected, rejected | ambiguous)

    if start:
        visit(target, start, set())
    transitions = {node: [(child, *probabilities) for child, _, probabilities in edges]
                   for node, edges in children.items()}
    postorder = tuple(reversed(children))
    prior = config.gain_rate / (config.gain_rate + config.loss_rate)
    scores = {}
    for ids in choices:
        posterior = None
        if len(present[ids]) < config.min_support:
            status = "insufficient_support"
        elif len(lineages[ids]) < 2:
            status = "one_ingroup_lineage"
        elif not coverage[ids].issuperset(ids[1:-1]):
            status = "unobserved_ancestral_block"
        else:
            posterior = adjacency_posterior(target, postorder, transitions, present[ids], absent[ids], prior)
            status = "candidate" if posterior is not None and posterior >= config.min_posterior else "low_posterior"
        calls = heldout.get(ids, {})
        scores[ids] = {
            "posterior": "" if posterior is None else posterior,
            "decision": status,
            "ingroup_lineages": len(lineages[ids]),
            "interior_blocks_observed": len(coverage[ids]),
            "present_in": ",".join(sorted(present[ids])),
            "absent_in": ",".join(sorted(absent[ids])),
            "holdout_observations": ",".join(f"{leaf}:{calls.get(leaf, 'unresolved_flank')}"
                                             for leaf in config.holdout_leaves),
            "new_joins": 0,
        }
    return scores


def representative(group, node):
    while node in group:
        parent = group[node]
        group[node] = group.get(parent, parent)
        node = parent
    return node


def accept_paths(scores, accepted):
    """Apply each path atomically; keep existing joins and reject cycles or occupied ends."""
    links = dict(accepted)
    components = {}
    for left, right in links.items():
        if left < right:
            a = representative(components, left[0])
            b = representative(components, right[0])
            if a != b:
                components[a] = b
    candidates = sorted((path for path, score in scores.items() if score["decision"] == "candidate"),
                        key=lambda path: (-scores[path]["posterior"], -len(path), path))
    for path in candidates:
        score = scores[path]
        proposed = links_for_path(path)
        if not all(compatible_edge(a, b, links) for a, b in proposed):
            score["decision"] = "competing_join"
            continue
        new = [(a, b) for a, b in proposed if a not in links]
        if not new:
            score["decision"] = "already_joined"
            continue
        staged = {}
        for a, b in new:
            left = representative(staged, representative(components, a[0]))
            right = representative(staged, representative(components, b[0]))
            if left == right:
                score["decision"] = "cycle"
                break
            staged[left] = right
        else:
            components.update(staged)
            for a, b in new:
                links[a], links[b] = b, a
            score["new_joins"] = len(new)
            score["decision"] = "accepted"
    return links
