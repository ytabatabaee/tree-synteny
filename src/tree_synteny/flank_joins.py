"""Conservative joins between neighboring ancestral blocks with collinear leaf flanks."""

from __future__ import annotations

import csv
from bisect import bisect_left
from collections import defaultdict
from itertools import groupby, pairwise
from operator import itemgetter
from typing import NamedTuple

from .adjacency_likelihood import adjacency_posterior
from .projection import union_intervals
from .utils import project_interval


class Slice(NamedTuple):
    source: int
    start: int
    end: int
    reverse: bool


def stage_flank_inputs(inventory, masks, ancestor, leaf_files, scratch):
    """Keep leaf metadata on disk until its projections are visited."""
    for table, name in ((inventory, "blocks"), (masks, "masks")):
        destinations = {**leaf_files, ancestor: scratch / "ancestor"}
        with table.open_text() as stream:
            for node, rows in groupby(csv.DictReader(stream, delimiter="\t"), key=itemgetter("node")):
                if node not in destinations:
                    continue
                path = destinations[node].with_suffix(f".{name}.tsv")
                if name == "blocks":
                    fields = ("coarse_block_id", "coarse_family_id", "chrom", "start", "end", "mapping_status")
                else:
                    fields = ("chrom", "start", "end")
                with path.open("a", newline="", encoding="utf-8") as output:
                    csv.writer(output, delimiter="\t", lineterminator="\n").writerows(
                        tuple(row[field] for field in fields) for row in rows
                    )


def read_masks(path):
    by_chrom = defaultdict(list)
    if path.is_file():
        with path.open(newline="", encoding="utf-8") as stream:
            for chrom, start, end in csv.reader(stream, delimiter="\t"):
                by_chrom[chrom].append((int(start), int(end)))
    return {chrom: tuple(zip(*union_intervals(spans), strict=True))
            for chrom, spans in by_chrom.items()}


def masked(masks, chrom, start, end):
    if start >= end or chrom not in masks:
        return False
    starts, ends = masks[chrom]
    index = bisect_left(starts, end) - 1
    return index >= 0 and ends[index] > start


def candidate_pairs(ancestral_file, masks, markers, links, config):
    """Only consider neighboring, nonoverlapping blocks on one ancestral scaffold."""
    with ancestral_file.open(newline="", encoding="utf-8") as stream:
        rows = [(chrom, int(start), int(end), key, family, status)
                for key, family, chrom, start, end, status in csv.reader(stream, delimiter="\t")]
    choices = {}
    target_families = {row[4] for row in rows}
    for chrom, source in groupby(sorted(rows), key=itemgetter(0)):
        ordered = list(source)
        prefix_end = -1
        eligible = {}
        for index, (_, start, end, key, family, status) in enumerate(ordered):
            overlap = start < prefix_end or (
                index + 1 < len(ordered) and ordered[index + 1][1] < end
            )
            prefix_end = max(prefix_end, end)
            if (key in markers and not overlap and status == "unique"
                    and end - start >= config.min_flank_bp):
                eligible[index] = key, family
        for index, (a, b) in enumerate(pairwise(ordered)):
            if index not in eligible or index + 1 not in eligible:
                continue
            left, left_family = eligible[index]
            right, right_family = eligible[index + 1]
            join = (left, "R"), (right, "L")
            if (left_family != right_family and not any(end in links for end in join)
                    and b[1] - a[2] <= config.max_flank_gap
                    and not masked(masks, chrom, a[2], b[1])):
                choices[join] = a[1:3], b[1:3]
    return choices, target_families


def coherent_slices(slices, minimum):
    """Merge exact overlaps and reject competing placements or local order changes."""
    result = []
    for piece in sorted(set(slices)):
        if result:
            previous = result[-1]
            previous_end = previous.source + previous.end - previous.start
            same_transform = piece.reverse == previous.reverse and (
                piece.end + piece.source == previous.end + previous.source if piece.reverse else
                piece.start - piece.source == previous.start - previous.source
            )
            if piece.source <= previous_end and same_transform:
                result[-1] = Slice(previous.source, min(piece.start, previous.start),
                                   max(piece.end, previous.end), piece.reverse)
                continue
            if (piece.source < previous_end or piece.reverse != previous.reverse
                    or (piece.end > previous.start if piece.reverse else piece.start < previous.end)):
                return ()
        result.append(piece)
    return result if sum(piece.end - piece.start for piece in result) >= minimum else ()


def project_flanks(positions, rows, forward, minimum):
    return project_flank_evidence(positions, rows, forward, minimum)[0]


def project_flank_evidence(positions, rows, forward, minimum):
    hits = defaultdict(lambda: defaultdict(list))
    for parent, child, p0, p1, q0, q1, strand in rows:
        source, destination, lo, hi, target = (
            (parent, child, p0, p1, q0) if forward else (child, parent, q0, q1, p0)
        )
        if source not in positions:
            continue
        if p1 - p0 != q1 - q0 or strand not in {"+", "-"}:
            raise ValueError("invalid exact flank mapping")
        for endpoint, pieces in positions[source].items():
            for piece in pieces:
                start, end = max(lo, piece.start), min(hi, piece.end)
                if start < end:
                    mapped_start, mapped_end = project_interval(start, end, lo, hi, target, strand)
                    source_start = piece.source + (piece.end - end if piece.reverse else start - piece.start)
                    hits[endpoint][destination].append(
                        Slice(source_start, mapped_start, mapped_end, piece.reverse ^ (strand == "-"))
                    )
    projected = defaultdict(dict)
    ambiguous = set()
    for endpoint, destinations in hits.items():
        if len(destinations) != 1:
            ambiguous.add(endpoint)
            continue
        destination, slices = next(iter(destinations.items()))
        ordered = coherent_slices(slices, 1)
        if not ordered:
            ambiguous.add(endpoint)
        elif sum(piece.end - piece.start for piece in ordered) >= minimum:
            projected[destination][endpoint] = ordered
    return projected, ambiguous


def leaf_observations(path, masks, projected, choices, target_families, maximum):
    with path.open(newline="", encoding="utf-8") as stream:
        rows = sorted((chrom, int(start), int(end), key, family, status)
                      for key, family, chrom, start, end, status in csv.reader(stream, delimiter="\t"))
    placements = {}
    chromosomes = {}
    for chrom, values in groupby(rows, key=itemgetter(0)):
        blocks = list(values)
        chromosomes[chrom] = blocks
        prefix_end = -1
        for index, (_, start, end, key, _, status) in enumerate(blocks):
            overlaps = start < prefix_end or (
                index + 1 < len(blocks) and blocks[index + 1][1] < end
            )
            prefix_end = max(prefix_end, end)
            if overlaps or status != "unique":
                continue
            for end_id, pieces in projected.get(key, {}).items():
                reverse = pieces[0].reverse
                right = (end_id[1] == "R") != reverse
                tip = max(p.end for p in pieces) if right else min(p.start for p in pieces)
                placements[end_id] = chrom, index, right, tip

    for join in choices:
        a, b = (placements.get(end) for end in join)
        if a is None or b is None:
            yield join, "unresolved_flank"
            continue
        if a[0] != b[0]:
            yield join, "different_sequence"
            continue
        left, right = sorted((a, b), key=lambda hit: (hit[1], hit[3]))
        chrom, i, faces_right, left_tip = left
        _, j, faces_right_again, right_tip = right
        if i == j:
            yield join, "same_leaf_block"
        elif not faces_right or faces_right_again:
            yield join, "discordant_orientation"
        elif right_tip < left_tip or right_tip - left_tip > maximum:
            yield join, "leaf_gap"
        elif masked(masks, chrom, left_tip, right_tip):
            yield join, "uncertain_bridge"
        else:
            blocks = chromosomes[chrom]
            between = blocks[i + 1:j]
            if any(block[5] != "unique" for block in between) or any(
                a[2] > b[1] for a, b in pairwise(blocks[i:j + 1])
            ):
                yield join, "uncertain_bridge"
            elif any(block[4] in target_families for block in between):
                yield join, "intervening_ancestral_block"
            else:
                yield join, "collinear_intervening" if between else "collinear_direct"


SUPPORT = {"collinear_direct", "collinear_intervening"}
CONFLICT = {"discordant_orientation", "intervening_ancestral_block"}


def score_flank_joins(
    target, children, leaf_files, choices, target_families, ingroup_paths, rows_for_edge, config,
):
    """Score the proposed bridges with explicit unknown states and held-out observations."""
    start = defaultdict(dict)
    for join, spans in choices.items():
        for (block, side), (lo, hi) in zip(join, spans, strict=True):
            if side == "R":
                lo = max(lo, hi - config.flank_window)
            else:
                hi = min(hi, lo + config.flank_window)
            start[block][block, side] = (Slice(lo, lo, hi, False),)

    present, absent, heldout = defaultdict(set), defaultdict(set), {}
    observed_paths = defaultdict(set)

    def visit(node, positions):
        if node in leaf_files and positions:
            leaf = leaf_files[node]
            masks = read_masks(leaf.with_suffix(".masks.tsv"))
            for join, outcome in leaf_observations(
                leaf.with_suffix(".blocks.tsv"), masks, positions, choices, target_families, config.max_flank_gap,
            ):
                if node in config.holdout_leaves:
                    heldout.setdefault(join, {})[node] = outcome
                elif outcome in SUPPORT:
                    present[join].add(node)
                    if node in ingroup_paths:
                        observed_paths[join].add(ingroup_paths[node])
                elif outcome in CONFLICT:
                    absent[join].add(node)
        for neighbor, forward, _ in children[node]:
            if positions:
                parent, child = (node, neighbor) if forward else (neighbor, node)
                projected = project_flanks(
                    positions, rows_for_edge(parent, child), forward, config.min_flank_bp,
                )
                if projected:
                    visit(neighbor, projected)

    visit(target, start)
    transitions = {node: [(child, *probabilities) for child, _, probabilities in edges]
                   for node, edges in children.items()}
    postorder = tuple(reversed(children))
    prior = config.gain_rate / (config.gain_rate + config.loss_rate)
    scores = {}
    for join in choices:
        supporting, conflicting = present[join], absent[join]
        if len(supporting) < config.min_support:
            posterior, status = None, "insufficient_support"
        elif len(observed_paths[join]) < 2:
            posterior, status = None, "one_ingroup_lineage"
        else:
            posterior = adjacency_posterior(target, postorder, transitions, supporting, conflicting, prior)
            status = "candidate" if posterior is not None and posterior >= config.min_posterior else "low_posterior"
        heldout_calls = heldout.get(join, {})
        scores[join] = {
            "posterior": "" if posterior is None else posterior, "decision": status,
            "ingroup_lineages": len(observed_paths[join]),
            "present_in": ",".join(sorted(supporting)), "absent_in": ",".join(sorted(conflicting)),
            "holdout_observations": ",".join(f"{leaf}:{heldout_calls.get(leaf, 'unresolved_flank')}"
                                             for leaf in config.holdout_leaves),
        }
    return scores
