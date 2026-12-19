import csv
import json

import pytest
from test_tree_runner import edge, write_pilot_inputs

from tree_synteny.adjacency_likelihood import adjacency_posterior, transition_probabilities
from tree_synteny.chromosome_reconstruction import _choose_joins, _project_ends
from tree_synteny.cli import main
from tree_synteny.downward import refine_tree
from tree_synteny.io import EDGE_MAPPING_FIELDS
from tree_synteny.runner import RunTreeConfig, run_tree
from tree_synteny.utils import sha256_file


def test_likelihood_uses_branch_length_and_marginalizes_unknown_tips():
    gain, loss = 0.1, 1.0
    prior = gain / (gain + loss)
    short = transition_probabilities(0.01, gain, loss)
    long = transition_probabilities(2.0, gain, loss)
    postorder = ("A", "B", "root")
    transitions = {"A": [], "B": [], "root": [("A", *short), ("B", *long)]}
    assert adjacency_posterior("root", postorder, transitions, {"A"}, set(), prior) == pytest.approx(1 - short[1])
    assert adjacency_posterior("root", postorder, transitions, {"B"}, set(), prior) == pytest.approx(1 - long[1])
    assert adjacency_posterior("root", postorder, transitions, set(), set(), prior) == pytest.approx(prior)


def test_split_copies_are_excluded_and_reverse_exact_coordinates_are_preserved():
    ends = {"a": [(("a", "L"), 0, False), (("a", "R"), 9, False)]}
    reverse = [("a", "b", 0, 10, 20, 30, "-")]
    projected = _project_ends(ends, reverse, True)
    assert projected == {"b": [(("a", "L"), 29, True), (("a", "R"), 20, True)]}
    assert _project_ends(projected, reverse, False) == ends
    assert _project_ends(ends, reverse + [("a", "copy", 0, 10, 50, 60, "+")], True) == {}
    assert _project_ends(ends, [("a", "left", 0, 5, 20, 25, "+"),
                                ("a", "right", 5, 10, 30, 35, "+")], True) == {}


def test_join_selection_leaves_ties_unresolved_and_blocks_cycles():
    ab = (("a", "R"), ("b", "L"))
    bc = (("b", "R"), ("c", "L"))
    ac = (("a", "L"), ("c", "R"))
    ad = (("a", "R"), ("d", "L"))
    scores = {join: {"posterior": confidence, "decision": "candidate"}
              for join, confidence in ((ab, .99), (bc, .98), (ac, .97))}
    assert len(_choose_joins(scores)) == 4
    assert scores[ac]["decision"] == "cycle"
    scores = {join: {"posterior": .99, "decision": "candidate"} for join in (ab, ad)}
    assert _choose_joins(scores) == {}
    assert {score["decision"] for score in scores.values()} == {"tied_end"}


def _two_marker_pilot(tmp_path):
    tree, node_map, leaf_dir, mappings = write_pilot_inputs(tmp_path)
    tree.write_text("((A:0.01,B:0.01)n1:0.01,(C:0.01,D:0.01)n2:0.01)root;\n")
    rows = []
    with (leaf_dir / "leaf_blocks.tsv").open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("leaf", "block_id", "chrom", "start", "end", "strand", "copy_id", "status", "source"))
        for leaf in "ABCD":
            parent = "n1" if leaf in "AB" else "n2"
            for marker in range(2):
                start = 100 * (1 - marker if leaf == "B" else marker)
                block = f"{leaf}-{marker}"
                writer.writerow((leaf, block, "chr1", start, start + 100, "+", "1", "unique", "test"))
                if (leaf, marker) == ("D", 1):
                    continue
                row = edge(leaf, parent, block, f"chr{parent.upper()}{marker}", 0, 100,
                           strand="-" if leaf == "B" else "+")
                rows.append({**row, "child_start": start, "child_end": start + 100})
    for child in ("n1", "n2"):
        for marker in range(2):
            row = edge(child, "root", f"HMSP{marker + 1:08d}", f"chrR{marker}", 0, 100)
            rows.append({**row, "child_chrom": f"chr{child.upper()}{marker}"})
    with mappings.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, EDGE_MAPPING_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return tree, node_map, leaf_dir, mappings


@pytest.mark.parametrize("compact", [False, True])
def test_reconstruct_from_completed_run_with_reverse_leaf_and_outgroup(tmp_path, compact):
    tree, node_map, leaf_dir, mappings = _two_marker_pilot(tmp_path)
    run, output = tmp_path / "run", tmp_path / "fragments"
    run_tree(tree_path=tree, node_map_path=node_map, leaf_blocks=leaf_dir, output_dir=run, config=RunTreeConfig(
        min_block_length=1, fake_mappings=str(mappings), reconciliation_policy="block-aware",
        compact_ancestry=compact,
    ))
    if compact:
        refine_tree(tree_path=tree, node_map_path=node_map, output_dir=run, compact_output=True)
    checkpoint = run / "downward" / "manifest.json"
    before = sha256_file(checkpoint)
    arguments = ["reconstruct-chromosomes", "--run-dir", str(run), "--tree", str(tree),
                 "--ancestor", "n1", "--output-dir", str(output)]
    assert main(arguments) == 0
    summary = json.loads((output / "summary.json").read_text())
    assert summary["markers"] == 2
    assert summary["accepted_joins"] == 1
    assert summary["fragments"] == 1
    assert summary["outgroup_tips"] == ["C", "D"]
    with (output / "joins.tsv").open() as stream:
        join, = csv.DictReader(stream, delimiter="\t")
    assert join["present_in"] == "A,B,C"
    assert join["unknown_count"] == "1"
    assert join["absent_in"] == ""
    with (output / "fragments.tsv").open() as stream:
        fragments = list(csv.DictReader(stream, delimiter="\t"))
    assert [(row["source_sequence"], row["orientation"]) for row in fragments] == [
        ("chrN10", "+"), ("chrN11", "+"),
    ]
    assert (output / "COMPLETE").is_file()
    assert sha256_file(checkpoint) == before
    with pytest.raises(SystemExit, match="2"):
        main(arguments)

    opt_in = tmp_path / "flank-fragments"
    assert main(arguments[:-1] + [str(opt_in), "--flank-path-joins", "--holdout-leaf", "C"]) == 0
    with (opt_in / "joins.tsv").open() as stream:
        heldout_join, = csv.DictReader(stream, delimiter="\t")
    assert heldout_join["present_in"] == "A,B"
    summary = json.loads((opt_in / "summary.json").read_text())
    assert summary["heldout_direct"] == {"C": {"supported": 1}}
    assert summary["flank_path_decisions"] == {}
    assert (opt_in / "fragments.tsv").read_bytes() == (opt_in / "direct_fragments.tsv").read_bytes()
    assert sha256_file(checkpoint) == before

    extra_pass = tmp_path / "intervening-fragments"
    assert main(arguments[:-1] + [str(extra_pass), "--intervening-path-joins", "--holdout-leaf", "C"]) == 0
    assert (extra_pass / "flank_fragments.tsv").read_bytes() == (opt_in / "fragments.tsv").read_bytes()
    assert (extra_pass / "fragments.tsv").read_bytes() == (opt_in / "fragments.tsv").read_bytes()
    assert (extra_pass / "intervening_paths.tsv").is_file()
    assert sha256_file(checkpoint) == before
