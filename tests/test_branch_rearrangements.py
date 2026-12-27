import json

from tree_synteny.branch_rearrangements import Block, BranchLink, _project, detect_rearrangements
from tree_synteny.cli import main
from tree_synteny.downward import DOWNWARD_SCHEMA_VERSION
from tree_synteny.final_blocks import _rows, _table, export_final_blocks
from tree_synteny.runner import _write_checkpoint_files
from tree_synteny.tree import build_traversal_plan


def linked_orders(parent, child):
    def blocks(chromosomes, side):
        return {
            token[1:]: (Block(side + token[1:], token[1:], chrom, 20 * index, 20 * index + 10, True), token[0])
            for chrom, tokens in chromosomes.items() for index, token in enumerate(tokens.split())
        }

    p, q = blocks(parent, "p"), blocks(child, "q")
    links = []
    for anchor in p.keys() & q.keys():
        first, p_sign = p[anchor]
        last, q_sign = q[anchor]
        links.append(BranchLink(anchor, first, last, "+" if p_sign == q_sign else "-",
                                [(first.start, first.end)], [(last.start, last.end)]))
    return ({row.id: row for row, _ in p.values()}, {row.id: row for row, _ in q.values()}, links)


def test_two_breakpoint_inversion_is_orientation_invariant():
    for order in ("+A -C -B +D", "-D +B +C -A"):
        parent, child, links = linked_orders({"p": "+A +B +C +D"}, {"q": order})
        events, _, lost, gained = detect_rearrangements(parent, child, links, 100)
        assert not lost and not gained
        assert [event["type"] for event in events] == ["inversion"]
        assert events[0]["parentBreakpoints"] == [("p", 10, 20), ("p", 50, 60)]


def test_reversed_chromosome_and_missing_flank_do_not_call_inversions():
    for order in ("-D -C -B -A", "+A -C -B"):
        parent, child, links = linked_orders({"p": "+A +B +C +D"}, {"q": order})
        assert not detect_rearrangements(parent, child, links, 100)[0]
    parent, child, links = linked_orders({"p": "+A +B +C +D"}, {"q": "+A -C -B +D"})
    links = [link._replace(parent_parts=[(link.parent.start, link.parent.end - 1)])
             if link.anchor == "A" else link for link in links]
    assert not detect_rearrangements(parent, child, links, 100)[0]


def test_competing_pairs_and_long_gaps_are_unresolved():
    parent, child, links = linked_orders({"p": "+A +B +C +D"}, {"q": "+A -C -B +D"})
    assert not detect_rearrangements(parent, child, links, 5)[0]
    assert not detect_rearrangements(parent, child, links + [links[0]], 100)[0]


def test_two_supported_cross_sequence_exchanges_are_classified_separately():
    parent, child, links = linked_orders({"p1": "+A +B", "p2": "+C +D"}, {"q1": "+A +D", "q2": "+C +B"})
    assert [event["type"] for event in detect_rearrangements(parent, child, links, 100)[0]] == [
        "intersequence_exchange",
    ]


def test_only_root_reachable_components_project_across_branch():
    parent = Block("P", "family", "p", 0, 30, True)
    child = Block("Q", "family", "q", 100, 130, False)
    links, masks = _project(
        [("P", "Q", 0, 30, 100, 130, "-")], {"P": [(3, 10), (23, 30)]}, {"P": parent},
        {"Q": child}, {"family": parent},
    )
    assert masks == {"Q": [(100, 107), (120, 127)]}
    assert links == [BranchLink("P", parent, child, "-", [(3, 10), (23, 30)], masks["Q"])]


def test_branch_export_matches_final_leaf_aligned_cutoff(tmp_path):
    run = tmp_path / "run"
    run.mkdir()
    tree, mapping = run / "hal-tree.nwk", run / "node-map.tsv"
    tree.write_text("(A,B,C)root;\n")
    mapping.write_text("".join(f"{node}\t{node}\n" for node in ("A", "B", "C", "root")))
    plan = build_traversal_plan(tree, mapping, allow_polytomy=True)

    block_fields = ("node", "coarse_block_id", "coarse_family_id", "chrom", "start", "end", "anchor")
    blocks = [(node, node, "family", "chr1", 0, 20, "yes" if node == "root" else "no")
              for node in ("A", "B", "C", "root")]
    edge_fields = ("parent_node", "child_node", "parent_coarse_block_id", "child_coarse_block_id",
                   "parent_start", "parent_end", "child_start", "child_end", "strand", "coarse_family_link")
    # A reaches the cutoff across overlapping components. Repeated mappings cannot rescue B.
    edges = [("root", leaf, "root", leaf, start, end, start, end, "+", "yes")
             for leaf, start, end in (("A", 0, 6), ("A", 4, 10), ("B", 0, 5), ("B", 0, 5), ("C", 10, 20))]
    _write_checkpoint_files(run / "downward", {
        "coarse_blocks.tsv": lambda path: _table(path, block_fields,
                                                (dict(zip(block_fields, row, strict=True)) for row in blocks)),
        "edge_support.tsv": lambda path: _table(path, edge_fields,
                                               (dict(zip(edge_fields, row, strict=True)) for row in edges)),
    }, {"schema_version": DOWNWARD_SCHEMA_VERSION,
        "identity": {"tree_sha256": plan.tree_sha256, "upward_manifests": {}}})
    filters = {"min_anchor_span_bp": 20, "min_leaf_aligned_bp": 10, "min_species": 2}
    export_final_blocks(run, plan, {}, filters)

    output = tmp_path / "branches"
    assert main(["branch-rearrangements", "--run-dir", str(run), "--output-dir", str(output)]) == 0
    index = json.loads((output / "branch-index.json").read_text())
    assert index["anchors"] == 1
    expected = {"A": [("root", 0, 10, 10)], "B": [], "C": [("root", 10, 20, 10)]}
    for leaf, intervals in expected.items():
        final_rows = list(_rows(run / "final" / f"{leaf}.blocks.tsv"))
        assert [(row["anchor_id"], int(row["leaf_start"]), int(row["leaf_end"]), int(row["aligned_bp"]))
                for row in final_rows] == intervals
        edge = index["edges"][f"{leaf}|root"]
        assert edge["links"] == len(intervals)
        script = (output / edge["file"]).read_text()
        _, _, payload = script.removeprefix("registerFinalBranch(").removesuffix(");\n").partition(",")
        assert [(row[0], row[5], row[6], row[8]) for row in json.loads(payload)["links"]] == intervals
