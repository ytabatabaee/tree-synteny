
from tree_synteny.adjacency_likelihood import transition_probabilities
from tree_synteny.chromosome_reconstruction import ReconstructionConfig, _choose_joins
from tree_synteny.flank_joins import (
    Slice,
    candidate_pairs,
    leaf_observations,
    project_flanks,
    score_flank_joins,
)

JOIN = (("a", "R"), ("b", "L"))
CHOICES = {JOIN: ((0, 100), (120, 220))}


def test_flank_projection_keeps_exact_covered_slices_and_rejects_competing_copies():
    source = {"a": {("a", "R"): [Slice(70, 70, 100, False)]}}
    reverse = ["a", "leaf-a", 75, 98, 402, 425, "-"]
    mapped = project_flanks(source, [reverse], True, 20)
    assert mapped == {"leaf-a": {("a", "R"): [Slice(75, 402, 425, True)]}}
    assert not project_flanks(source, [reverse], True, 24)
    assert not project_flanks(source, [reverse, ["a", "copy", 75, 98, 502, 525, "-"]], True, 20)
    assert not project_flanks(
        source, [reverse, ["a", "leaf-a", 75, 97, 503, 525, "-"]], True, 20,
    )


def test_leaf_bridge_accepts_intervening_unique_leaf_blocks_and_preserves_barriers(tmp_path):
    leaf = tmp_path / "leaf.tsv"
    a = "leaf-a\tfa\tchr\t0\t100\tunique\n"
    b = "leaf-b\tfb\tchr\t200\t300\tunique\n"
    leaf.write_text(a + b + "insert\tleaf-only\tchr\t130\t150\tunique\n")
    projected = {
        "leaf-a": {("a", "R"): [Slice(75, 74, 97, False)]},
        "leaf-b": {("b", "L"): [Slice(123, 203, 228, False)]},
    }
    observed, = leaf_observations(leaf, {}, projected, CHOICES, {"fa", "fb"}, 200)
    assert observed == (JOIN, "collinear_intervening")
    masked, = leaf_observations(leaf, {"chr": ((140,), (145,))}, projected, CHOICES, {"fa", "fb"}, 200)
    assert masked == (JOIN, "uncertain_bridge")
    competing, = leaf_observations(leaf, {}, projected, CHOICES, {"fa", "fb", "leaf-only"}, 200)
    assert competing == (JOIN, "intervening_ancestral_block")
    leaf.write_text(a + b + "insert\tleaf-only\tchr\t130\t150\tambiguous\n")
    uncertain, = leaf_observations(leaf, {}, projected, CHOICES, {"fa", "fb"}, 200)
    assert uncertain == (JOIN, "uncertain_bridge")


def test_candidates_require_open_ends_and_cannot_skip_ancestral_blocks(tmp_path):
    table = tmp_path / "ancestral.tsv"
    a = "a\tfa\tchr\t0\t100\tunique\n"
    b = "b\tfb\tchr\t120\t220\tunique\n"
    table.write_text(a + b)
    config = ReconstructionConfig(flank_path_joins=True)
    markers = {"a", "b"}
    assert candidate_pairs(table, {}, markers, {}, config)[0] == CHOICES
    assert not candidate_pairs(table, {}, markers, {("a", "R"): ("c", "L")}, config)[0]
    assert not candidate_pairs(table, {"chr": ((110,), (115,))}, markers, {}, config)[0]
    table.write_text(a + b + "c\tfc\tchr\t110\t115\tunique\n")
    assert not candidate_pairs(table, {}, markers, {}, config)[0]


def test_heldout_observations_cannot_supply_training_lineage_support(tmp_path):
    probabilities = transition_probabilities(.001, .1, 1)
    leaves = ("A", "B", "H")
    children = {"root": [(leaf, True, probabilities) for leaf in leaves], **{leaf: [] for leaf in leaves}}
    paths = {"A": "first", "B": "second", "H": "second"}
    files = {name: tmp_path / name for name in leaves}
    for path in files.values():
        path.with_suffix(".blocks.tsv").write_text(
            "a-leaf\tfa\tchr\t0\t100\tunique\n"
            "insertion\tlocal\tchr\t110\t130\tunique\n"
            "b-leaf\tfb\tchr\t200\t300\tunique\n"
        )
    rows = [("a", "a-leaf", 72, 98, 72, 98, "+"), ("b", "b-leaf", 122, 150, 202, 230, "+")]
    def projections(_parent, leaf):
        return rows if leaf != "B" else []

    heldout = ReconstructionConfig(flank_path_joins=True, holdout_leaves=("H",))
    args = ("root", children, files, CHOICES, {"fa", "fb"}, paths, projections)
    scores = score_flank_joins(*args, heldout)
    assert scores[JOIN]["decision"] == "insufficient_support"
    assert scores[JOIN]["present_in"] == "A"
    assert scores[JOIN]["holdout_observations"] == "H:collinear_intervening"
    scores = score_flank_joins(*args, ReconstructionConfig(flank_path_joins=True))
    assert scores[JOIN]["decision"] == "candidate"


def test_second_pass_preserves_accepted_edges_and_refuses_cycles():
    a_b = (("a", "R"), ("b", "L"))
    b_c = (("b", "R"), ("c", "L"))
    initial = {a: b for join in (a_b, b_c) for a, b in (join, join[::-1])}
    cycle, add = (("a", "L"), ("c", "R")), (("c", "R"), ("d", "L"))
    scores = {join: {"posterior": value, "decision": "candidate"}
              for join, value in ((cycle, .99), (add, .98))}
    links = _choose_joins(scores, initial_links=initial)
    assert initial.items() <= links.items()
    assert scores[cycle]["decision"] == "cycle"
    assert links[add[0]] == add[1]
