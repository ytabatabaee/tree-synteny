from tree_synteny.adjacency_likelihood import transition_probabilities
from tree_synteny.chromosome_reconstruction import ReconstructionConfig
from tree_synteny.flank_joins import Slice, project_flank_evidence
from tree_synteny.intervening_paths import (
    Anchor,
    Occurrence,
    accept_paths,
    candidate_paths,
    observe_path,
    score_paths,
)

PATH = (
    Occurrence("chr", 0, 100, "a", "fa", "unique"),
    Occurrence("chr", 140, 148, "b", "fb", "unique"),
    Occurrence("chr", 200, 300, "c", "fc", "unique"),
)
IDS = ("a", "b", "c")


def test_candidates_keep_short_intervening_blocks_and_respect_masks_and_links():
    config = ReconstructionConfig(intervening_path_joins=True)
    assert candidate_paths(PATH, {}, IDS, {}, config) == {IDS: PATH}
    assert not candidate_paths(PATH, {"chr": ((141,), (145,))}, IDS, {}, config)
    assert not candidate_paths(PATH, {}, IDS, {("b", "R"): ("x", "L")}, config)
    assert not candidate_paths(PATH, {}, ("a", "c"), {}, config)


def test_leaf_path_accepts_whole_path_reverse_and_checks_short_internal_copy():
    config = ReconstructionConfig(intervening_path_joins=True)
    a, b, c = PATH
    anchors = {
        ("a", "R"): Anchor(a, 2, True, 200),
        ("b", "L"): Anchor(b, 1, True, 148),
        ("b", "R"): Anchor(b, 1, True, 140),
        ("c", "L"): Anchor(c, 0, True, 100),
    }
    local = [c._replace(start=0, end=100), b, a._replace(start=200, end=300)]
    args = PATH, anchors, set(), {"chr":local}, {}, {"fa","fb","fc"}, config
    call = observe_path(*args)
    assert call.status == "collinear_complete" and call.seen == {"b"}
    assert observe_path(PATH, anchors, {("b", "L")}, {"chr":local}, {}, {"fb"}, config).status == "ambiguous_interior"
    flipped = {**anchors, ("b", "L"): anchors["b","L"]._replace(reverse=False)}
    assert observe_path(PATH, flipped, set(), {"chr":local}, {}, {"fb"}, config).status == "discordant_order_or_orientation"
    assert observe_path(PATH, anchors, set(), {"chr":local}, {"chr":((150,), (151,))},
                        {"fb"}, config).status == "uncertain_bridge"


def test_copy_links_cannot_be_silently_discarded_as_missing():
    positions = {"b": {("b", "L"): (Slice(140, 140, 148, False),)}}
    projections = [("b", "b1", 140, 148, 140, 148, "+"),
                   ("b", "b2", 140, 148, 240, 248, "+")]
    mapped, ambiguous = project_flank_evidence(positions, projections, True, 1)
    assert not mapped and ambiguous == {("b", "L")}


def test_heldout_never_supplies_path_support(tmp_path):
    config = ReconstructionConfig(intervening_path_joins=True, holdout_leaves=("H",))
    rates = transition_probabilities(.002, .1, 1)
    files = {leaf: tmp_path / leaf for leaf in ("A", "B", "H")}
    for file in files.values():
        file.with_suffix(".blocks.tsv").write_text(
            "leaf-a\tfa\tchr\t0\t100\tunique\n"
            "leaf-b\tfb\tchr\t140\t148\tunique\n"
            "leaf-c\tfc\tchr\t200\t300\tunique\n"
        )
    tree = {"root": [(leaf, True, rates) for leaf in files], **{leaf: [] for leaf in files}}
    lineages = {"A": "left", "B": "right", "H": "right"}
    mappings = [(block.block_id, "leaf-" + block.block_id, block.start, block.end,
                 block.start, block.end, "+") for block in PATH]

    def projected(_, leaf):
        return mappings if leaf != "B" else ()

    scores = score_paths("root", tree, files, {IDS: PATH}, {"fa", "fb", "fc"}, lineages, projected, config)
    assert scores[IDS]["decision"] == "insufficient_support"
    assert scores[IDS]["present_in"] == "A"
    assert scores[IDS]["holdout_observations"] == "H:collinear_complete"
    scores = score_paths("root", tree, files, {IDS: PATH}, {"fa", "fb", "fc"}, lineages,
                         lambda *_: mappings, config)
    assert scores[IDS]["decision"] == "candidate"
    assert scores[IDS]["interior_blocks_observed"] == 1


def test_unobserved_short_interior_needs_support_in_training_leaves(tmp_path):
    config = ReconstructionConfig(intervening_path_joins=True, holdout_leaves=("H",))
    path = PATH + (Occurrence("chr", 320, 420, "d", "fd", "unique"),)
    ids = tuple(block.block_id for block in path)
    rates = transition_probabilities(.002, .1, 1)
    files = {name: tmp_path / name for name in ("A", "B", "H")}
    for name, file in files.items():
        file.with_suffix(".blocks.tsv").write_text("".join(
            f"leaf-{block.block_id}\t{block.family}\tchr\t{block.start}\t{block.end}\tunique\n"
            for block in path if name == "H" or block.block_id != "b"
        ))
    tree = {"root": [(leaf, True, rates) for leaf in files], **{leaf: [] for leaf in files}}
    lineages = {"A": "left", "B": "right", "H": "right"}

    def projected(_, leaf):
        return [(block.block_id, "leaf-" + block.block_id, block.start, block.end,
                 block.start, block.end, "+") for block in path if leaf == "H" or block.block_id != "b"]

    scores = score_paths("root", tree, files, {ids: path}, {"fa", "fb", "fc", "fd"}, lineages, projected, config)
    assert scores[ids]["present_in"] == "A,B"
    assert scores[ids]["decision"] == "unobserved_ancestral_block"
    assert scores[ids]["holdout_observations"] == "H:collinear_complete"


def test_path_application_is_atomic_under_competing_links_and_cycles():
    baseline = {("a", "L"): ("c", "R"), ("c", "R"): ("a", "L")}
    score = {IDS: {"decision": "candidate", "posterior": .99, "new_joins": 0}}
    assert accept_paths(score, baseline) == baseline
    assert score[IDS]["decision"] == "cycle"
    competing = {("b", "R"): ("d", "L"), ("d", "L"): ("b", "R")}
    score = {IDS: {"decision": "candidate", "posterior": .99, "new_joins": 0}}
    assert accept_paths(score, competing) == competing
    assert score[IDS]["decision"] == "competing_join"
    score = {IDS: {"decision": "candidate", "posterior": .99, "new_joins": 0}}
    assert accept_paths(score, {}) == {
        ("a", "R"): ("b", "L"), ("b", "L"): ("a", "R"),
        ("b", "R"): ("c", "L"), ("c", "L"): ("b", "R"),
    }
    assert score[IDS]["new_joins"] == 2
