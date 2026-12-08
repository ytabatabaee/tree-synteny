import json
from dataclasses import replace
from itertools import permutations

import pytest
from test_psl_piecewise import _extractor, _psl

from tree_synteny.cli import main
from tree_synteny.extract import ExtractionError
from tree_synteny.hal import HalPreflightError
from tree_synteny.io import write_parent_runs
from tree_synteny.models import NodeBlock, ParentMappedRun
from tree_synteny.polytomy import reconcile_polytomy
from tree_synteny.polytomy_projection import project_polytomy_child


def mapped(child, lo, hi, *, block="B", species=None, source_start=None, strand="+"):
    start = lo if source_start is None else source_start
    return ParentMappedRun(
        child_node=child, child_block_id=block, child_occurrence_id="occ", species=species or child,
        chrom="child_chr", start=start, end=start + hi - lo, parent_node="P", parent_chrom="chr1",
        parent_start=lo, parent_end=hi, strand=strand, copy_id="1", status="unique",
        source_anchor_id=f"{child}/{species}/{block}/{lo}",
    )


def test_permutations_preserve_unknown_children_and_do_not_count_descendants_twice():
    rows = {
        "A": [mapped("A", 0, 20, species="A1"), mapped("A", 0, 20, species="A2")],
        "B": [mapped("B", 0, 10), mapped("B", 10, 20)],
        "C": [],
    }
    expected = reconcile_polytomy(rows, parent_node="P")
    for siblings in permutations(rows):
        assert reconcile_polytomy({child: rows[child][::-1] for child in siblings}, parent_node="P") == expected
    block, = expected["blocks"]
    assert block["aligned_bp"] == 20
    assert block["child_support"]["A"]["aligned_bp"] == 20
    assert block["child_support"]["C"] == {"state": "unknown", "aligned_bp": 0, "conflicts": []}
    boundary, = expected["boundaries"]
    assert boundary["supporting_children"] == ["A", "B"]
    assert boundary["decision"] == "join"


def test_known_child_contradiction_across_unknown_region_blocks_join():
    result = reconcile_polytomy({
        "A": [mapped("A", 0, 30)], "B": [mapped("B", 0, 30)],
        "C": [mapped("C", 0, 10, block="first"), mapped("C", 20, 30, block="different")],
    }, parent_node="P")
    assert [(block["start"], block["end"]) for block in result["blocks"]] == [(0, 20), (20, 30)]
    first, second = result["boundaries"]
    assert first["decision"] == "join"
    assert second["supporting_children"] == ["A", "B"]
    assert second["decision"] == "split"
    assert "child_block_change" in second["blocking_children"]["C"]


def test_gap_policy_and_exact_component_coverage_on_reverse_strand():
    rows = {
        "A": [mapped("A", 0, 10, source_start=40, strand="-"),
              mapped("A", 20, 30, source_start=20, strand="-")],
        "B": [mapped("B", 0, 5)], "C": [mapped("C", 25, 30)],
    }
    result = reconcile_polytomy(rows, parent_node="P")
    block, = result["blocks"]
    assert (block["start"], block["end"], block["aligned_bp"]) == (0, 30, 20)
    assert [(row["parent_start"], row["parent_end"], row["start"], row["end"], row["strand"])
            for row in block["components"] if row["child_node"] == "A"] == [
        (0, 10, 40, 50, "-"), (20, 30, 20, 30, "-"),
    ]
    bounded = reconcile_polytomy(rows, parent_node="P", block_gap_policy="bounded",
                                 max_merge_gap=5, max_child_gap=5)
    assert [(block["start"], block["end"]) for block in bounded["blocks"]] == [(0, 10), (20, 30)]


def test_orientation_switch_splits_even_with_the_same_source_block():
    result = reconcile_polytomy({
        "A": [mapped("A", 0, 20)], "B": [mapped("B", 0, 20)],
        "C": [mapped("C", 0, 10), mapped("C", 10, 20, strand="-")],
    }, parent_node="P")
    assert len(result["blocks"]) == 2
    boundary, = result["boundaries"]
    assert boundary["supporting_children"] == ["A", "B"]
    assert boundary["blocking_children"] == {"C": ["projection_segment_change"]}


def test_projection_conflict_and_inherited_copy_uncertainty_survive():
    placed_twice = [mapped("C", 0, 10, source_start=100), mapped("C", 10, 20, source_start=100)]
    uncertain = replace(mapped("C", 20, 30), inherited_barrier_status="duplicated")
    result = reconcile_polytomy({
        "A": [mapped("A", 0, 30)], "B": [], "C": [*placed_twice, uncertain],
    }, parent_node="P")
    assert len(result["blocks"]) == 3
    for block in result["blocks"]:
        assert block["child_support"]["C"]["state"] == "uncertain"
        assert block["child_support"]["C"]["aligned_bp"] == 0
        assert block["aligned_bp"] == 10
        assert not next(row for row in block["components"] if row["child_node"] == "C")["eligible"]
    assert "competing_placement" in result["blocks"][0]["child_support"]["C"]["conflicts"]
    assert "duplicated" in result["blocks"][2]["child_support"]["C"]["conflicts"]


def test_nonoverlapping_child_evidence_needs_a_continuing_projection():
    result = reconcile_polytomy({
        "A": [mapped("A", 0, 10)], "B": [mapped("B", 10, 20)],
        "C": [replace(mapped("C", 0, 20), status="unaligned")],
    }, parent_node="P")
    assert len(result["blocks"]) == 2
    boundary, = result["boundaries"]
    assert boundary["reason"] == "no_continuing_projection"
    assert boundary["blocking_children"] == {}
    assert result["blocks"][0]["child_support"]["C"]["state"] == "unknown"


def test_pilot_cli_uses_saved_runs_and_requires_the_parent_identity(tmp_path, capsys):
    a, b, c, output = (tmp_path / name for name in ("a.tsv", "b.tsv", "c.tsv", "polytomy.json"))
    write_parent_runs(a, [mapped("A", 0, 18)])
    write_parent_runs(b, [mapped("B", 0, 18)])
    write_parent_runs(c, [])
    args = ["reconcile-polytomy", "--parent-node", "P", "--child-runs", "A", str(a),
            "--child-runs", "B", str(b), "--child-runs", "C", str(c), "--output", str(output)]
    assert main(args) == 0
    saved = json.loads(output.read_text())
    assert saved["children"] == ["A", "B", "C"] and saved["blocks"][0]["aligned_bp"] == 18
    write_parent_runs(b, [replace(mapped("B", 0, 18), parent_node="other")])
    with pytest.raises(SystemExit) as exc:
        main(args)
    assert exc.value.code == 2
    assert "requested parent node" in capsys.readouterr().err
    assert json.loads(output.read_text()) == saved


def test_direct_ancestral_projection_clips_reverse_component_and_retains_lineage(tmp_path):
    extractor = _extractor(tmp_path, _psl("component000000001", 5, 15, 100, 110, "-+") + "\n")
    extractor.parent_map.update({"P": "G", "sibling": "G"})
    source = replace(mapped("Q", 10, 20, source_start=5), chrom="chrQ", component_id="old-component",
                     source_block_id="old-block", fragment_id="original", inherited_barrier_status="duplicated")
    with pytest.raises(ExtractionError, match="not a direct HAL"):
        extractor.extract("Q", "G", "Q", "G", [NodeBlock("block", "Q", "chrQ", 5, 15)])
    with pytest.raises(HalPreflightError, match="not a strict HAL ancestor"):
        project_polytomy_child(extractor, [source], child="Q", ancestor="sibling")
    mapped_rows, lift, report = project_polytomy_child(
        extractor, [source], child="Q", ancestor="G", parent_region=("chrP", 103, 108),
    )
    projected, = mapped_rows
    assert report["ancestral_path"] == ("Q", "P", "G")
    assert lift.commands[0][-4:] == ("Q", "child.bed", "G", "parent.psl")
    assert (projected.start, projected.end, projected.parent_start, projected.parent_end, projected.strand) == (
        7, 12, 103, 108, "-",
    )
    assert projected.child_block_id == source.child_block_id
    assert projected.child_occurrence_id == source.child_occurrence_id
    assert projected.component_id == "old-component" and projected.source_block_id == "old-block"
    assert projected.inherited_barrier_status == projected.status == "duplicated"
    assert projected.source_anchor_id == source.source_anchor_id and "original" in projected.fragment_id
