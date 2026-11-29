import json

import pytest

from tree_synteny.visualize import (
    joined_details,
    load_run,
    region_summary,
    render_html,
    select_objects,
    select_region,
)


def _run(tmp_path):
    node = tmp_path / "nodes" / "root"
    node.mkdir(parents=True)
    (node / "blocks.tsv").write_text(
        "block_id\tnode\tchrom\tstart\tend\tclassification\tmapping_status\n"
        "b1\troot\tchr1\t0\t10\tshared_consistent\tunique\n"
        "b2\troot\tchr1\t20\t30\tleft_only\tambiguous\n"
    )
    (node / "atomic_intervals.tsv").write_text(
        "atomic_interval_id\tparent_node\tparent_chrom\tparent_start\tparent_end\tclassification\n"
        "a1\troot\tchr1\t0\t10\tshared_consistent\n"
    )
    (node / "manifest.json").write_text(json.dumps({"children": ["A", "B"]}))
    return tmp_path


def test_loader_region_half_open_and_limit(tmp_path):
    model = load_run(_run(tmp_path), "root")
    assert select_region(model, "chr1", 10, 20)["blocks"] == []
    with pytest.raises(ValueError, match="exceeds loaded extent"):
        select_region(model, "chr1", 0, 31)
    with pytest.raises(ValueError, match="max-blocks"):
        select_region(model, "chr1", 0, 30, max_blocks=1)


def test_render_is_deterministic_and_escapes(tmp_path):
    model = load_run(_run(tmp_path), "root")
    region = select_region(model, "chr1", 0, 30)
    one, two = tmp_path / "one.html", tmp_path / "two.html"
    render_html(model, region, one)
    render_html(model, region, two)
    assert one.read_bytes() == two.read_bytes()
    assert "shared_consistent" in one.read_text()
    assert "onclick" not in one.read_text()


def test_all_object_types_count_toward_limit_and_hostile_text_is_data(tmp_path):
    root = _run(tmp_path)
    node = root / "nodes" / "root"
    text = (node / "blocks.tsv").read_text().replace("b1", "</script><script>alert('x')")
    (node / "blocks.tsv").write_text(text)
    model = load_run(root, "root")
    with pytest.raises(ValueError, match="rendered objects"):
        select_region(model, "chr1", 0, 30, max_blocks=1)
    region = select_region(model, "chr1", 0, 30, max_blocks=100)
    out = tmp_path / "hostile.html"
    render_html(model, region, out)
    page = out.read_text()
    assert "\\u003c/script\\u003e" in page


def test_single_chromosome_and_automatic_preview_are_explicit(tmp_path):
    model = load_run(_run(tmp_path), "root")
    region = select_region(model)
    assert region["automatic"] is True
    assert region["chrom"] == "chr1"
    assert region["start"] >= 0 and region["end"] <= 30


def test_lineage_split_count_uses_records_not_block_id(tmp_path):
    model = load_run(_run(tmp_path), "root")
    model["lineage"] = [
        {"original_block_id": "b1", "block_id": "desc-a"},
        {"original_block_id": "b1", "block_id": "desc-b"},
    ]
    from tree_synteny.visualize import _summary
    assert _summary(model)["split_blocks"] == 1


def test_representative_fixture_has_joined_evidence():
    from pathlib import Path
    model = load_run(Path("tests/fixtures/visualization"), "root")
    region = select_region(model, "chr1", 0, 260, max_blocks=1000)
    assert {r["mapping_status"] for r in model["mappings"]} == {"unique", "duplicated", "ambiguous", "unaligned"}
    assert len(region["objects"]["occurrences"]) == 4
    assert len(region["objects"]["boundaries"]) == 3
    assert len(select_objects(model, region, "upward", "atomic")) == 3
    assert len(select_objects(model, region, "upward", "merged")) == 3
    assert len(select_objects(model, region, "downward", "merged")) == 2
    with pytest.raises(ValueError, match="downward atomic"):
        select_objects(model, region, "downward", "atomic")
    detail = joined_details(model, model["blocks"][0])
    assert detail["left_mappings"] and detail["right_mappings"]
    assert detail["merge_decisions"] and detail["conflicts"] == []
    assert detail["lineage"] and detail["downward_descendants"]
    summary = region_summary(model, region)
    assert summary["atomic_intervals"] == 3 and summary["downward_blocks"] == 2
