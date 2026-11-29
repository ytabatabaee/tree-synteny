# Input formats and reconciliation

## Exact mappings and supplied blocks

Coordinates are zero-based and half-open. Each exact run has equal child and parent lengths. The strand describes the child relative to the parent. PSL and ChainNet import preserve paired components, supplied block membership, and source provenance. For ChainNet, the source chain query is the child and its target is the parent. Use `net_side` to choose which axis the net file indexes. A nested fill has its own identity, containing fill, and gap coordinates.

For a single node, `reconcile-node` accepts `--left-runs` and `--right-runs` as [parent-run TSVs](#parent-run-tsv). Each side can instead use `--left-source` or `--right-source` with a JSON descriptor. For `run-tree --backend saved --saved-edges edges.json`, use descriptors in an `edges` array. Paths are relative to the descriptor or manifest.

```json
{
  "edges": [
    {"child": "A", "parent": "n1", "format": "psl", "path": "A-to-n1.psl"},
    {"child": "B", "parent": "n1", "format": "chain-net",
     "chains": "B-to-n1.chain", "path": "B.net", "net_side": "query"},
    {"child": "n1", "parent": "root", "format": "edge-tsv", "path": "n1-to-root.tsv"}
  ]
}
```

Use one descriptor for every edge in your tree. An `edge-tsv` descriptor accepts either a single `path` or a `paths` list of TSV shards. Include each observation once. The complete logical edge is assembled before projection analysis, even if its rows are stored by chromosome. With `--leaf-init saved`, leaf descriptors need PSL or ChainNet block groupings. With supplied leaf seeds, the saved mapping coordinates are clipped to those seeds. At an internal node, the current blocks determine the clipping geometry. The original saved block is recorded as `source_block_id`, and inherited-state slices have a separate `fragment_id`.

Use `--copy-id-scope local` for edge-local copy labels. Use `--copy-id-scope global` only when corresponding copies across children have been established. Multiple placements of the same interval can be represented by hypothesis IDs instead of copy IDs. Block-aware analysis keeps the supplied hypothesis and observation IDs and scopes them to their original edge and occurrence.

An unknown-copy placement can compete with compatible known tracks from the same original occurrence. Conflicts affect the exact overlapping intervals, and an intervening unknown placement can separate the flanks of a known track. Distinct established copies remain separate. Mapping normalization keeps original copy and anchor labels and records newly detected uncertainty in current-edge barrier fields.

## Parent-run TSV

Each row describes one child's occurrence and its placement in the parent. The [child A example](../examples/childA.to_parent.tsv) shows the required tab-separated header.

- Child occurrence and coordinates — `child_node`, `child_block_id`, `child_occurrence_id`, `species`, `chrom`, `start`, `end`
- Parent placement — `parent_node`, `parent_chrom`, `parent_start`, `parent_end`, `strand`
- Placement evidence — `copy_id`, `status`, `source_anchor_id`

The status values are `unique`, `duplicated`, `ambiguous`, and `unaligned`. The reader also accepts the historical spelling `unmapped`.

For the separate single-ancestor `build` command, use an [alignment-run TSV](../examples/alignment_runs.tsv). Check it with `tree-synteny validate --runs alignment_runs.tsv` before building.

## Spans and support

Block-aware reconciliation processes each occurrence in source-coordinate order on its source sequence. A sequence change or a uniquely mapped strand change ends a projection segment. Returning to the earlier sequence or strand starts a new segment. Locally collinear portions remain eligible for support. A constant duplication conflict or unresolved hypothesis can still occupy one coarse block across many exact components. `projection_segments.tsv` records structural spans and separate segment IDs. `projection_issues.tsv` records the exact footprints of competing placements, target reuse, and implicated disjoint order reversals, using the original occurrence identities. Fine conflicts remain in `conflicts.tsv` when the surrounding block is coalesced.

Both `reconcile-node` and block-aware `run-tree` default to `--block-gap-policy inherited`. Compatible parts of the same supplied block can remain grouped across internal gaps of any length. Use `--block-gap-policy bounded --max-merge-gap 5000 --max-child-gap 5000` to refine those internal gaps using both limits in base pairs. A gap over either limit splits the track. Distinct source blocks keep their own boundaries under both settings. The legacy reconciliation policies keep their existing atomic and chaining rules.

The working halSynteny baseline uses `--hal-synteny-min-block-size 5000 --hal-synteny-max-anchor-distance 5000` for tree runs that initialize leaf blocks with halSynteny. Those parameters control the upstream alignment-block generator. The block gap policy controls reconciliation of the supplied output.

The single-node result reports coarse blocks in `*.blocks.tsv` and their size-filtered subset in `*.final_blocks.tsv`. It records exact components in `*.left_mapping_evidence.tsv` and `*.right_mapping_evidence.tsv`, covered atomic intervals in `*.atomic_intervals.tsv`, and segments covered by neither side inside a coarse block in `*.parent_gaps.tsv`. Tree checkpoints record the same evidence in the edge run, atomic interval, conflict, and parent gap tables. The summaries count coarse blocks and atomic evidence intervals separately. Short components remain available for descendant projection even when a block falls below the final size filter.

Tree runs using the block-aware policy finalize automatically. `--downward-refinement` requests finalization for the historical traversal policies. Checkpointed `local_evidence.tsv` records the classification and status of covered atomic intervals. Its eligibility transitions seed boundary closure along with the structural block boundaries. Final pieces use the evidence intersecting their own coordinates. Exact competing placements remain visible and contribute possible rather than guaranteed cuts. Saved mappings and piecewise HAL PSL projection can narrow uncertainty from a coarse child summary where checkpointed spatial evidence establishes local status. The piecewise backend determines current-edge ambiguity independently and generates hypotheses for current-edge alternatives. Uncovered regions and explicit inherited statuses retain their conservative scope. Explicit and compact ancestry project through the same component links.

## Global output

- `families.tsv` groups finalized pieces by connected accepted correspondences. Clade-restricted families have an anchor below the root. The size annotation uses the largest span among the highest pieces.
- `pieces.tsv` contains local coordinates, original block IDs, family membership, anchor status, and each piece's evidence-based eligibility.
- `edge_support.tsv` gives exact child and parent coordinate pairs. The `family_link` column reflects eligibility at both finalized endpoints and the shared-support connectivity check. `unresolved.tsv` retains uncertain edge coordinates, supplied hypotheses, and placement barriers. `unmapped.tsv` records lack of mapping evidence.
- `export-descendants` streams extant coordinates and strand relative to each highest family piece. An occurrence may have several exact runs. A family spanning distinct copy tracks may have more than one highest piece.

A family definition reflects accepted coordinate correspondence. The output distinguishes unavailable projections from biological absence and records ambiguity for interpretation.

## Remaining research questions

The block-aware policy makes local grouping decisions under a specified tree and the supplied mapping identities. Its biological accuracy, ambiguity calibration, and whole-genome scaling require further evaluation.

## Replay a saved Anc2 run

Use the original tree, node map, leaf seeds, and complete saved edge manifest.
Use a new output directory so the previous audit remains available for comparison.
Run this from an environment with TreeSynteny installed from the updated checkout.

```sh
tree-synteny run-tree \
  --backend saved --reconciliation-policy block-aware \
  --tree "$ANC2_AUDIT/tree.nwk" --node-map "$ANC2_AUDIT/node-map.tsv" \
  --leaf-blocks "$ANC2_AUDIT/leaf-blocks" --saved-edges "$ANC2_AUDIT/edges.json" \
  --output-dir "$ANC2_AUDIT/replay-local-projections"
```

Set `ANC2_AUDIT` to the saved input directory and use its actual filenames.
Reuse the earlier audit's copy scope and gap policy when comparing runs.
