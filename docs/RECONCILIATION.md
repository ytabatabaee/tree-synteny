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

Use one descriptor for every edge in your tree. With `--leaf-init saved`, leaf descriptors need PSL or ChainNet block groupings. With supplied leaf seeds, the saved mapping coordinates are clipped to those seeds. At an internal node, every saved format supplies exact edge mappings and the current node blocks provide the grouping. The original identifiers in an internal edge TSV label input evidence.

Use `--copy-id-scope local` for edge-local copy labels. Use `--copy-id-scope global` only when corresponding copies across children have been established. Multiple placements of the same interval can be represented by hypothesis IDs instead of copy IDs. Hypothesis IDs are namespaced by edge.

## Parent-run TSV

Each row describes one child's occurrence and its placement in the parent. The [child A example](../examples/childA.to_parent.tsv) shows the required tab-separated header.

- Child occurrence and coordinates — `child_node`, `child_block_id`, `child_occurrence_id`, `species`, `chrom`, `start`, `end`
- Parent placement — `parent_node`, `parent_chrom`, `parent_start`, `parent_end`, `strand`
- Placement evidence — `copy_id`, `status`, `source_anchor_id`

The status values are `unique`, `duplicated`, `ambiguous`, and `unaligned`. The reader also accepts the historical spelling `unmapped`.

For the separate single-ancestor `build` command, use an [alignment-run TSV](../examples/alignment_runs.tsv). Check it with `tree-synteny validate --runs alignment_runs.tsv` before building.

## Spans and support

Block-aware reconciliation follows the continuity of supplied blocks and their occurrence tracks. A constant duplication conflict or unresolved hypothesis can occupy one coarse block across many exact components. Changes in source block, occurrence, copy or hypothesis identity, inherited mapping state, chromosome, strand, or collinear order can impose coarse boundaries. Fine conflicts remain in `conflicts.tsv` even when the surrounding block is coalesced.

Both `reconcile-node` and block-aware `run-tree` default to `--block-gap-policy inherited`. Compatible parts of the same supplied block can remain grouped across internal gaps of any length. Use `--block-gap-policy bounded --max-merge-gap 5000 --max-child-gap 5000` to refine those internal gaps using both limits in base pairs. A gap over either limit splits the track. Distinct source blocks keep their own boundaries under both settings. The legacy reconciliation policies keep their existing atomic and chaining rules.

The working halSynteny baseline uses `--hal-synteny-min-block-size 5000 --hal-synteny-max-anchor-distance 5000` for tree runs that initialize leaf blocks with halSynteny. Those parameters control the upstream alignment-block generator. The block gap policy controls reconciliation of the supplied output.

The single-node result reports coarse blocks in `*.blocks.tsv` and their size-filtered subset in `*.final_blocks.tsv`. It records exact components in `*.left_mapping_evidence.tsv` and `*.right_mapping_evidence.tsv`, covered atomic intervals in `*.atomic_intervals.tsv`, and segments covered by neither side inside a coarse block in `*.parent_gaps.tsv`. Tree checkpoints record the same evidence in the edge run, atomic interval, conflict, and parent gap tables. The summaries count coarse blocks and atomic evidence intervals separately. Short components remain available for descendant projection even when a block falls below the final size filter.

Tree runs using the block-aware policy finalize automatically. `--downward-refinement` requests finalization for the historical traversal policies. Finalization propagates cuts in both directions until accepted mappings have a consistent partition. Unresolved hypotheses retain their exact evidence and possible boundary images. Accepted mappings contribute guaranteed cuts. Explicit and compact ancestry project through the same immediate component links. Descendant coordinates are limited to the paired bases in those links.

## Global output

- `families.tsv` groups finalized pieces by connected accepted correspondences. Clade-restricted families have an anchor below the root. The size annotation uses the largest span among the highest pieces.
- `pieces.tsv` contains local piece coordinates, original block IDs for split lineage, family membership, and anchor status.
- `edge_support.tsv` gives exact child and parent coordinate pairs. The `family_link` column records whether the support joins two family pieces. In block-aware mode, pieces with unresolved conflicts and child pieces with disconnected support within a coarse parent retain their coordinates without joining families. `unresolved.tsv` gives unresolved edge runs with their hypothesis IDs, and `unmapped.tsv` records lack of mapping evidence.
- `export-descendants` streams extant coordinates and strand relative to each highest family piece. An occurrence may have several exact runs. A family spanning distinct copy tracks may have more than one highest piece.

A family definition reflects accepted coordinate correspondence. The output distinguishes unavailable projections from biological absence and records ambiguity for interpretation.

## Remaining research questions

The block-aware policy makes local grouping decisions under a specified tree and the supplied mapping identities. Its biological accuracy, ambiguity calibration, and whole-genome scaling require further evaluation.
