# Boundary refinement

TreeSynteny starts from the block intervals produced by upward reconciliation. The finalizer splits those intervals wherever a boundary from an accepted correspondence requires a cut. The block-aware command-line policy finalizes automatically. For earlier traversal policies, add `--downward-refinement` or run `refine-downward` on a compatible completed run.

## Exact closure across the tree

Each existing block endpoint starts a cut. The finalizer maps cuts through exact components in both directions where a destination block covers the coordinate. For a parent cut `p`, its child image is `child_start + (p - parent_start)` on a forward component and `child_end - (p - parent_start)` on a reverse component. A cut in a gap has no image through that gap. Alignment component endpoints become cuts when they coincide with a block boundary or receive a cut through an accepted component.

New cuts enter the same search as the initial endpoints. For example, a cut at parent position 50 maps to child position 50. If an independent accepted copy maps that same child position to parent position 250, the latter also becomes a cut. The search stops when all images are present. The coordinates are discrete and cuts remain inside existing blocks.

Competing placement hypotheses are retained as unresolved evidence. They can have diagnostic breakpoint images and do not impose the guaranteed partition. Known copy tracks keep their identities. Each refined piece records its original block, and exact edge support is clipped in both coordinate systems. The finalizer verifies that accepted support has corresponding cuts and that splitting conserves each input block's span.

In block-aware mode, the finalizer tracks the origin of every propagated cut. A cut reachable from an upward block endpoint also splits the coarse partition. For example, if two adjacent blocks from one child align exactly to a single sibling block, the shared boundary splits that sibling's coarse block before family construction. Cuts originating only at local eligibility transitions are used for the fine partition and uncertainty masks. The one-to-one correspondence and exact-support connectivity checks apply to the resulting coarse blocks.

## Compact ancestry and exports

Both ancestry modes use immediate reconciliation links. Explicit checkpoints also carry projected extant occurrences. Compact checkpoints retain an empty internal leaf occurrence table and reconstruct only the queried ancestry or the requested export. Finalized block IDs work with `query-descendants`.

The finalized `downward/` package contains split lineage and breakpoint events per node, plus global family definitions, local pieces, exact edge support, unresolved hypotheses, and missing mappings. See [reconciliation outputs](RECONCILIATION.md) for table meanings.

Compact finalization closes structural coordinates first, then closes the remaining eligibility boundaries. Each coordinate is visited once and carries one structural flag. Detailed output also tracks individual breakpoint origins for its event audit. Enable `TREE_SYNTENY_MEMORY_LOG=1` to see separate timings and memory measurements for boundary indexing and propagation.

Family construction uses a coordinate index to skip refined pieces outside each aligned span. It stores exact clipped coordinates and row references in a temporary SQLite database beside the output. Finalization streams complete support and unresolved rows into the published checkpoint in their original order. The memory log reports support collection, fine and coarse connectivity, and checkpoint writing separately.

## Checkpoint identity

The upward schema is 0.14.0. The finalized schema and policy are both version 7. Fine pieces are classified from their clipped spatial evidence, and the output records both their upward lineage and their coarse block membership. Finalization checks the upward manifest chain and verifies each required TSV as it reads it for the first time. Resume verifies the same input tables and the completed downward outputs.

For a full integrity audit that also covers archived reports and provenance, pass the completed checkpoint directories to `audit-checkpoints`.

```bash
tree-synteny audit-checkpoints run/nodes/* run/downward run/final
```
