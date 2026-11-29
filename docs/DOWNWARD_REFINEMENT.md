# Boundary refinement

TreeSynteny starts from the block intervals produced by upward reconciliation. The finalizer splits those intervals wherever a boundary from an accepted correspondence requires a cut. The block-aware command-line policy finalizes automatically. For earlier traversal policies, add `--downward-refinement` or run `refine-downward` on a compatible completed run.

## Exact closure across the tree

Each existing block endpoint starts a cut. The finalizer maps cuts through exact components in both directions where a destination block covers the coordinate. For a parent cut `p`, its child image is `child_start + (p - parent_start)` on a forward component and `child_end - (p - parent_start)` on a reverse component. A cut in a gap has no image through that gap. Alignment component endpoints become cuts when they coincide with a block boundary or receive a cut through an accepted component.

New cuts enter the same search as the initial endpoints. For example, a cut at parent position 50 maps to child position 50. If an independent accepted copy maps that same child position to parent position 250, the latter also becomes a cut. The search stops when all images are present. The coordinates are discrete and cuts remain inside existing blocks.

Competing placement hypotheses are retained as unresolved evidence. They can have diagnostic breakpoint images and do not impose the guaranteed partition. Known copy tracks keep their identities. Each refined piece records its original block, and exact edge support is clipped in both coordinate systems. The finalizer verifies that accepted support has corresponding cuts and that splitting conserves each input block's span.

## Compact ancestry and exports

Both ancestry modes use immediate reconciliation links. Explicit checkpoints also carry projected extant occurrences. Compact checkpoints retain an empty internal leaf occurrence table and reconstruct only the queried ancestry or the requested export. Finalized block IDs work with `query-descendants`.

The finalized `downward/` package contains split lineage and breakpoint events per node, plus global family definitions, local pieces, exact edge support, unresolved hypotheses, and missing mappings. See [reconciliation outputs](RECONCILIATION.md) for table meanings.

## Checkpoint identity

The upward schema is 0.12.0. The finalized schema and policy are both version 5. In block-aware mode, local support changes supply additional boundary seeds, and each finalized piece is classified from the clipped spatial evidence. The lineage keeps its original coarse classification. Family links require eligible pieces at both endpoints and connected exact support. The manifest records tree and node-map hashes, every input node manifest hash, and checksums for the completed outputs. Resume rejects incompatible or changed packages. Refinement reads immutable upward files and installs the finalized package atomically.
