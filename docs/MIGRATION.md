# Migration and experimental workflows

The distribution, primary command, and Python import are now `tree-synteny`, `tree-synteny`, and `tree_synteny`. The `hal-multisynteny` command and `hal_multisynteny` imports delegate to the same implementation. Build tools continue to use the upstream names `halLiftover`, `halAlignedExtract`, and `halSynteny`.

Rebuild checkpoints in a new output directory. Upward schema 0.9.0 adds immediate ancestry links to explicit runs. Downward schema 2 uses bidirectional closure over accepted evidence. Resume checks the input identity and artifact checksums before reusing a checkpoint.

The [previous workflow reference](LEGACY_WORKFLOWS.md) describes the experimental atom, anchor, HAL diagnostic, and visualization routes. Current commands use the new CLI name. The [audit history](REAL_DATA_AUDIT.md) and [halSynteny baseline](HALSYNTENY_BASELINE.md) remain available for interpreting archived runs.

The reconciliation audit was checked against the local source including the changes after commit `f5ef0f6`. The saved Anc3 adapter provided the design for grouping supplied blocks separately from exact paired support. Frozen experiment outputs retain their original commands and manifests.
