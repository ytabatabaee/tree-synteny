# Checkpoint Schema

The current upward schema is 0.14.0 and the current finalized schema is 7. Replay earlier runs from their saved inputs in a new output directory. See [reconciliation outputs](RECONCILIATION.md) for the finalized tables.

Each completed node package is written under `nodes/<node_id>/`:

```text
blocks.tsv
node_occurrences.tsv
ancestry_links.tsv
leaf_occurrences.tsv
atomic_intervals.tsv
provenance.tsv
conflicts.tsv
left_edge_runs.tsv
right_edge_runs.tsv
left_unmapped_edge_evidence.tsv
right_unmapped_edge_evidence.tsv
merge_decisions.tsv
close_unmerged_pairs.tsv
summary.json
manifest.json
COMPLETE
```

Leaf packages contain `blocks.tsv`, `node_occurrences.tsv`,
`leaf_occurrences.tsv`, `parent_edge_runs.tsv`, `raw_halsynteny.psl`,
`provenance.json`, `summary.json`, `manifest.json`, and `COMPLETE` when
`--leaf-init halsynteny` is selected.

With [compact workflow output](HAL_WORKFLOW.md#output), node packages omit
`atomic_intervals.tsv`, `provenance.tsv`, `conflicts.tsv`,
`merge_decisions.tsv`, and `close_unmerged_pairs.tsv`. Edge tables may be
hard links to the equivalent saved inputs. Treat checkpoint files as immutable.

`blocks.tsv` stores `NodeBlock` rows in the current node's HAL coordinates.
`node_occurrences.tsv` stores represented intervals in the current node.
`leaf_occurrences.tsv` stores descendant extant intervals plus the current-node
interval each occurrence covers. Edge-run files store strict child-to-parent
`EdgeMappingRun` rows and are compatible with the v0.2 parent-mapped schema
through an adapter. Unmapped edge-evidence files store child intervals with no
known parent coordinates; these rows are provenance and unresolved evidence, not
atomic parent intervals.

`manifest.json` records package version, schema version, node and child IDs, HAL
genome names, tree and node-map checksums, leaf seed and extraction input
identity, child checkpoint checksums, parameters, extraction backend, tool
versions, output checksums, warnings, and unresolved conflict counts.

Outputs are written to a temporary directory and atomically renamed. `COMPLETE`
is written only after all outputs and the manifest exist. Replacement of an
existing checkpoint first moves the old checkpoint to a sibling backup, then
moves the new checkpoint into place, and restores the backup if replacement
fails.

Resume reuses a checkpoint only when `COMPLETE` exists, the schema version
matches, parameters match, the run identity matches, current child manifest
checksums match, and every output checksum validates. The run identity includes
the normalized guide tree, node-map TSV, leaf seed TSV, backend selection, fake
mapping TSV or HAL identity, HAL tool identity when applicable, raw PSL and
normalized mapping checksums, and reconciliation settings. Automatic leaf
initialization records the exact executable, version, command, parameters,
logical edge names, and HAL genome names. Changed inputs fail with an explicit
stale-checkpoint error instead of silently reusing outputs.

`--force-node X` recomputes `X` and every ancestor of `X`. Unrelated sibling
subtrees remain eligible for validated reuse. Leaf checkpoints are validated the
same way as internal checkpoints; changed leaf seed files invalidate the leaf and
therefore every affected ancestor.

## Nonspatial unmapped evidence

`left_unmapped_edge_evidence.tsv` and `right_unmapped_edge_evidence.tsv` contain
child intervals that did not receive a parent location. These records are counted
in `summary.json` and represented in the manifest as unresolved edge evidence.
They do not have parent-coordinate columns, do not create atomic parent
intervals, and do not become spatial occurrences at later ancestors under the
current implementation.

This behavior avoids fabricating coordinates. It also means unresolved unmapped
regions are not yet carried upward in a lineage-level nonspatial table. Absence
from a later spatial block table must not be interpreted as biological absence.

The `hal-psl-piecewise` backend has a distinct edge schema and status-policy
identity. Its provenance records per-input-block PSL record counts, raw and
normalized component counts, distinct geometric projections, source-atom
counts, covered and uncovered bases, overlap and chromosome/orientation/order
boundary diagnostics, raw outcome, effective status, inherited-barrier reason,
and current-edge barrier reason. Piecewise edge schema version 4 records an
optional `projection_copy_id` for the structural track of a raw unique
placement. An inherited barrier can therefore keep its empty biological
`copy_id` without cutting the structural track. Status policy version 3
continues to summarize the exact local evidence per input occurrence.

## Finalized outputs

Upward schema 0.14.0 records the reconciliation semantics, gap policy, and each saved input identity, including edge shards. Block-aware nodes store structural `projection_segments.tsv` independently of `projection_issues.tsv` and `local_evidence.tsv`. Order witnesses follow established structural copy identity and are stored with the effective copy label for each affected interval. The edge tables retain exact component provenance, including the original saved block ID when the current block ID differs. Both ancestry modes store immediate component links in `ancestry_links.tsv`. Internal compact `leaf_occurrences.tsv` tables have headers only.

The `downward/` package uses schema and policy 7. It stores separate coarse block and family identities, fine pieces and links, and explicit uncertainty masks for block-aware runs. Boundary closure tracks structural and eligibility origins so each finalized partition uses the appropriate cuts. The coarse block table retains upward block IDs, and the fine piece table records coarse block membership. Resume validates the upward inputs and all finalized outputs. See [boundary refinement](DOWNWARD_REFINEMENT.md).
