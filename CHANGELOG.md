# Changelog

## 0.5.0

- Renamed the tool to TreeSynteny and retained CLI and import compatibility.
- Added block-aware saved PSL and ChainNet inputs, exact compact ancestry links, and finalized global family exports.
- Added boundary closure over accepted edges and separate unresolved mapping evidence. Upward schema is now 0.9.0 and finalized schema is 2.

## Next validation milestone - Unreleased

- Audit preserved Palaeognathae direct-edge PSL multiplicity, source atom coverage,
  same-target overlaps, chromosome/orientation/order boundaries and exact duplicate
  rows/geometries without HAL execution. Record unavailable inherited sample state.
- Enforce upward common refinement in the tree runner and add optional versioned
  split-only downward refinement using stored runs, all unresolved hypotheses,
  breakpoint origins, copy/component/barrier provenance, conservation checks,
  deterministic output, statistics and checksum-validated resume. Upward schema
  0.8.0 rejects legacy merging checkpoints; downward schema/policy are version 1.

- Add experimental all-edge `hal-synteny-overlay`: exact clipping of existing
  child blocks against audited normalized halSynteny components, independent
  chain/copy identities, chain-boundary and gap barriers, inherited status
  propagation, uncovered intervals, and block-based outcome statistics.
  Reuse automatic leaf edge computations, avoid halLiftover entirely, and bump
  checkpoint schema to 0.7.0. Add bounded backend comparison tooling.
- Preserve inherited duplication and ambiguity across conservative PSL edges,
  separating raw outcomes from effective states and retaining barrier reasons.
  Enforce barriers with explicit runtime checks, preserve known leaf copies,
  handle empty extraction without HAL execution, and bump checkpoint schema to
  0.6.0 (PSL edge schema 2, status policy 1).
- Add the explicit experimental `hal-psl-conservative` direct-edge backend,
  sharing the audited DNA PSL parser. Preserve all multi-record hypotheses as
  ambiguous spatial barriers without assigning biological copy IDs or tracks.
- Add raw PSL/checksummed edge provenance, parser/tool resume identity,
  checkpoint schema 0.5.0, and a bounded synthetic six-block/four-leaf HAL pilot.

- Add direct `halSynteny` leaf initialization with strict PSL fragment parsing,
  deterministic local chain IDs, preserved alternatives, raw provenance, and
  constrained `halLiftover` continuation for internal nodes.
- Add node-level fragmentation statistics, structured merge decisions, close
  unmerged diagnostics, and deterministic postorder tree-wide reports.
- Add a JSON-configured real-data direct-edge liftover audit workflow with planning, deterministic sampling, batched execution, aggregation, and provisional readiness reporting.
- Add audit workflow tests with fake HAL executables covering config validation, direct-edge validation, sampling determinism, batching/resume identity, aggregation reconciliation, base-weighted fractions, and readiness classification.
- Add GitHub Actions CI for Python 3.10, 3.11, and 3.12, plus a dedicated HAL
  integration job that builds the tiny fixture and runs HAL-marked tests.
- Add reproducible tiny-HAL fixture sources, a fixture builder, local integration
  smoke script, and manifest-driven real-HAL tests.
- Add `audit-liftover` to classify raw `halLiftover` BED output as full-length,
  multi-mapping, unmapped, split, length-changed, or invalid while preserving
  raw fragments.
- Make the fake backend semantically match the HAL backend by emitting explicit
  unmapped evidence for missing block rows and rejecting unknown, duplicate, or
  contradictory requested-edge rows.
- Document current real-HAL limitations: split/gapped BED6 output is audited but
  not reconstructed, missing mapping is not absence, and the tiny fixture does
  not prove VGP-scale readiness or MAF2Synteny replacement.
- Add fixture-driven expected results for the tiny-HAL integration tests, including exact audit categories, block contents, inversion propagation, and the nonspatial lifecycle of unmapped evidence.
- Harden `audit-liftover` invalid-output handling so unknown block IDs fail and known malformed rows are preserved as explicit invalid diagnostics.

## 0.3.1 - 2026-09-30

- Separate logical guide-tree node IDs from HAL genome names during extraction;
  `halLiftover` now receives HAL names while edge outputs keep logical IDs.
- Run HAL preflight before real extraction and checkpoint mutation, validating
  required genomes and direct child-to-parent HAL ancestry from the node map.
- Represent unmapped child intervals as nonspatial `UnmappedEdgeEvidence`
  instead of fabricating parent coordinates.
- Classify `halLiftover` BED output conservatively: exact single mappings are
  unique, distinct full-length alternatives are duplicated, identical repeats
  collapse, and shorter/gapped rows fail until a richer HAL API backend is
  available.
- Compose descendant orientation across tree levels and strengthen split,
  inversion, and propagation invariants in tests.
- Make checkpoint reuse content-addressed across leaf seeds, fake mappings, HAL
  identity, tree and node-map checksums, backend settings, reconciliation
  parameters, child manifests, schema version, and output checksums.
- Validate existing leaf checkpoints, narrow `--force-node` recomputation to the
  forced node and its ancestors, and replace checkpoints through a backup-backed
  atomic swap.
- Stream file hashing in bounded memory and make `hal-info` sequence statistics
  optional through `--metadata-level basic|sequences`.
- Add optional `pytest.mark.hal` coverage that skips cleanly when real HAL tools
  are absent.

## 0.3.0 - 2026-09-30

- Add explicit node-block, node-occurrence, leaf-occurrence, and edge-mapping
  models so internal HAL coordinates are not conflated with extant leaf
  occurrences.
- Add rooted binary Newick parsing, node-map validation, normalized traversal
  plans, and deterministic unnamed internal-node IDs.
- Add HAL preflight metadata inspection and a guarded HAL edge backend using
  batched direct `halLiftover` BED extraction.
- Add a deterministic fake edge backend for tests and examples.
- Add a checkpointed bottom-up tree runner with atomic node packages, manifests,
  checksums, resume, forced-node recomputation, and dry-run plans.
- Add supplied leaf seed-block initialization and descendant leaf-occurrence
  propagation through splits and merges.
- Add the fake four-leaf pilot example and architecture, HAL extraction,
  checkpoint schema, and pilot protocol documentation.
- Keep v0.2 single-node reconciliation TSVs and CLI behavior available.

## 0.2.0 - 2026-09-18

- Add deterministic single-node reconciliation over two parent-mapped child systems.
- Emit exact atomic intervals, parent blocks, conflicts, and complete child provenance.
- Add conservative collinearity-aware merging with bounded boundary tolerance.
- Preserve duplicated alternatives, default copy-ID comparison to local scope, and distinguish ambiguous or unaligned evidence from absence.
- Treat records from different species as taxon support rather than duplicate
  copies; duplication detection now operates within species/occurrence/copy
  tracks.
- Clarify that local copy IDs do not establish cross-child orthology, while
  global copy-family labels may repeat across species and resolve only under
  the documented conservative policy.
- Project occurrence coordinates onto the represented parent interval and mark partial coverage explicitly.
- Treat filtered evidence-bearing atoms as hard merge barriers.
- Add parent-run validation, input checksums, guide-tree metadata, and status summaries.
- Add multi-species reconciliation regressions and release-integrity checks for
  docs, workflow, CLI copy-scope documentation, and version metadata.
- Document guide-tree bias and unresolved [`halSynteny` consistency questions](docs/HALSYNTENY_CONSISTENCY.md).

## 0.1.0 - 2026-09-16

- Add a deterministic ancestral-coordinate block builder.
- Preserve orientation, copy identity, and mapping status.
- Emit block and occurrence tables compatible with downstream evaluation.
- Add validation, a command-line interface, synthetic data, and tests.
