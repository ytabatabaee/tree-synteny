# Architecture

## Current architecture

The default command-line policy groups exact components by supplied block membership, projects existing blocks through the tree, and finalizes cuts across accepted mappings. See [reconciliation](RECONCILIATION.md) and [boundary refinement](DOWNWARD_REFINEMENT.md).

## Prototype history and experimental backends

Version 0.3.1 was the first HAL-backed bottom-up prototype with a focused
correctness pass before real bird or fish pilots. It keeps the v0.2 single-node
reconciler and adds a tree runner around it.

The central invariant is that node coordinates, edge mappings, and leaf
occurrences are separate records:

- `NodeBlock` is an interval in the current guide-tree node's HAL genome.
- `NodeBlockOccurrence` records the portion of the current node represented by a
  block.
- `LeafOccurrence` records an extant descendant interval plus the current node
  interval it represents.
- `EdgeMappingRun` maps a child `NodeBlock` interval to the direct HAL parent.
- `UnmappedEdgeEvidence` records a child interval that has no known parent
  location. It is provenance and unresolved evidence, not a parent interval.

Internal-node blocks are mapped upward by their internal HAL coordinates. The
runner does not remap every extant leaf occurrence independently. Leaf
occurrences are propagated only after sibling reconciliation determines which
portion of each child block is represented in each parent block.

Guide-tree node IDs and HAL genome names are separate throughout extraction.
Traversal, edge-run tables, manifests, and checkpoint paths use logical node
IDs. HAL subprocess arguments use the HAL genome names supplied by the node map.
Tests deliberately use different logical and HAL names to verify this boundary.

The workflow is:

1. parse a rooted binary Newick tree and node map;
2. initialize leaf checkpoints from supplied seed blocks or direct `halSynteny`;
3. process internal nodes in postorder;
4. extract each child package's `NodeBlock` intervals to the parent;
5. adapt `EdgeMappingRun` rows to the v0.2 parent-mapped reconciliation schema;
6. reconcile siblings;
7. write an atomic node checkpoint with node blocks, leaf occurrences,
   provenance, conflicts, merge decisions, edge runs, and a manifest.

With `--leaf-init halsynteny`, every leaf is run once against its validated
direct HAL parent. PSL chains become deterministic query-side NodeBlocks plus
exact fragment-level edge runs, including duplicate alternatives and raw PSL
provenance. Internal edges continue to use constrained `halLiftover` mapping
of reconciled NodeBlocks. For `n` leaves there are `2n-2` child-to-parent edges
and `2n-1` nodes. The historical common-refinement policy retains every atomic boundary and
is still available by request. Tree-wide postorder outputs are `node_statistics.tsv`,
`node_classifications.tsv`, and `merge_rejection_summary.tsv`; internal
checkpoints also contain `merge_decisions.tsv` and
`close_unmerged_pairs.tsv`. halSynteny transitivity remains unproven.

For the real HAL backend, extraction preflight runs before any node checkpoint is
written or replaced. It verifies that every mapped HAL genome exists and that
each direct child-to-parent guide-tree edge agrees with HAL ancestry. Failed
preflight leaves existing checkpoints untouched.

Only spatial `EdgeMappingRun` rows participate in parent-coordinate atomic
sweeps. Nonspatial unmapped evidence is retained in checkpoint outputs and
summaries, but it does not create an atomic interval and is not interpreted as
biological absence.

Leaf-occurrence orientation is composed across levels: `+` followed by `+` and
`-` followed by `-` become `+`; mixed signs become `-`. This composes the
orientation of the leaf relative to the child node with the orientation of the
child block relative to the parent.

This is a research prototype. Results are guide-tree dependent. HAL alignment
transitivity does not guarantee interval or synteny-chain transitivity. Missing
mapping is not biological absence. Duplication resolution depends on supplied
copy-family information. VGP-scale performance has not been demonstrated, and
this package does not estimate a species tree.

## Current unmapped-evidence lifecycle

Version 0.3.1 does not invent parent coordinates for unmapped child intervals.
When an extractor cannot place a child block in the parent HAL genome, the node
checkpoint records an `UnmappedEdgeEvidence` row for that edge. That record is
nonspatial: it preserves the child node, child block ID, child chromosome,
child coordinates, status, reason, command, and source anchor, but it has no
parent chromosome or parent interval.

Because it has no parent coordinates, unmapped evidence does not participate in
the parent-coordinate atomic sweep, cannot create a spatial `NodeBlock`, and does
not automatically propagate to later ancestors as a block occurrence. This loss
of spatial propagation is an explicit current limitation, not a biological
deletion or absence call.

A future checkpoint schema could add a nonspatial lineage-evidence table that
carries unresolved child evidence upward by node and provenance without placing
it on parent coordinates. That design should remain separate from spatial block
reconciliation unless a later extraction backend supplies valid coordinates.

## Conservative PSL edge backend

`--backend hal-psl-conservative` is an explicit experimental alternative to the
unchanged BED6 `hal` backend. Both use shared HAL-backed-mode detection for tree
preflight and halSynteny leaf initialization. The new adapter independently
checks every requested direct child→parent edge against `halStats --tree`.
It invokes `halLiftover --outPSLWithName` with reconciled child intervals, and
imports the single audited DNA parser from `source_diagnostic.py` (parser version
2). Malformed rows, unknown block IDs, and source-bound mismatches are fatal;
they never become false unaligned outcomes.

Zero records produce nonspatial `UnmappedEdgeEvidence(status=unaligned)`. One
record produces exact component `EdgeMappingRun`s with one stable logical input
occurrence, raw outcome atomwise unique (`unique`), and relative orientation in `strand`. The
effective status also incorporates unresolved inherited evidence below. Query sign,
nullable explicit target sign (empty TSV field when absent), raw strand field,
PSL line number, and component order remain separate provenance fields. No
component spans a source or target gap. Many components do not imply copies.

Multiple records produce spatial runs with status ambiguous and **empty copy
IDs**. `hypothesis_id` identifies an alignment output record, never a biological
copy. IDs are local to an input block/edge and hash normalized record coordinates
and signs; repeated identical rows
receive deterministic suffixes and remain ambiguous. All record components,
including cross-chromosome and opposite-orientation observations, are preserved.
The logical input occurrence remains the same across these hypotheses. IDs and
run ordering do not depend on PSL row order; raw line references necessarily do.

Ambiguous PSL runs enter the sweep as spatial barriers. Existing classification
rules produce ambiguous or complex atoms and existing filtered-atom barriers
prevent bridging even if the ambiguous atom is shorter than the minimum. An
explicit merge-decision guard rejects ambiguous PSL support independently of the
atom label, and an explicit runtime check requires each such retained group to
be a single conflict atom. Hypotheses are excluded from biological occurrence
projection: they cannot become pseudo-adjacent child/leaf tracks or biological
copy counts. Compatible sibling evidence can still be represented in a conflict
block. Such a block retains ambiguous mapping quality; subsequent PSL extraction
also treats previously ambiguous/complex blocks as barriers, even if their next
edge has one record. Provenance separately records the raw per-edge record-count
outcome. There is no attempt to rehabilitate or resolve those blocks.

This intentionally loses usable biological tracks at unresolved loci rather
than selecting an alternative. Conflict blocks remain diagnostics, never normal
resolved blocks. Merge thresholds and the greedy baseline are unchanged. Legacy
non-PSL ambiguous evidence retains its existing behavior.

### Raw outcomes and inherited barriers

`EdgeBlockState` records one outcome per input child block. `raw_mapping_outcome`
describes only the current edge's valid record count. Run `status` is the effective
reconciliation state. `inherited_barrier_status` and `inherited_barrier_reason`
preserve the prior state and its causes; provenance also retains the original
child classification and mapping status. These fields do not resolve copies.

| Current records | Inherited evidence | Raw outcome | Effective status |
| --- | --- | --- | --- |
| 0 | Any | unaligned | unaligned; no spatial run, inherited state retained |
| >1 | Any | ambiguous | ambiguous |
| 1 | ambiguous mapping status, or ambiguous/complex classification | unique | ambiguous |
| 1 | duplicated mapping status, or duplication_conflict classification, without ambiguity | unique | duplicated |
| 1 | None of the above | unique | unique |

Inherited ambiguity takes precedence over duplication. Standalone orientation
and order conflicts do not become inherited duplication/ambiguity barriers;
they retain the existing current-node no-merge behavior. A compound conflict
classified as complex propagates as ambiguous. No historical conflict is
automatically interpreted as duplication.

A single record on an inherited duplicated block maps the current node interval;
it cannot establish which descendant copies are resolved. Its runs have empty
`copy_id` and retain a mapping `hypothesis_id`, effective duplicated status, and
the inherited marker. They contribute one interval path, not a newly inferred
biological copy. Projection through this path retains the descendant/leaf copy
IDs already present in the child checkpoint. Unknown current-node copy IDs are
excluded from biological track counts. Multi-record hypotheses remain excluded
from biological occurrence projection entirely.

Inherited duplicated runs force duplication_conflict (or complex when ambiguity
also exists). `merge_decision` rejects them with `inherited_duplication`, even
with otherwise compatible coordinates or permissive boundary tolerance. The
existing filtered evidence barrier also prevents bridging a short duplicated
atom. `BarrierInvariantError` rejects a retained group containing either unresolved
PSL ambiguity or inherited duplication unless it is a single appropriately
classified conflict atom. This runtime check remains active under `python -O`.
The greedy scan and thresholds are unchanged.

For PSL extraction, each side's `raw_mapping_outcome_counts` (unique, ambiguous,
unaligned) and `effective_status_counts` (unique, duplicated, ambiguous, unaligned)
both use the number of input child blocks as denominator. Counts sum exactly to
their denominators; aggregate node counts sum the two sides. Effective counts are
also exposed through the existing `mapping_status_counts` names. A zero-record
block contributes one unaligned outcome and retains inherited state in provenance.
PSL components, records/hypotheses, and inherited leaf copies do not inflate these
denominators; component-run and hypothesis counts remain separate. New raw counts
are emitted only when the extraction supplies explicit block states; they are not
invented for legacy BED6 or stored halSynteny runs. Other backends retain their
existing logical-occurrence accounting.

The prototype checkpoint schema was `0.8.0` (independently of package release version).
Resume identity contains backend, parser and edge-schema versions, HAL checksum,
direct parent map, tool paths, executable checksums and help-derived versions,
plus status-policy version 1. The audited parser remains version 2; the PSL edge
schema is version 2. Edge and parent-run TSVs add optional raw outcome and inherited
barrier fields; unmapped TSVs retain the same inherited provenance. NodeBlock's
existing effective mapping status and classification are unchanged.
Old checkpoints are rejected as stale; use a fresh output directory. Legacy
16-column edge TSV inputs still load; new writes include optional PSL fields.
Internal checkpoints add `left_raw.psl` / `right_raw.psl`, per-side stdout/stderr,
and `left_psl_provenance.json` / `right_psl_provenance.json`, all checksummed in
the manifest along with the existing exact edge-run tables. Commands use an
isolated cwd and stable relative BED/PSL filenames. Leaf checkpoints retain their
existing raw halSynteny provenance. Extraction warnings and commands are also
included in internal manifests.
An empty extraction returns deterministic empty raw/stdout/stderr artifacts and
an empty block-state list, with backend/tool identity and no HAL invocation.

The bounded pilot can be reproduced with:

```bash
python -m scripts.run_conservative_psl_pilot --output-dir hal-ci-output/psl-pilot
```

It accepts only checked-in synthetic fixtures, extracts six controlled blocks,
probes single-record inherited duplication/ambiguity, and runs the tiny four-leaf
tree with halSynteny initialization. Raw outputs and
the generated HAL remain ignored. This validates pipeline mechanics, not full
clade readiness; multi-record mapping-path identity remains unresolved and
halSynteny transitivity remains unproven.

## All-edge halSynteny overlay

`hal-synteny-overlay` is an experimental third HAL-backed mode. HAL's
[documentation](https://github.com/ComparativeGenomicsToolkit/hal#halsynteny)
describes halSynteny as adding chaining to liftover alignments. This backend uses
that chain information on every direct child→parent edge. It never invokes the
halLiftover executable, including during preflight. The BED6 `hal` and direct
PSL `hal-psl-conservative` backends retain their prior interpretation and remain
useful controls for coverage, coordinate mapping, and unresolved alternatives.

Re-running unconstrained halSynteny and replacing an internal node's blocks
would discard the reconciliation already performed below that node. Instead,
`HalSyntenyEdgeExtractor` obtains whole-edge chains and
`overlay_node_blocks_on_chains` intersects the existing NodeBlocks with each
query component. Child block IDs survive the overlay. The shared command runner
uses installed `--minBlockSize` and `--maxAnchorDistance` options. The overlay
parser adapts ordinary 21-column PSL to the audited `parse_psl_record` normalizer;
no new strand interpretation is introduced. Overlay leaf initialization uses
that same audited normalizer and shares the legacy family/block constructor.
Existing backend leaf parsers, family semantics, and output layout are retained.

For a component `[q0,q1) → [t0,t1)` and intersection `[a,b)`:

- forward: `[t0+a-q0, t0+b-q0)`;
- reverse: `[t1-(b-q0), t1-(a-q0))`.

### Piecewise PSL liftover comparator

`--backend hal-psl-piecewise` is a separate experimental comparator for
direct `halLiftover --outPSLWithName` edges. It reuses the audited PSL
normalizer and leaves `hal-psl-conservative` unchanged. A PSL record is output
evidence, not a biological copy. The piecewise backend partitions each input
NodeBlock at normalized component boundaries and compares distinct target
projections for each source atom.

No projection is unaligned evidence; one projection is atomwise unique even when it
came from several source-disjoint records; two distinct projections over one
source atom remain ambiguous. Exact duplicate geometry is counted once for
classification while raw rows and line numbers remain in provenance. Source-
disjoint components that overlap on the same target chromosome receive a
current-edge ambiguity barrier; the provenance fields identify this as newly
observed evidence rather than inherited state. No record, component, or
fragment identifier becomes a biological `copy_id`.

Cross-chromosome, orientation, and non-monotone-order fragments remain exact
spatial evidence, while existing reconciliation continuity checks prevent
merging across their boundaries. Gaps remain uncovered source evidence and
are not called deletions. Inherited ambiguity or duplication dominates a
current atomwise unique geometric mapping on the affected source interval.
Block-aware traversal applies checkpointed local child evidence to raw PSL
geometry before assigning effective statuses. Current-edge ambiguity remains
independent, and an inherited-only ambiguity does not create a current-edge
hypothesis. Uncovered intervals keep the coarse fallback.
Biological copy correspondence and liftover transitivity require independent
evidence.

Every projected run must have length `b-a`. Query gaps, target gaps, and uncovered
block sequence remain gaps. Exact uncovered source intervals have no invented
parent coordinates and are not deletion calls. Empty input blocks produce no
runs; whole-edge extraction still computes the edge's chains, independent of the
current block set.

### Chains, alternatives, occurrences, and copies

A `HalSyntenyChain` is one normalized halSynteny output mapping. Its ID hashes
normalized sequence/component coordinates and relative orientation, locally to
an edge, excluding raw line order. Equivalent output rows share one normalized
chain with all raw line references preserved. Components have distinct stable
IDs within that chain. Raw query/explicit target strand and relative orientation
are retained separately; equivalent strand-frame representations retain their
original rows in raw PSL. Neither chain ID nor component number is a copy ID.

A child block has one logical `child_occurrence_id`, even when it intersects
many components or chains. Source-disjoint chains are separate atomwise unique synteny
pieces. Overlapping source coverage from distinct normalized mappings is an
unresolved local alternative (raw ambiguous, effective duplicated). This policy
is conservative even if two records share part of the same target placement.
Exact equivalent mappings are deduplicated before alternatives are assessed.
Different target chromosomes and relative orientations remain observations, not
an instruction to concatenate pieces or match copies between children.

All overlay runs have empty biological `copy_id`; the data model rejects
nonempty copy IDs on chain-tagged runs. A chain ID is also retained as the
mapping hypothesis reference, separately from copy identity. Unique pieces and
single-path inherited duplicated evidence project the child's known leaf
occurrences, preserving their copy IDs and clipped source coordinates. Current
unresolved alternatives and effective ambiguity remain diagnostic spatial
barriers and are withheld from biological occurrence projection; original known
copies remain in the child checkpoint. This deliberately withholds unresolved
tracks rather than multiplying them across hypotheses. Existing automatic leaf
checkpoints retain their established local copy labels; overlay never assigns
new copy identities from those edge chains.

### Effective state and merge barriers

No overlap gives raw/effective unaligned and retains inherited causes in
provenance. Otherwise:

1. inherited ambiguous status or ambiguous/complex classification → ambiguous;
2. inherited duplicated status or duplication_conflict classification → duplicated;
3. overlapping chain alternatives → duplicated;
4. one or more source-disjoint chain pieces → unique.

Raw outcomes describe the overlay alone: unaligned, atomwise unique pieces, or ambiguous
alternatives. Inherited ambiguity dominates duplication even when there is only
one chain. Standalone orientation/order conflicts retain their existing rules;
complex classifications propagate ambiguity. No chain resolves old duplication.

`merge_decision` rejects a change of chain membership on either child side with
`synteny_chain_boundary`. Strict segment chaining retains the historical exact
zero-gap continuation rule. Opt-in gap-tolerant chaining (`gap_tolerant=True`,
or the CLI `--gap-tolerant`) permits non-negative parent gaps up to
`max_merge_gap` and child gaps up to `max_child_gap`, while retaining consistent
orientation, chromosome, copy, descendant-boundary, ambiguity, and filtered-atom
barriers. A merged block stores separate `ReconciledOccurrence` rows for its
aligned components; its parent span may include unsupported gaps, but no mapping
is interpolated across them. Filtered atoms and explicit chain boundaries remain
hard barriers. The general greedy grouping algorithm and strict defaults are
unchanged.

Orientation is tracked per continuing descendant rather than compared as an
unordered set between siblings. A stable `(-,+)` (or any other constant
opposite-signature) arrangement is compatible and remains explicit in the
atomic interval's left/right orientation fields. Mixed orientation evidence
within one track and transitions between neighboring atoms remain barriers via
`orientation_conflict`, `orientation_change`, or the existing order checks.
This prevents a conserved inverted region from being mislabeled as an
unresolved conflict while retaining genuine rearrangement boundaries.

The scalability path uses indexed direct edges and optional stage profiling.
Relationship/provenance accounting is incidence-based rather than a repeated
atom scan; leaf propagation is indexed by child block/chromosome; leaf overlap
validation and atomic decision provenance use monotone/dictionary lookups. The
historical explicit representation materializes descendant leaf occurrences
at every internal node. Compact checkpoints instead store immediate ancestry links
and compose descendant coordinates on demand. Whole-genome scaling remains to be evaluated.

### Execution, checkpoints, and statistics

For n leaves, a fresh full traversal computes 2n−2 direct halSynteny edges and
performs n−1 sibling reconciliations. With `--leaf-init halsynteny`, the four
leaf-edge computations in a four-leaf tree initialize leaves; their preserved
raw PSL is then overlaid without rerunning those edges. Two more computations
map the reconciled internal nodes upward. Supplied leaf blocks use the same
extractor on all six edges. Complete resume reuses checkpoints without new edge
computations. Force/recompute operations may intentionally rerun affected edges.

Checkpoint schema 0.7.0 adds optional `synteny_chain_id` and `component_id` columns
to edge/parent-run TSVs, including fake-reader compatibility. Legacy TSVs remain
readable; old checkpoints are stale. Overlay schema/status policy are version 1;
identity includes the audited parser and inherited-policy versions, backend,
HAL checksum/direct parent map, executable paths/checksums/versions, minBlockSize,
and maxAnchorDistance. Changing any scientific input or policy invalidates reuse.

Each internal checkpoint contains both `left_` and `right_` variants of:

- `raw_halsynteny.psl`, `halsynteny_stdout.txt`, `halsynteny_stderr.txt`;
- `synteny_chains.tsv`, existing `edge_runs.tsv` and `unmapped_edge_evidence.tsv`;
- `uncovered_edge_evidence.tsv` with exact source gaps;
- `overlay_block_states.tsv` with raw/effective states and inherited reasons;
- `overlay_block_observations.tsv` with per-input chain/chromosome/orientation and base counts;
- `overlay_statistics.json`, `overlay_provenance.json` with exact command and edge identities.

All artifacts are included in manifest output checksums. Side-specific overlay
statistics also enter node `summary.json` and deterministic postorder
`node_statistics.tsv`. Existing classification/merge tables and tree-wide
`node_classifications.tsv` and `merge_rejection_summary.tsv` remain available.
Side statistics include final joint parent-block count and chain-boundary merge
rejections attributable to that side; node merge rejection counts are the joint
scan's decisions. The edge artifact's statistics describe extraction before
sibling reconciliation and therefore omit joint reconciliation results.

Raw/effective outcome denominators are input child blocks, never chains,
components, hypotheses, or descendant copies. Categories partition that set:
no overlap, one chain, multiple source-disjoint chains, overlapping alternatives.
Chromosome/orientation observations may overlap those categories. Inherited
barrier counts use the precedence-selected inherited status. Source base totals
are unions within each input block (then summed across inputs), without double
counting alternative coverage. Mapped plus unmapped blocks, raw/effective totals,
and covered plus uncovered input bases must reconcile exactly. Whole-edge chain
and component counts include chains outside the input sample; mapped component
runs are reported separately. No denominator is a genome-wide biological rate.

This remains a controlled-testing backend. Multi-record/chain path identity,
cross-child copy correspondence, duplication resolution, and halSynteny
transitivity are unestablished. Synthetic results alone do not authorize a full
Palaeognathae reconstruction.

## Downward common refinement

The current [boundary refinement](DOWNWARD_REFINEMENT.md) closes cuts in both directions over accepted direct-edge components. It retains hypotheses separately and atomically writes an independent `downward/` package.

## Native-segment chaining (experimental)

`--reconciliation-policy segment-chaining` selects the existing compatible
adjacent-atom merge machinery instead of preserving every atomic boundary.
`AtomicInterval.final_parent_block_id` is the explicit atom-to-final-block
correspondence; merge decisions and rejected barriers retain their provenance.
The legacy `common-refinement` policy remains the default.

`--reconciliation-policy anchor-chaining` is an experimental tree-aware
ordered-anchor mode. It uses both direct child tracks at each ancestral node,
allows a child with missing evidence to remain unconstraining, and removes
only soft inherited/classification boundaries when the supported tracks remain
collinear. Structural and unresolved-copy barriers stay hard. This policy is
not the default and does not alter the classification labels or descendant
coordinate provenance.

The `hal-native-segments` backend uses native HAL's batched
`halAlignedExtract --viewParentCoords` interface and emits the same
`EdgeMappingRun` records as the fixture adapter. It preserves direct parent
coordinates, orientation, and unmapped evidence without invoking halLiftover or
halSynteny. The installed environment has no HAL C++ headers, so a standalone
C++ helper is unnecessary; the CLI is the reproducible native boundary. The
CLI has no orthology/paralogy field: native records carry unresolved-copy
provenance, and multiple target geometries for one child block are retained as
ambiguous alternatives rather than given synthetic copy IDs. Leaf seeding and
the corresponding edge reuse one cached segment stream. The stream is persisted
as an atomic, identity-keyed TSV cache and consumed lazily; a centered interval
tree performs the child-block join without a per-segment scan from the beginning
of the chromosome.

Native internal-edge records also retain the child block classification as an
inherited barrier reason. This allows the root reconciliation to use both child
subtrees while conservatively preventing a chain from crossing a rearrangement
boundary established in one descendant clade; it is not a weighted support
score.

The persistent native index is deliberately separate from ordinary run
checkpoints. It is an atomic SQLite artifact keyed by HAL identity and direct
edge, with child/parent interval indexes and a completeness marker. Region
analysis may reuse it, but whole-genome extraction behavior remains unchanged.

Compact ancestry mode is an opt-in storage/query layer over the same upward
reconciliation. Internal nodes retain direct edge runs and reconciliation
components, while leaf descendants are reconstructed on demand by streaming
only overlapping edge rows. Biological rules and checkpoint provenance remain
unchanged; only descendant materialization timing changes.

Method-comparison diagnostics are intentionally downstream of the production
reconciliation. `scripts/analyze_fragmentation.py` treats merge-decision reason
sets as overlapping evidence and assigns a separate deterministic primary
reason only for accounting. `scripts/plot_fragmentation.py` renders native
edge evidence, atomic classifications, blocks, and rejected boundaries without
turning diagnostic PSL samples into traversal inputs.

Anchor-chaining validation confirms that sampled native components agree with
independent `halLiftover` coordinates. The remaining 10-Mb boundaries are
dominated by child chromosome/orientation transitions and unresolved-copy
evidence; these remain hard barriers. A future pre-atomic anchor-component
index should precede any score-based dynamic programming so alternatives are
reduced without inventing mappings or collapsing duplication paths.
