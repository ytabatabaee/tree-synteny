# tree-synteny

`tree-synteny` is an early-stage, ancestry-aware toolkit for constructing a
shared multi-genome synteny-block alphabet from Cactus/HAL homology mappings.
It is intended for rearrangement phylogeny and comparative-genomics research in
which pairwise blocks are insufficient.

> **Status:** research prototype. Version 0.4.0 provides the first checkpointed,
> bottom-up, HAL-backed pilot runner. It is intended for small bird or fish clade
> experiments, not VGP-scale production analysis, and should not be described as
> a finished replacement for MAF2Synteny.

## Common refinement and optional downward pass

The tree runner preserves every upward atomic boundary: incorporating descendant
breakpoints can split the global partition but cannot merge its blocks. This is
an algorithmic invariant, not a biological statement about ancestral adjacency.
Legacy single-node reconciliation still exposes its documented merge policy.
Minimum-length filtering still applies upward; use `--min-block-length 1` when
validating complete breakpoint retention.

Add `--downward-refinement` to `run-tree` to propagate finalized parent boundaries
back to every descendant using stored, length-preserving direct-edge runs.
No HAL tools are invoked by the downward pass. Upward `nodes/` remain intact;
refined blocks, occurrences, clipped mapping runs, breakpoint provenance,
lineage, and statistics live under `downward/`.

An existing schema 0.8.0 upward run can be refined independently:

```bash
tree-synteny refine-downward --tree tree.nwk --node-map node-map.tsv \
  --output-dir pilot-run --resume
```

The pass preserves all unresolved projections as ambiguous hypotheses and never
assigns biological copies or invents coordinates across gaps. Downward splitting
has no minimum-length filter. See [the refinement policy](DOWNWARD_REFINEMENT.md).

Audit preserved Palaeognathae evidence without running HAL:

```bash
python -m scripts.audit_palaeognathae_overlap
```

The committed [audit evidence manifest](../experiments/palaeognathae/evidence/manifest.json)
contains deterministic gzip captures and sampled-block inputs for all four
available direct-edge PSL captures. The [audit report](../experiments/psl-overlap/palaeognathae.md)
covers 24,000 sampled intervals, including source multiplicity, same-target
overlaps, exact duplicates, and coverage. The HAL itself is intentionally
external; the audit does not require it.

The audit verifies both compressed and decompressed checksums. It reports four
of eight planned edges and sampled intervals only; zero source multiplicity in
these samples does not prove global one-to-one liftover. The committed
`palaeognathae.problematic.tsv` lists every affected block and distinguishes
source multiplicity, same-target overlap, and both.

## Algorithm

An experimental `--backend hal-psl-conservative` is now available alongside
the legacy BED6 `hal` backend. It uses the audited source-aware PSL parser on
direct HAL edges: zero records are unaligned, one record supplies exact component
runs, and multiple records remain ambiguous hypotheses. Ambiguous runs are merge
barriers and are not propagated as biological occurrences. This supports controlled
pipeline testing; it does not solve alternative-mapping resolution or establish
readiness for full Palaeognathae reconstruction. See
[backend architecture](ARCHITECTURE.md#conservative-psl-edge-backend).

```bash
tree-synteny run-tree --backend hal-psl-conservative \
  --leaf-init halsynteny --hal tiny.hal \
  --tree tree.nwk --node-map node-map.tsv --output-dir psl-test \
  --min-block-length 1 --hal-synteny-min-block-size 1
```

One current-edge PSL record cannot resolve inherited duplication or ambiguity.
Raw edge outcomes and effective reconciliation states are recorded separately;
inherited duplication remains a no-merge barrier, including when filtered for
length. Known descendant copy IDs survive without assigning copies to PSL records.
See the [inheritance validation report](../experiments/psl-conservative/INHERITED_DUPLICATION.md).

An additional experimental `--backend hal-synteny-overlay` runs halSynteny on
every direct edge, including internal ancestors. It clips existing child blocks
against exact query-side chain components rather than replacing those blocks.
Different chains are merge barriers, and inherited duplication/ambiguity remains
unresolved. The existing `hal` and `hal-psl-conservative` modes remain comparators.
See [overlay architecture](ARCHITECTURE.md#all-edge-halsynteny-overlay) and the
[controlled comparison](../experiments/synteny-overlay/REPORT.md).

The experimental `--backend hal-psl-piecewise` is a fast liftover comparator.
It partitions each input block by exact PSL component boundaries and treats
source-disjoint records as mapping fragments. Only overlapping distinct target
projections are ambiguous; duplicate geometry is one mapping with raw-row
provenance. Target-overlap barriers require the same target chromosome.
Cross-chromosome, orientation, order, and inherited barriers remain visible to reconciliation. It does not infer biological copy
IDs, resolve multi-record path identity, or establish liftover transitivity.

```bash
tree-synteny run-tree --backend hal-synteny-overlay \
  --leaf-init halsynteny --hal tests/fixtures/tiny_hal/build/tiny.hal \
  --tree tests/fixtures/tiny_hal/tree.nwk \
  --node-map tests/fixtures/tiny_hal/node-map.tsv \
  --output-dir hal-ci-output/synteny-overlay-tiny \
  --min-block-length 1 --hal-synteny-min-block-size 1
```

Checkpoint schema `0.8.0` rejects older checkpoints; use a fresh output directory.

The input is a run-length table mapping collinear intervals in descendant
genomes to one chosen ancestral genome in HAL. The builder:

1. groups runs by ancestral chromosome;
2. partitions each chromosome at observed run boundaries;
3. finds the descendant runs covering each atomic ancestral interval;
4. retains intervals meeting minimum length and species-support thresholds;
5. projects each retained interval back into every descendant occurrence;
6. preserves reverse orientation, duplicated copies, and mapping status.

This produces a common block ID for occurrences homologous through the chosen
ancestor. It is reference-free with respect to extant genomes, but it depends
on the selected HAL ancestor and on the quality and completeness of the input
runs.

The baseline retains its conservative greedy adjacent-atom merge rule. It does
not infer missing mappings or distinguish biological absence from alignment
failure.

## Bottom-up node reconciliation

The `reconcile-node` command is the node operation intended for a later binary
guide-tree runner. Both inputs must already be mapped to the named parent; this
command never executes `halSynteny`, `halLiftover`, or MAF2Synteny.

```mermaid
flowchart LR
    L[left child blocks] --> M[map to parent]
    R[right child blocks] --> M
    M --> A[exact atomic chopping]
    A --> C[classify]
    C --> G[conservative merge]
    G --> P[parent blocks]
```

For each parent chromosome, the implementation sorts boundary events and sweeps
them once. It partitions at the union of input boundaries, classifies every
covered atom, filters atoms below the requested length, and then considers
neighboring retained atoms for merging. Exact chopping is authoritative and is
never changed by boundary tolerance.

An atom can be:

| Classification | Meaning |
|---|---|
| `shared_consistent` | Both children provide usable support with compatible orientation and no unresolved copy conflict. Child block labels need not match. |
| `left_only` / `right_only` | Only that child has usable mapped support. This is missing evidence on the other side, not confirmed biological absence. |
| `orientation_conflict` | Both sides support the interval but their parent-relative orientations disagree. |
| `order_conflict` | A child occurrence changes parent or descendant chromosome, orientation, or monotonic order across its runs. |
| `duplication_conflict` | Multiple candidates cannot be paired uniquely by copy identity. |
| `ambiguous` | An input mapping is explicitly ambiguous. |
| `unaligned` | A side is explicitly unaligned or has no usable mapping evidence. `unmapped` is accepted on input and normalized to this value. |
| `complex` | More than one conflict condition applies. |

`left_only`, `right_only`, `ambiguous`, and `unaligned` must not be interpreted
as biological absence. Establishing absence requires independent evidence.
Missing mappings, including missing species coverage for a copy family, are
missing evidence, not confirmed deletions or copy conflicts. Usable evidence
mixed with ambiguous or unaligned alternatives is classified conservatively as
`complex` so that uncertainty is not collapsed into a simpler label.

Internal child block systems normally contain multiple descendant taxa. Multiple
records from different species are species support, not duplication. The
reconciler detects duplicate candidates within a biological track grouped by
child node, species, child block, child occurrence, and copy ID. Multiple source
anchors or collinear fragments for the same grouped occurrence are retained as
fragments of one occurrence. A species is treated as multi-copy when it has
multiple active occurrence identities, multiple active copy IDs, repeated
occurrences for the same copy ID, or records explicitly marked `duplicated`.

Duplicated alternatives are retained with their copy IDs; the reconciler never
picks one paralog silently. Copy IDs are local to each child block system by
default (`--copy-id-scope local`), so matching labels such as `1` and `2` in two
children do not establish cross-child orthology and remain
`duplication_conflict` when they label alternatives. Under local scope, one
unique occurrence per species is ordinary support, even when several species in
the child system use copy label `1`.

Use `--copy-id-scope global` only when the input producer guarantees comparable
copy-family labels across child systems. Under `global`, the same copy-family
label may appear in many species; repeated use by species A, B, and C means
those species carry evidence for the same family, not three duplicate copies.
Duplicated candidates can resolve only when no species has more than one active
occurrence assigned to the same global family, the side-level active copy-family
sets match, and orientation/order checks are compatible. A record marked
`status=duplicated` requires explicit alternative-family representation before
global resolution: a singleton observed family such as `{1}` remains
`duplication_conflict`, even if the other child also carries family `1`. The
current policy is conservative: it does not infer orthology when global labels
are incomplete, contradictory, or absent, and it does not require every species
to carry every family.

Filtered atoms containing evidence are hard block boundaries. A retained atom on
one side of a below-threshold interval never merges with a retained atom on the
other side, regardless of `--max-merge-gap`, boundary tolerance, or matching
membership. The filtered atom remains in `atomic_intervals.tsv` with
`disposition=filtered`, `merge_reason=below_min_block_length`, and an empty
`final_parent_block_id`.

Adjacent retained atoms merge only when the chromosome, classification, child evidence,
orientation, copy relationship, and descendant projections are compatible.
Exact membership can merge across a gap no larger than `--max-merge-gap`.
For opt-in gap-tolerant segment chaining, add `--gap-tolerant` and set
`--max-merge-gap` (parent-coordinate gap) plus `--max-child-gap`
(child-coordinate gap). This relaxes only the zero-gap continuation test;
orientation, chromosome, copy, ambiguity, descendant-boundary, and filtered-atom
barriers remain active. Gaps remain unsupported intervals inside the block span
and are retained as separate component evidence, never fabricated mappings.
`--boundary-tolerance` additionally permits a short boundary atom to join a
neighbor when each descendant track has a unique, directly adjacent, monotonic
continuation. It cannot cross a classification, orientation, order, copy, or
chromosome change. The atomic table keeps every original cut and records the
merge decision.

The `reconcile-node` command still performs one parent node. The 0.3 tree runner
calls this operation at each internal guide-tree node after edge extraction. For
`r` runs on one parent chromosome, boundary sorting costs `O(r log r)`. The sweep then
materializes and sorts active left/right membership for each emitted atomic
interval, so total runtime also depends on the sum of active-set sizes and on
output table size. Memory is proportional to that chromosome's runs, active
state, retained groups, and emitted records. Chromosomes are independent and
form a natural future sharding boundary. These properties and synthetic tests
do not establish VGP-scale performance.

## Bottom-up HAL pilot runner

The checkpointed tree runner includes automatic halSynteny leaf initialization:

```bash
tree-synteny run-tree \
  --hal alignment.hal \
  --tree pilot.nwk \
  --node-map node-map.tsv \
  --leaf-blocks leaf-blocks/ \
  --output-dir pilot-run/ \
  --min-block-length 50 \
  --boundary-tolerance 1 \
  --max-merge-gap 0 \
  --copy-id-scope local \
  --backend hal \
  --resume
```

For the biological pilot, initialize leaves directly from the HAL with
`halSynteny`; no `leaf_blocks.tsv` is required:

```bash
tree-synteny run-tree --hal Palaeognathae.hal --tree pilot.nwk \
  --node-map node-map.tsv --leaf-init halsynteny --output-dir pilot-run \
  --backend hal --min-block-length 50 --boundary-tolerance 1 \
  --max-merge-gap 0 --hal-synteny-min-block-size 50000 \
  --hal-synteny-max-anchor-distance 100000 --resume
```

Leaf edges use one recorded `halSynteny` run per leaf/direct-parent edge.
Internal edges use constrained `halLiftover` mapping of already reconciled
NodeBlocks. A rooted binary tree with `n` leaves has `2n-2` child-to-parent
edges and `2n-1` nodes. The run records `node_statistics.tsv`,
`node_classifications.tsv`, and `merge_rejection_summary.tsv`; each internal
checkpoint records `merge_decisions.tsv` and `close_unmerged_pairs.tsv`.
Leaf checkpoints contain `raw_halsynteny.psl`, `parent_edge_runs.tsv`, and
`provenance.json`. Conflict-classified atoms are never merged. Random direct-edge
liftover auditing is an engineering preflight separate from the biological
fragmentation audit. Resume validates and reuses complete leaf halSynteny
checkpoints without rerunning the tool. halSynteny transitivity remains
unproven.

Exact query-side chains share one logical block family. Distinct target mappings
are retained as duplicated local alternatives. Partially overlapping query
chains remain separate conservative families and are marked duplicated; copy
labels are never inferred across child systems.

The runner parses a rooted binary guide tree, initializes supplied leaf seed
blocks, maps each child node's own `NodeBlock` coordinates to its direct HAL
parent, reconciles sibling block systems with the v0.2 engine, propagates
descendant leaf occurrences, and writes atomic node checkpoints under
`nodes/<node_id>/`.

The coordinate model is explicit:

- `NodeBlock`: an interval in the current child or internal HAL genome;
- `NodeBlockOccurrence`: the represented interval in the current node;
- `LeafOccurrence`: an extant descendant interval plus the current-node interval
  it represents;
- `EdgeMappingRun`: a child-node block interval mapped to the direct HAL parent;
- `UnmappedEdgeEvidence`: a child-node block interval with no known parent
  location.

Internal-node blocks are mapped upward using their internal HAL coordinates. The
runner does not remap every extant occurrence independently at each level.
The extraction interface carries both logical guide-tree IDs and HAL genome
names. Subprocess calls use HAL genome names from the node map, while output
tables and manifests retain the logical node IDs needed for traversal and
checkpointing.

Additional commands:

```bash
tree-synteny hal-info \
  --hal alignment.hal \
  --metadata-level basic \
  --output hal-info.json

tree-synteny validate-tree \
  --tree pilot.nwk \
  --node-map node-map.tsv \
  --hal alignment.hal \
  --output traversal-plan.json

tree-synteny init-leaves \
  --tree pilot.nwk \
  --node-map node-map.tsv \
  --leaf-blocks leaf-blocks/ \
  --output-dir pilot-run/
```

Use `--backend fake --fake-mappings <tsv>` for deterministic tests and examples
without HAL. The real backend uses batched direct `halLiftover` calls and accepts
only strict whole-interval, length-preserving BED6 output. One exact mapping is
atomwise unique (stored as `unique`); repeated identical rows collapse to the same mapping; multiple
distinct full-length mappings are retained as duplicated alternatives with
deterministic copy IDs. Missing mappings are written as nonspatial
`UnmappedEdgeEvidence` and do not create parent intervals. If gapped or shorter
HAL BED rows do not reveal exact source subinterval correspondence, the backend
stops with an explicit limitation and recommends a richer HAL API backend.

For `run-tree --backend hal`, the runner inspects HAL before writing node
checkpoints. It verifies that all node-map HAL genomes exist and that every
direct guide-tree child maps to the expected HAL parent. Failed preflight leaves
existing checkpoints untouched.

`hal-info` defaults to `--metadata-level basic`, which records HAL identity,
genomes, parent relationships, and tool information without scanning sequence
statistics for every genome. Use `--metadata-level sequences` when full sequence
length collection is needed; on large HALs this can issue one `halStats
--sequenceStats` call per genome.

Resume is content-addressed. A checkpoint is reused only when its schema,
parameters, HAL or fake mapping identity, leaf seed checksum, normalized tree,
node map, backend, current child manifests, and output checksums all match the
current run. `--force-node X` recomputes `X` and its ancestors only.

## Installation

HAL command-line tools are not needed for the synthetic example or unit tests.
They are needed by `hal-info` and `run-tree --backend hal`.

```bash
git clone https://github.com/ytabatabaee/tree-synteny.git
cd tree-synteny
python -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[test]'
```

## Input schema

The `build` command accepts a tab-separated alignment-run table:

| Column | Meaning |
|---|---|
| `anchor_id` | Stable identifier for the source mapping run |
| `species` | Descendant genome name used in HAL |
| `chrom` | Descendant sequence name |
| `start`, `end` | Zero-based, half-open descendant interval |
| `ancestor` | Common HAL ancestral genome |
| `anc_chrom` | Ancestral sequence name |
| `anc_start`, `anc_end` | Zero-based, half-open ancestral interval |
| `strand` | Descendant orientation relative to the ancestor: `+` or `-` |
| `status` | Optional: `unique`, `duplicated`, `ambiguous`, or `unmapped` |
| `copy_id` | Optional copy identifier; defaults to `1` |

Each row must currently be an ungapped, length-preserving mapping run. Split a
gapped liftover into such runs before running the builder.

### Parent-mapped reconciliation runs

`reconcile-node` accepts one TSV per child with these required columns:

```text
child_node  child_block_id  child_occurrence_id  species  chrom  start  end
parent_node  parent_chrom  parent_start  parent_end  strand  copy_id  status
source_anchor_id
```

Coordinates are zero-based and half-open. Runs must be nonempty,
length-preserving, and collinear; split gapped mappings before reconciliation.
Statuses are `unique`, `duplicated`, `ambiguous`, and `unaligned`. Here `unique`
means atomwise unique (single projection per covered source atom), not biological
copy identity or uniqueness. The legacy
spelling `unmapped` is normalized to `unaligned`.

## Quick start

```bash
tree-synteny validate --runs examples/alignment_runs.tsv

tree-synteny build \
  --runs examples/alignment_runs.tsv \
  --output-prefix example \
  --min-block-length 50 \
  --min-species 2
```

Validate and reconcile two child systems:

```bash
tree-synteny validate-runs \
  --runs examples/childA.to_parent.tsv \
  --parent-node avianAncestor

tree-synteny reconcile-node \
  --parent-node avianAncestor \
  --left-node childA \
  --left-runs examples/childA.to_parent.tsv \
  --right-node childB \
  --right-runs examples/childB.to_parent.tsv \
  --output-prefix node17 \
  --min-block-length 50 \
  --boundary-tolerance 1 \
  --max-merge-gap 0 \
  --copy-id-scope local \
  --guide-tree-id cactus-tree-sha256:example
```

This creates:

- `example.blocks.tsv`: one row per ancestral block;
- `example.occurrences.tsv`: descendant coordinates, orientation, copy, and
  status for every block occurrence;
- `example.summary.json`: parameters and record counts.

The occurrence table is intentionally compatible with the extended input
schema planned for `hal-site-evaluator`.

Reconciliation writes `blocks.tsv`, `occurrences.tsv`,
`atomic_intervals.tsv`, `provenance.tsv`, `conflicts.tsv`, and `summary.json`.
The occurrence table retains the evaluator-compatible columns plus child-side,
child-node, child-block, and child-occurrence provenance. Each occurrence's
ancestral coordinates describe the represented portion of the parent block, not
necessarily the full parent block; the `coverage` column is `full` or `partial`.
In `blocks.tsv`, `copy_count` is a compatibility column that counts distinct
species/occurrence/copy tracks represented in the block. It is not a count of
globally distinct biological copy families.
The summary records parameters, including copy-ID scope, child ordering,
guide-tree identifier, SHA-256 input checksums,
classification counts and coverage, mapping-status fractions, and output names.

## Scientific interpretation

A block in this prototype is a maximal **atomic interval under the observed
input boundaries**, not automatically a uniquely correct biological synteny
block. Block definitions depend on minimum length, taxon sampling, the chosen
ancestor, alignment fragmentation, duplication handling, and later chaining
rules.

Multi-species child systems are expected during bottom-up reconciliation. A
parent interval can be carried upward as `shared_consistent` when each species
has one active occurrence, even if each child contributes many species. That
classification means the observed child systems are compatible under the
declared copy-ID scope; it does not prove complete multi-species orthology for
unobserved taxa or unresolved duplications.

Therefore, comparisons with MAF2Synteny should report:

- ancestral homology overlap;
- one-to-one, split, merge, and complex relationships;
- species coverage;
- duplication and ambiguity rates;
- downstream adjacency and tree sensitivity.

Neither block system should be treated as unquestionable ground truth.

## Guide-tree bias and consistency experiment

Bottom-up reconciliation can depend on the guide tree because it determines
which block systems are combined first. The resulting parent blocks are not
guide-tree independent. To measure this effect:

1. Construct blocks with the Cactus guide tree.
2. Repeat with an alternative plausible tree.
3. Repeat with a deliberately perturbed tree.
4. Compare block correspondence with `hal-site-evaluator`.
5. Compare adjacency matrices and the resulting rearrangement trees.
6. Test whether each inferred tree is systematically closer to the guide tree
   used during construction.

Use `--guide-tree-id` for a stable identifier or checksum. This package does
not add a label-independent evaluator; `hal-site-evaluator` remains the place
for cross-run correspondence analysis.

Open questions about `halSynteny` query/target reversal, ancestor composition,
duplication, PSL information loss, and tiny fixture requirements are tracked in
[`docs/HALSYNTENY_CONSISTENCY.md`](HALSYNTENY_CONSISTENCY.md).
The 0.3 design and pilot workflow are documented in
[`docs/ARCHITECTURE.md`](ARCHITECTURE.md),
[`docs/HAL_EXTRACTION.md`](HAL_EXTRACTION.md),
[`docs/CHECKPOINT_SCHEMA.md`](CHECKPOINT_SCHEMA.md), and
[`docs/PILOT_PROTOCOL.md`](PILOT_PROTOCOL.md).

## Roadmap

### 0.3: HAL extraction and tree runner

- HAL preflight metadata inspection;
- direct child-to-parent edge extraction interface with fake and HAL backends;
- bottom-up traversal over a binary guide tree with resumable node outputs;
- checkpoint manifests with checksums and extraction provenance;
- fake four-leaf pilot example.

### 0.4: block simplification research

- evaluate alternative merge and chaining rules against the transparent 0.2 baseline;
- consider a future MAF2Synteny adapter only when alignment blocks are available;
- distinguish missing alignment from inferred biological absence where the
  available evidence permits it.

### 0.5: VGP-scale execution

- bounded-memory chromosome or ancestor-segment processing;
- resumable shards and deterministic merging;
- pilot benchmarks on birds, mammals, and deep vertebrate subsets;
- direct integration tests with `hal-site-evaluator`.

## Testing

```bash
python -m pytest -q
python -m ruff check .
python -m build
```

The tests are synthetic and need no HAL installation. They cover shared and
one-sided blocks, boundary mismatches, splits and merges, inversions,
translocations, local/global copy-ID scope, ambiguity, unaligned evidence,
filtered-atom barriers, deterministic byte output, left/right exchange, occurrence
propagation, CLI failures, and legacy `build` behavior.

## License

MIT

## Validation and CI

GitHub Actions runs ordinary CI on Python 3.10, 3.11, and 3.12 with Ruff,
`pytest -m "not hal"`, and package build checks. A separate HAL integration job
installs the pinned Bioconda HAL tools, builds the tiny synthetic HAL fixture,
runs `pytest -m hal`, and executes the complete four-leaf traversal smoke. HAL
job failures upload fixture and run outputs for debugging.

The tiny HAL fixture lives under `tests/fixtures/tiny_hal/` and is generated by:

```bash
scripts/build_tiny_hal_fixture.sh
```

It has four leaves under two named ancestors and a root, with logical guide-tree
IDs intentionally different from HAL genome names. The fixture covers exact
atomwise unique mapping, inversion, unmapped evidence, and split/gapped liftover audit
behavior. A genuine duplication assertion is documented as a current limitation
until a real HAL fixture demonstrates reproducible duplicate-edge behavior.

Use the audit command to inspect raw `halLiftover` behavior without changing the
conservative extractor:

```bash
tree-synteny audit-liftover \
  --hal tests/fixtures/tiny_hal/build/tiny.hal \
  --child-genome HAL_A \
  --parent-genome HAL_ancAB \
  --blocks tests/fixtures/tiny_hal/audit_blocks.tsv \
  --output-prefix audit/A_to_ancAB
```

The audit writes per-block classifications, raw target fragments, command and
version metadata, HAL checksum, and category counts/fractions. Split or gapped
BED6 output is preserved for review but is not reconstructed into source
subintervals, because BED6 does not establish that correspondence.

For a full local integration run with HAL tools installed:

```bash
scripts/run_tiny_hal_integration.sh tiny-hal-output
```

Absence of a HAL mapping is still missing/unaligned evidence, not biological
absence. The method remains guide-tree dependent, successful tiny fixtures do not
show VGP-scale readiness, and this project is not a replacement for MAF2Synteny.

## Experimental native-segment chaining

The backward-compatible `common-refinement` policy preserves every observed
atomic boundary. For deterministic fine-grained segment fixtures, the
experimental policy can chain compatible adjacent atoms:

```bash
tree-synteny run-tree --backend hal-native-segments --leaf-init native \
  --hal alignment.hal \
  --tree tree.nwk --node-map node-map.tsv --output-dir native-tree-run \
  --reconciliation-policy segment-chaining --downward-refinement
```

`hal-native-segments` uses the installed native `halAlignedExtract
--viewParentCoords` utility in one batched process per edge and automatically
initializes leaf homology units; an explicit `EdgeMappingRun` table remains
available for deterministic tests. It preserves orientation, alternatives, and
provenance without invoking halLiftover or halSynteny. Because this native CLI
does not report orthology/paralogy or copy identity, records use an
unresolved-copy marker and distinct target geometries are conservatively
ambiguous rather than assigned invented copy IDs. Leaf seeding reuses the
cached stream for its corresponding edge. Atomic intervals remain in
checkpoints and each records its final parent block ID. This is an experimental
engineering path, not a biological accuracy claim.

Native extraction writes complete edge evidence to an atomic, identity-keyed
disk cache and streams it on reuse. A chromosome-aware centered interval index
joins arbitrary-order HAL segments to child blocks without a full block scan per
segment. The measured tiny-HAL benchmark and native invocation count are in
[`experiments/native-segments/REPORT.md`](../experiments/native-segments/REPORT.md).

The controlled four-leaf biological validation is reported in
[`experiments/native-chaining-validation/REPORT.md`](../experiments/native-chaining-validation/REPORT.md).
The bounded Palaeognathae native-vs-halSynteny comparison remains blocked until
region-restricted native segment indexing is available; see
[`experiments/palaeognathae-native-comparison/REPORT.md`](../experiments/palaeognathae-native-comparison/REPORT.md).

### Anchor chaining (experimental)

`--reconciliation-policy anchor-chaining` is an opt-in extension of native
segment chaining. It removes only atom boundaries caused by inherited or
classification changes when at least one child track remains collinear; missing
evidence is not treated as deletion. Chromosome changes, orientation changes,
non-monotonic order, unresolved ambiguity/duplication, and explicit gap limits
remain hard barriers. Accepted decisions record an anchor-chain score in
`merge_decisions.tsv`. The default `common-refinement` and existing
`segment-chaining` policies are unchanged. The Palaeognathae benchmark is in
[`experiments/anchor-chaining/REPORT.md`](../experiments/anchor-chaining/REPORT.md).

The largest-valid continuous scaling benchmark is documented in
[`experiments/scalability-100mb/REPORT.md`](../experiments/scalability-100mb/REPORT.md).
Anc3 has no chromosome of 100 Mb; the reported secondary run covers the full
30,374,959-bp `PalaeognathaeAnc3refChr301` chromosome without tiling or
concatenation.

Validated native indexes can be supplied to `run-tree` with
`--native-index-dir`; bounded parent-coordinate analyses additionally use
`--region-chrom`, `--region-start`, and `--region-end`. These options require a
complete identity-checked SQLite index and do not treat partial extraction as
valid evidence.

The tiny-HAL validation is fixture-driven. Expected scientific outputs are in
`tests/fixtures/tiny_hal/expected_results.json`, manually derived from the
fixture MAFs rather than generated by the program under test. HAL integration
checks validate exact HAL genomes and parent relationships, exact liftover
coordinates and strands, exact audit categories for every direct edge, ancAB,
ancCD, and root block contents, propagated inversion orientation, conflict
classification, and the lifecycle of `A_unmapped`.

`A_unmapped` illustrates the current nonspatial policy: it exists in A's leaf
checkpoint and in `ancAB/left_unmapped_edge_evidence.tsv`, but it has no ancAB
coordinates, does not create a spatial ancAB or root block, and does not imply a
biological deletion. Carrying such evidence upward without coordinates is a
future schema extension, not current behavior.

## Real-data liftover audit

### halSynteny baseline

The Method 1 baseline workflow, input manifest, exact blocker, and SLURM
continuation command are documented in
[`docs/HALSYNTENY_BASELINE.md`](HALSYNTENY_BASELINE.md) and
[`experiments/halsynteny-baseline/REPORT.md`](../experiments/halsynteny-baseline/REPORT.md).
No incomplete PSL is used as traversal input or reported as a multisynteny
result.

### Bounded Palaeognathae traversal pilot

The completed two-leaf upward/downward pilot is documented in
[experiments/downward-pilot/REPORT.md](../experiments/downward-pilot/REPORT.md).
It uses deterministic real intervals and `hal-psl-piecewise`; the independent
random PSL audit captures remain diagnostic evidence and are not traversal
inputs. The complete HAL tree and direct-parent inventory recovered with
`halStats` are committed as compact metadata beside the report. The HAL itself
is intentionally not committed.

### Checkpoint visualization

Inspect a stored run locally with:

```bash
tree-synteny visualize-run --run-dir pilot-run --node PalaeognathaeAnc0 \
  --output pilot-run/visualization.html
```

The result is a self-contained HTML page with upward/downward tracks, atomic
boundaries, classification and mapping-status filters, deterministic region
selection, and a conservative `--max-blocks` limit. See
[docs/VISUALIZATION.md](VISUALIZATION.md). Missing or one-sided evidence
is evidence state, not a confirmed biological deletion.

Before any controlled bird/fish reconciliation, use the direct-edge audit
workflow to quantify whether the current BED6 `halLiftover` backend is adequate
on the target HAL. The workflow is JSON-configured and consists of:

```bash
tree-synteny plan-audit --config vgp-birds-audit.json --output audit-plan.json
tree-synteny sample-intervals --config vgp-birds-audit.json --plan audit-plan.json --output-dir sampled-blocks
tree-synteny run-audit --config vgp-birds-audit.json --plan audit-plan.json --sampled-blocks sampled-blocks --output-dir audit-results --resume
tree-synteny summarize-audit --audit-dir audit-results --output-prefix results/vgp-birds
tree-synteny assess-audit --summary results/vgp-birds.summary.json --output results/vgp-birds.readiness.md
```

See [docs/REAL_DATA_AUDIT.md](REAL_DATA_AUDIT.md) for the configuration
schema, output tables, category definitions, and provisional GO/CONDITIONAL/NO-GO
criteria. The audit samples random genomic intervals or imports external block
sets as an engineering diagnostic. It audits only direct child-to-parent HAL
mappings and does not infer biological absence, rearrangement trees, or final
synteny blocks.
