# HAL Extraction

The `hal-info` command performs preflight inspection with installed HAL command
line tools. It records the HAL path, streamed file checksum, file size, genomes,
parent relationships when `halStats --tree` is available, tool paths,
best-effort version output, commands, timestamp, and package version.

`--metadata-level basic` is the default. It avoids a full sequence-statistics
scan and collects sequence lengths only for explicitly requested genomes.
`--metadata-level sequences` asks for sequence statistics for every genome,
which can require one subprocess per genome on large HALs.

The real edge backend uses direct child-to-parent `halLiftover`:

```text
halLiftover alignment.hal CHILD_HAL_GENOME child.bed PARENT_HAL_GENOME parent.bed
```

The backend batches all child `NodeBlock` intervals for one edge into one BED
file. It accepts output only when each emitted BED6 row is a length-preserving
whole-interval mapping for a named source interval.

Output rows are grouped by source interval name:

- one exact mapping is `unique`;
- repeated identical rows collapse to that same mapping;
- multiple distinct full-length mappings are retained as duplicated alternatives
  with deterministic copy IDs;
- missing output creates nonspatial `UnmappedEdgeEvidence`;
- unknown names, shorter rows, or gapped rows fail with an actionable error.

If HAL BED output represents a gapped path but does not preserve exact
source-to-parent subinterval correspondence, the backend stops rather than
fabricating subintervals. A HAL C++/Python API backend may be required for exact
split-gapped reconstruction.

Coordinates are zero-based and half-open. A forward run from child `10..20` to
parent `100..110` has strand `+`. A reverse run from child `10..20` to parent
`100..110` has strand `-`; downstream projection uses the parent overlap to
slice the child interval from the opposite end.

Unmapped intervals are retained as nonspatial `status=unaligned`; this is
missing evidence, not biological absence. They are written to checkpoint
unmapped-evidence files and summaries, and they do not create parent-coordinate
atomic intervals. One-to-many and many-to-many mappings must be emitted as
explicit alternatives by the backend before reconciliation can reason about
duplication.

Future work may replace the BED parser with a HAL C++/Python API backend if that
is required to preserve exact gapped correspondence.

## Tiny-HAL validation milestone

The repository includes a reproducible tiny-HAL fixture protocol under
`tests/fixtures/tiny_hal/` and `scripts/build_tiny_hal_fixture.sh`. The fixture
is generated from checked-in synthetic MAF files with `maf2hal`; the repository
does not commit the generated HAL file. Logical guide-tree IDs intentionally
differ from HAL genome names so integration tests verify node-map translation.

The fixture is designed to audit these `halLiftover` behaviors before real-data
pilots:

- exact unique whole-interval mapping;
- reverse-strand/inverted mapping;
- no returned mapping, recorded as nonspatial unaligned evidence;
- split or gapped BED output that is rejected by the extractor when exact source
  subinterval coordinates are not available;
- current lack of a proven genuine duplication case from the hand-written MAF
  fixture.

`tree-synteny audit-liftover` records raw BED output for every input block
and classifies each block as `unique_full_length`, `multi_full_length`,
`unmapped`, `split`, `gapped_or_length_changed`, or `invalid_output`. The audit
preserves rejected fragments and writes HAL/tool versions, the exact command,
the HAL checksum, and count/fraction summaries. It does not infer source
subinterval coordinates from BED6 fragments.

Successful tiny fixtures establish only that the extraction boundary, manifests,
checkpoint reuse, and conservative rejection behavior work on small synthetic
cases. They do not demonstrate biological correctness on real clades, VGP-scale
performance, or equivalence to MAF2Synteny.

The tiny-HAL expected results are checked in at
`tests/fixtures/tiny_hal/expected_results.json`. They are manually derived from
the fixture MAF blocks and are used by HAL-marked tests and the local smoke
script to verify exact target intervals, strands, audit categories, propagated
orientations, conflict classifications, and unmapped-evidence lifecycle.
## Native segment interface (experimental)

The experimental `hal-native-segments` backend uses the installed native
`halAlignedExtract --viewParentCoords` utility in one batched process per
direct child edge. It streams child/parent segment coordinates and strand into
the existing `EdgeMappingRun` schema; missing intervals remain explicit
unaligned evidence and multiple alternatives remain separate records. Leaf
initialization and the first edge extraction share the same disk-backed segment
cache, so automatic native initialization does not rerun the command for the
same child genome. The native CLI does not expose orthology, paralogy, or copy
identity: a single emitted segment is therefore only coordinate-unique
evidence, recorded with an unresolved-copy marker, and distinct target
alternatives for one child block are marked ambiguous rather than assigned an
invented copy ID. The environment contains the native executable but not HAL
C++ development headers, so no standalone C++ helper is built or required. An
explicit segment TSV is still supported for deterministic tests.

For a HAL input, extracted rows are written to an atomic disk-backed cache
keyed by HAL checksum, child/parent genome pair, tool version, and extraction
options. Cache reads are streamed, and a centered interval index performs the
child-block join without restarting a scan at the first block for every native
segment. The implementation targets `O(S log S + B log B + K)` behavior while
preserving every overlap; native input order is not assumed to be sorted.

For repeated bounded queries, `scripts/build_native_segment_index.py` builds an
atomic SQLite store with child- and parent-coordinate indexes. Metadata records
the HAL checksum, direct edge, tool version, segment count, and completion
marker. An interrupted process removes the temporary database and cannot be
mistaken for a comprehensive index; `query_index` supports overlap queries in
either coordinate frame without loading the edge into Python memory.
