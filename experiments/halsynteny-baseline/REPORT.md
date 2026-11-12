# halSynteny baseline status

## Coarse-resolution experiment (100-kb / 1-Mb)

The requested coarse run was prepared but **not launched locally**. Its exact
parameters are `--minBlockSize 100000 --maxAnchorDistance 1000000`; the
workflow defaults and manifests now record those values. The current host has
no SLURM scheduler and only approximately 41 GiB free disk, so it cannot safely
provide the requested 128-GB, 24-hour per-edge execution. No coarse PSL,
runtime, or chain statistics are claimed. The continuation commands are:

```bash
sbatch experiments/halsynteny-baseline/slurm_halsynteny_edge.sh GCF_036417845.1
sbatch experiments/halsynteny-baseline/slurm_halsynteny_edge.sh GCF_036370855.1
```

The edge runner records the exact command, captures wall/CPU/RSS metrics,
parses the entire PSL before promotion, and atomically renames only validated
outputs. The blocked coarse summaries are in `runtime-summary.tsv`,
`coarse-chain-statistics.tsv`, and `regional-chain-statistics.tsv`.

## Result

A complete Palaeognathae halSynteny baseline was **not obtained locally**.
No chain statistics or end-to-end halSynteny ancestral blocks are reported.
Incomplete PSLs are rejected by the summarizer and are never used as traversal
inputs.

HAL: `data/cache/palaeognathae/PalaeognathaeAnc0.hal`.
SHA-256: `33d29439caed203523fcb2435328a6fb9f0718d72e52c78f7142c84b406df831`.
Tool: HAL v2.2 (`.hal-env/bin/halSynteny`).
Target subtree: `GCF_036417845.1,GCF_036370855.1 -> PalaeognathaeAnc3`.

## Measured attempts

The earlier whole-edge attempt ran for 313.53 s and was interrupted before a
leaf checkpoint. A chromosome-restricted attempt used the installed advertised
option and ran for 194.69 s before interruption; it produced a zero-byte PSL.

The latest finite attempt used the same chromosome-restricted command with an
atomic temporary output and a 1,800-second limit:

```bash
env PATH="$PWD/.hal-env/bin:$PATH" halSynteny \
  data/cache/palaeognathae/PalaeognathaeAnc0.hal /tmp/halsynteny-left.psl.tmp \
  --queryGenome GCF_036417845.1 --targetGenome PalaeognathaeAnc3 \
  --queryChromosome NC_089979.1 --minBlockSize 1 --maxAnchorDistance 1000
```

It was stopped after a prolonged zero-byte run because the local session could
not safely continue unattended. The temporary file was not promoted. The
remaining blocker is therefore complete halSynteny preprocessing on the 7-GB
HAL, not parser or downstream reconciliation correctness.

The current host has HAL v2.2 installed but no `sbatch` or `sacct`, and only
approximately 41 GiB free disk. The requested 128-GB, 24-hour per-edge
execution cannot be provided safely here. No claim is made that a SLURM job was
submitted. The exact resource checks were:

```bash
command -v sbatch       # no result
command -v sacct        # no result
df -h /tmp "$PWD"      # approximately 41 GiB available
```

The installed help confirms `--queryChromosome`, but it restricts the query
genome chromosome, not an arbitrary ancestral interval. The ancestral interval
can receive mappings from multiple child chromosomes, so chromosome restriction
must be validated against native edge inventories before it is used as a fair
baseline. The supplied workflow defaults to whole-edge runs for that reason.

## Reproducible continuation

Submit the edges independently on a suitable Linux/HPC node:

```bash
sbatch experiments/halsynteny-baseline/slurm_halsynteny_edge.sh GCF_036417845.1
sbatch experiments/halsynteny-baseline/slurm_halsynteny_edge.sh GCF_036370855.1
```

The edge runner writes `.psl.tmp` first, captures wall/CPU/RSS metadata and
logs, parses the complete PSL before promotion, and only then renames it to
`.psl`. A nonempty file is not accepted by itself. The existing summarizer
refuses missing/empty PSLs and clips aligned components to 100-kb, 1-Mb, and
10-Mb ancestral windows. It reports chain spans separately from aligned
component bases and unsupported gaps, retaining parser/component provenance.

## Fair comparison currently possible

The native Method 3 / anchor-chaining results are complete and measured in
`experiments/anchor-chaining/` and `experiments/anchor-chaining-validation/`.
They cannot be called an end-to-end comparison against halSynteny until both
direct halSynteny edges complete and pass the non-empty/checksum checks.

Native cold-start indexing costs (610.93 s and 696.62 s for the two direct
edges) remain documented in the existing reports. Anchor warm-start profiles
are available for 100-kb, 1-Mb, and 10-Mb runs. No asymmetric cached-versus-
uncached comparison is presented here.

## Next step

Run the provided independent 24-hour SLURM jobs on a node with enough local
storage and memory. After both PSLs complete, summarize all three intervals, import the
complete pairwise chains through the existing halSynteny initializer, run the
same tree-aware reconciliation, and then add the final baseline rows to the
comparison tables. Until then, the precise blocker is the absence of complete
pairwise halSynteny PSL outputs because the available host lacks the required
long-lived, 128-GB-class execution environment.
