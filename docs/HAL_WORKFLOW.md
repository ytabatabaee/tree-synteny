# Parallel HAL workflow

`run-hal` takes a decompressed HAL file and an optional JSON configuration. It reads the HAL's named binary tree with `halStats --tree` and uses the HAL genome IDs directly. Use the example configuration to apply a 5 kb minimum span to finalized root blocks.

For a local run, install the environment and choose `--executor local`. [Installation instructions](../README.md#installation).

## Install on a Slurm cluster

From the repository root, set `treesynteny_env` to an absolute path on storage shared by the login and compute nodes. Create the environment once, then use the same path for each command.

```sh
treesynteny_env=/shared/path/treesynteny-env
micromamba create --strict-channel-priority --prefix "$treesynteny_env" --file environment.yml
micromamba run -p "$treesynteny_env" python -m pip install --no-build-isolation --no-deps .
micromamba run -p "$treesynteny_env" halStats /shared/data/AnuraAnc5.hal --tree
```

Set the account and partition in your configuration if required by your cluster. On Expanse, export `SBATCH_CONSTRAINT=lustre` before launching a workflow that uses Lustre. To inspect the tasks and their dependencies before submitting jobs, add `--dry-run` to the command below. [Expanse storage guide](https://www.sdsc.edu/systems/expanse/user_guide.html#storage).

```sh
micromamba run -p "$treesynteny_env" tree-synteny run-hal \
  --hal /shared/data/AnuraAnc5.hal \
  --config examples/hal-workflow.json \
  --executor slurm \
  --output-dir /shared/runs/anura
```

Keep the input HAL and output directory on shared storage too. A dry run saves `dry-run-plan.json`. The local executor runs the same graph in a process pool and waits for the output.

## Dependencies and resources

- Terminal halSynteny edges start independently. ChainNet prepares and shares twoBit files by genome, then starts each terminal edge when its query and target are ready.
- A parent reconciliation waits for both child edges. Its outgoing ancestral edge projects its completed blocks with the piecewise HAL liftover backend. Independent subtrees can progress at different rates.
- After root reconciliation, one finalization job closes boundaries, builds structural families, and exports the per-species blocks.

The Slurm executor uses [`sbatch` success dependencies](https://slurm.schedmd.com/sbatch.html). It returns the final job ID after submission and saves every job ID under `slurm/jobs.json`. Slurm logs are under `slurm/`. Terminal native commands, their logs, and source files are under `work/`. An initial run computes the HAL SHA-256 once during preparation. Workers verify the recorded size and modification time.

Set `execution.workers` for local execution. Set `execution.slurm.partition` and `execution.slurm.account` when your site requires them. `execution.slurm.default` accepts `cpus`, `memory` (Slurm `--mem`), and `time` (Slurm `--time`). Override any of those fields under `terminal`, `sequence`, `project`, `reconcile`, or `finalize`. Each job requests one CPU unless configured otherwise. Genome-wide ChainNet and the global finalization stage have their own resource requests.

Set `TREE_SYNTENY_MEMORY_LOG=1` in the worker environment to record peak resident memory at projection and finalization milestones. Projection logs include elapsed times for evidence loading, HAL liftover, PSL parsing, overlap checks, and checkpoint writing. The liftover line also reports child-process peak resident memory.

After failed jobs have ended, use `--resume` with the same HAL, scientific settings, and output mode. Completed checkpoints are reused after validation. You can change execution settings on resume. Use a fresh output directory when changing the terminal method, reconciliation, filters, or output mode.

ChainNet terminals also save a completion record for each successful external command under `work/terminal-*/chain-net/`. A retry verifies the saved files and resumes from the first unfinished or invalid stage. The record stores the inputs, command, elapsed time, and output checksums. Older attempts without these records start a new stage cache.

Compact output stores repeated ChainNet provenance once per consecutive group in terminal edge tables. TreeSynteny readers expand those values when reading the tables and continue to accept full TSVs from older runs.

## Terminal algorithms and filters

`terminal.method` defaults to `halsynteny`. The workflow uses the installed halSynteny defaults unless you supply `min_block_size` or `max_anchor_distance`. To choose ChainNet, set `terminal.method` to `chain-net`. The bundled environment provides the tools for both methods. Use the following settings to override the native chain and net defaults.

- `chain_min_score`, `net_min_space`, `net_min_fill`, and `net_min_score` override the respective native flags.
- `linear_gap` accepts `medium` or `loose`. If omitted, the workflow supplies the required flag using the Cactus rule, with `medium` below a HAL branch length of 1.0 and `loose` otherwise.
- `include_haplotypes` defaults to false. Set it to true to pass `-inclHap`.

ChainNet uses the query-side net, retains nested fills, and imports the exact paired chain components. Reconciliation uses local copy IDs and inherits compatible internal gaps. Set `reconciliation.block_gap_policy` to `bounded` and configure `max_merge_gap` and `max_child_gap` to limit those gaps. `boundary_tolerance` defaults to 1 bp.

Filtering applies to the final export. `filters.min_anchor_span_bp` is the inclusive minimum span at the root. `filters.min_leaf_aligned_bp` is the inclusive minimum number of exact aligned bases in a leaf occurrence. `filters.min_species` counts leaves having such an occurrence in the same root family. Each threshold defaults to 1. The species threshold measures the presence of an exact path in each leaf; those paths can cover different parts of the anchor.

## Output

A successful finalization writes `final/COMPLETE`, `final/summary.tsv`, and one `final/<HAL-genome>.blocks.tsv` for each leaf. Each row identifies a finalized root anchor and an exact leaf occurrence reached through accepted coarse links. Leaf coordinates are zero-based and half-open. The span can enclose gaps, and the aligned base count uses the union of the reached intervals.

The unfiltered structural families, fine links, and uncertainty masks are available under `downward/`. Upward node statistics and checkpoint provenance are available under `nodes/` and `projections/`.

Add this section to the configuration to reduce disk use:

```json
{
  "output": {
    "mode": "compact"
  }
}
```

Compact mode keeps the same final tables, structural families, uncertainty masks, raw alignments, and exact edge mappings. Reconciliation retains summary counts and skips the detailed atomic interval, provenance, conflict, and merge reports. Ancestral projection retains edge-level statistics and per-block states. Finalization retains breakpoint counts and skips the per-breakpoint JSON report.

Compact terminal and projection checkpoints store their mapping tables as gzip-compressed TSVs. Repeated command strings are encoded once per consecutive group of identical commands. The workflow records the executed commands in the checkpoint provenance, and its readers recover every mapping field. Where supported, reconciliation shares the saved edge tables through hard links. Use the default mode, `full`, for tools that need the detailed audit tables or individual breakpoint events.

To recover disk space from completed checkpoints, first inspect what can be compressed:

```bash
tree-synteny compress-mappings RUN_DIRECTORY
tree-synteny compress-mappings RUN_DIRECTORY --apply
```

Run `--apply` while the selected workflows are idle and their consumers use compression-aware TreeSynteny code. The command verifies the compressed data before replacing the plain edge tables, preserves their logical checksums and manifests, and skips files with hard links outside the selected directories. Supplying multiple idle run directories allows the command to compress their shared tables together. Use `export-finalized-evidence` to obtain ordinary TSVs for external analysis.

Multi-child checkpoints retain exact evidence, projection issues, and boundary-rejection counts. They omit per-block support and per-boundary JSONL reports. To preview removal of those reports from older completed checkpoints, run `tree-synteny prune-polytomy-audits RUN_DIRECTORY`. Add `--apply` after all checkpoint consumers have been upgraded to this version. Pruning keeps the original manifests and their dependency hashes.

For large multi-child nodes, set `TREE_SYNTENY_POLYTOMY_BACKEND=spill` in the reconciliation worker environment. The disk-backed mode groups all placements of each original occurrence before comparing overlaps in ancestor coordinates. It uses temporary disk space in the workflow directory and retains the same published checkpoint tables.
