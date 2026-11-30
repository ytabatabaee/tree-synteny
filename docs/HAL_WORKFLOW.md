# Parallel HAL workflow

`run-hal` takes a decompressed HAL file and an optional JSON configuration. It reads the HAL's named binary tree with `halStats --tree` and uses the HAL genome IDs directly. Use the example configuration to apply a 5 kb minimum span to finalized root blocks.

On a new server, clone the repository and install it into a Python 3.10 or newer environment.

```sh
git clone https://github.com/ytabatabaee/tree-synteny.git
cd tree-synteny
python -m pip install .
```

Install the [HAL tools](https://github.com/ComparativeGenomicsToolkit/hal) and put `halStats`, `halLiftover`, and `halSynteny` on `PATH` for the default workflow. Stage the decompressed `.hal` input separately. Both local and Slurm runs take its filesystem path.

```sh
tree-synteny run-hal \
  --hal /shared/data/AnuraAnc5.hal \
  --config examples/hal-workflow.json \
  --executor slurm \
  --output-dir /shared/runs/anura
```

Keep the input HAL, output directory, Python environment, and executables accessible from the workers. Use `--dry-run` to save `dry-run-plan.json` with task names and dependencies. The local executor runs the same graph in a process pool and waits for the output.

## Dependencies and resources

- Terminal halSynteny edges start independently. ChainNet prepares and shares twoBit files by genome, then starts each terminal edge when its query and target are ready.
- A parent reconciliation waits for both child edges. Its outgoing ancestral edge projects its completed blocks with the piecewise HAL liftover backend. Independent subtrees can progress at different rates.
- After root reconciliation, one finalization job closes boundaries, builds structural families, and exports the per-species blocks.

The Slurm executor uses [`sbatch` success dependencies](https://slurm.schedmd.com/sbatch.html). It returns the final job ID after submission and saves every job ID under `slurm/jobs.json`. Slurm logs are under `slurm/`. Terminal native commands, their logs, and source files are under `work/`. An initial run computes the HAL SHA-256 once during preparation. Workers verify the recorded size and modification time.

Set `execution.workers` for local execution. Set `execution.slurm.partition` and `execution.slurm.account` when your site requires them. `execution.slurm.default` accepts `cpus`, `memory` (Slurm `--mem`), and `time` (Slurm `--time`). Override any of those fields under `terminal`, `sequence`, `project`, `reconcile`, or `finalize`. Each job requests one CPU unless configured otherwise. Genome-wide ChainNet and the global finalization stage have their own resource requests.

After failed jobs have ended, use `--resume` with the same HAL and scientific settings. Completed checkpoints are reused after validation. You can change execution settings on resume. Use a fresh output directory when changing the terminal method, reconciliation, or filters.

## Terminal algorithms and filters

`terminal.method` defaults to `halsynteny`. The workflow uses the installed halSynteny defaults unless you supply `min_block_size` or `max_anchor_distance`. For `chain-net`, install `hal2fasta` and the UCSC Kent tools `faToTwoBit`, `twoBitInfo`, `pslPosTarget`, `axtChain`, `chainSort`, `chainNet`, and `netSyntenic`. Chain and net scores and sizes use the tool defaults unless configured:

- `chain_min_score`, `net_min_space`, `net_min_fill`, and `net_min_score` override the respective native flags.
- `linear_gap` accepts `medium` or `loose`. If omitted, the workflow supplies the required flag using the Cactus rule, with `medium` below a HAL branch length of 1.0 and `loose` otherwise.
- `include_haplotypes` defaults to false. Set it to true to pass `-inclHap`.

ChainNet uses the query-side net, retains nested fills, and imports the exact paired chain components. Reconciliation uses local copy IDs and inherits compatible internal gaps. Set `reconciliation.block_gap_policy` to `bounded` and configure `max_merge_gap` and `max_child_gap` to limit those gaps. `boundary_tolerance` defaults to 1 bp.

Filtering applies to the final export. `filters.min_anchor_span_bp` is the inclusive minimum span at the root. `filters.min_leaf_aligned_bp` is the inclusive minimum number of exact aligned bases in a leaf occurrence. `filters.min_species` counts leaves having such an occurrence in the same root family. Each threshold defaults to 1. The species threshold measures the presence of an exact path in each leaf; those paths can cover different parts of the anchor.

## Output

A successful finalization writes `final/COMPLETE`, `final/summary.tsv`, and one `final/<HAL-genome>.blocks.tsv` for each leaf. Each row identifies a finalized root anchor and an exact leaf occurrence reached through accepted coarse links. Leaf coordinates are zero-based and half-open. The span can enclose gaps, and the aligned base count uses the union of the reached intervals.

The unfiltered structural families, fine links, and uncertainty masks are available under `downward/`. Upward node statistics and checkpoint provenance are available under `nodes/` and `projections/`.
