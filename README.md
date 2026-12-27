# TreeSynteny

**TreeSynteny: tree-aware reconciliation of multispecies synteny blocks.**

TreeSynteny reconciles block sets along a rooted guide tree. It compares the block groupings supplied by different generators using paired alignment coordinates on each child–parent edge. The current coordinate-mapping implementation uses HAL. You can also run a reconciliation using stored mappings, without opening a HAL file.

TreeSynteny supports

- Supplied leaf blocks, saved halSynteny PSL records, and ChainNet fills with their source chains.
- Exact strand-aware projection through gaps and across multiple levels of ancestry.
- Common boundary partitions for accepted mappings and separate evidence for competing placements.
- Global families spanning multiple species, including families whose highest mapped piece is below the root.
- Checkpointed tree traversal and compact ancestry queries for individual blocks.

TreeSynteny is research software. Its family definitions describe correspondence under the supplied mappings, guide tree, and reconciliation settings. The implementation is tested on synthetic examples and saved mappings.

## Installation

Clone the repository and run the installation commands from its root.

```sh
git clone https://github.com/ytabatabaee/tree-synteny.git
cd tree-synteny
```

### Run from a HAL file on Linux

Use Micromamba to install Python 3.12, the HAL tools from Cactus 3.3.0, and the UCSC Kent utilities for ChainNet. This environment was verified on Linux x86-64. [Install Micromamba](https://mamba.readthedocs.io/en/stable/installation/micromamba-installation.html).

```sh
micromamba create --strict-channel-priority --file environment.yml
micromamba run -n treesynteny python -m pip install --no-build-isolation --no-deps .
micromamba run -n treesynteny tree-synteny run-hal --help
```

Check your decompressed input with `micromamba run -n treesynteny halStats /path/to/alignment.hal --tree`. Run workflow commands with `micromamba run -n treesynteny` or activate the environment first. For a shared cluster, follow the [Slurm installation and launch instructions](docs/HAL_WORKFLOW.md#install-on-a-slurm-cluster).

### Use saved mappings or tools you already have

Create a virtual environment with Python 3.10 or newer. The saved-mapping example below runs in this environment.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install .
tree-synteny --help
```

For live HAL input with this setup, put `halStats`, `halLiftover`, and `halSynteny` on your `PATH`. [HAL installation instructions](https://github.com/ComparativeGenomicsToolkit/hal#installation).

ChainNet uses `halStats`, `halLiftover`, and `hal2fasta` from HAL plus `faToTwoBit`, `twoBitInfo`, `pslPosTarget`, `axtChain`, `chainSort`, `chainNet`, and `netSyntenic` from UCSC. Choose native binaries for your platform and make them available on `PATH`. [UCSC Kent utilities](https://hgdownload.cse.ucsc.edu/admin/exe/).

## Usage

Use [`tree-synteny run-hal`](docs/HAL_WORKFLOW.md) to start from a HAL file and a JSON configuration with local workers or Slurm.

Use `tree-synteny run-tree` with a rooted binary Newick tree, a node-to-genome table, a leaf block source, and a coordinate-mapping backend. The block-aware policy keeps short alignment components available during reconciliation. The minimum block length applies to the final size annotation, so a short component can support a much longer block.

Use `tree-synteny reconcile-node` to compare two child block sets at a single parent. The input can be exact run tables or saved-source descriptors. The copy scope defaults to local copy IDs. A global copy scope is available for inputs that establish copy correspondence across children.

Block-aware runs preserve compatible grouping within supplied blocks by default. To refine large internal gaps, use `--block-gap-policy bounded` with `--max-merge-gap` and `--max-child-gap`. The run reports coarse blocks separately from the exact alignment evidence.

## Example

From the repository root, reconcile the bundled four-leaf tree. The stored mappings include both forward and reverse projections.

```sh
tree-synteny run-tree \
  --tree examples/pilot_tree/pilot.nwk \
  --node-map examples/pilot_tree/node-map.tsv \
  --leaf-blocks examples/pilot_tree/leaf-blocks \
  --backend fake \
  --fake-mappings examples/pilot_tree/fake-edge-mappings.tsv \
  --compact-ancestry --output-dir pilot-output

tree-synteny export-descendants --run-dir pilot-output \
  --output pilot-output/descendants.tsv
```

The run writes per-node checkpoints under `pilot-output/nodes/`. For the block-family alphabet, use `pilot-output/downward/coarse_families.tsv` and `coarse_blocks.tsv`. The `uncertainty_masks.tsv` table marks excluded intervals within coarse blocks. The fine `families.tsv`, `pieces.tsv`, and `edge_support.tsv` tables describe the evidence behind exact links. [Compact runs can export the detailed evidence on demand](docs/DOWNWARD_REFINEMENT.md). The exported `descendants.tsv` gives extant coordinates relative to the highest eligible pieces.

## Ancestral chromosome fragments

Use `reconstruct-chromosomes` on a completed block-aware run. It follows the ends of the target ancestor's coarse blocks to extant assemblies through accepted exact mappings. It scores observed joins with a two-state gain/loss model on the guide tree and assembles supported joins into linear fragments. Leaves outside the target clade contribute outgroup evidence when their block ends are traceable.

```sh
tree-synteny reconstruct-chromosomes \
  --run-dir pilot-output --tree examples/pilot_tree/pilot.nwk \
  --ancestor root --default-branch-length 0.1 --output-dir pilot-fragments
```

The output contains signed marker orders in `fragments.tsv`, candidate joins and their evidence in `joins.tsv`, and the settings and input checksums in `manifest.json`. A leaf supports a join when the two signed ends are traced to consecutive, non-overlapping blocks on the same sequence within `--max-gap` bp. A competing observed adjacency provides evidence of absence when both ends are observable. Missing, overlapping, or ambiguously placed ends contribute unknown evidence.

Gain and loss rates use the units of the supplied branch lengths. The defaults of 0.1 and 1.0 are starting values for sensitivity analysis. The example's branch length is illustrative. Use the original guide topology and branch lengths appropriate to the analysis. Singletons and unresolved fragment ends remain in the export. Fragment ends represent breaks in reconstruction support, which can include scaffold boundaries or gaps in the alignment.

The command reads saved exact evidence. For detailed checkpoints it scans the edge support TSV and stages only coarse links for families represented at the target. Compact checkpoints use the indexed SQLite evidence.

Enable `--flank-path-joins` to test open ends on neighboring blocks of the same ancestral scaffold. The pass traces covered bases from each flank through the exact mappings and requires collinear evidence from at least two of the target's child lineages. Leaf-only blocks can lie between the flanks within `--max-flank-gap` (100 kb by default). Overlaps, uncertainty masks and intervening families with ancestral placements can interrupt a bridge. Existing direct joins have priority. `direct_fragments.tsv` records the direct order and `flank_joins.tsv` records the proposed bridges and their decisions.

Use `--holdout-leaf ASSEMBLY` to exclude that assembly from both join scores while recording its observations. This holdout applies at chromosome reconstruction. The input alignment and finalized families can include the held-out assembly.

Enable `--intervening-path-joins` to run the flank pass and then test longer paths on each ancestral sequence. The additional pass tests bounded runs of existing blocks between open ends. Supporting leaves must preserve the order, orientation, and family of each observed interior block. Short unobserved intervals can contribute unknown evidence in one leaf, within 5% of the interior span and `--max-unobserved-path-bp`. Every intervening block still requires an observation in the supporting ingroup, and the path needs support from two child lineages. Existing joins, uncertainty masks, competing copies, and cycles constrain acceptance. `--max-path-blocks` bounds the search, and the flank gap limit applies to both the ancestral interval and the mapped leaf interval. The phase writes `flank_fragments.tsv` for the previous pass and `intervening_paths.tsv` for the tested paths.

## Rearrangement candidates by branch

```sh
tree-synteny branch-rearrangements --run-dir pilot-output --output-dir branch-maps
```

The command follows finalized root anchors through accepted exact links and applies the saved final block filters. Use `--min-anchor-span` to override the saved root span cutoff. `branches.tsv` summarizes the signed span links and candidates, and `events.tsv` lists breakpoint intervals and sister-lineage support. `branch-index.json` indexes the per-branch map assets.

An inversion candidate requires two changed junctions and the same uniquely mapped internal blocks in reverse order and orientation relative to the flanks. A two-junction exchange across different sequences is reported separately. Calls depend on the saved ancestral order and block resolution. Sequence ends, uncertain placements, and unsupported joins remain unresolved.

## Documentation

- [Run from a HAL file with local workers or Slurm](docs/HAL_WORKFLOW.md)
- [Input formats, reconciliation, and global exports](docs/RECONCILIATION.md)
- [Architecture](docs/ARCHITECTURE.md) and [checkpoint formats](docs/CHECKPOINT_SCHEMA.md)
- [HAL extraction](docs/HAL_EXTRACTION.md) and [halSynteny consistency](docs/HALSYNTENY_CONSISTENCY.md)
- [Visualization](docs/VISUALIZATION.md), [audit workflow](docs/REAL_DATA_AUDIT.md), and [testing](docs/TESTING.md)
