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

## Documentation

- [Run from a HAL file with local workers or Slurm](docs/HAL_WORKFLOW.md)
- [Input formats, reconciliation, and global exports](docs/RECONCILIATION.md)
- [Architecture](docs/ARCHITECTURE.md) and [checkpoint formats](docs/CHECKPOINT_SCHEMA.md)
- [HAL extraction](docs/HAL_EXTRACTION.md) and [halSynteny consistency](docs/HALSYNTENY_CONSISTENCY.md)
- [Visualization](docs/VISUALIZATION.md), [audit workflow](docs/REAL_DATA_AUDIT.md), and [testing](docs/TESTING.md)
