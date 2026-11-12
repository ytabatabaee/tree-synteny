#!/usr/bin/env bash
#SBATCH --job-name=halsynteny-edge
#SBATCH --time=24:00:00
#SBATCH --mem=128G
#SBATCH --cpus-per-task=2
#SBATCH --output=halsynteny-edge-%j.out
set -euo pipefail
child="${1:?pass a child genome, e.g. GCF_036417845.1}"
module load cactus/3.3.0 2>/dev/null || true
export PATH="${HAL_ENV:-$PWD/.hal-env/bin}:$PATH"
export PYTHONPATH=src
exec python scripts/run_halsynteny_edge.py \
  --hal data/cache/palaeognathae/PalaeognathaeAnc0.hal \
  --child "$child" --parent PalaeognathaeAnc3 --output-dir "${OUT:-halsynteny-output}" \
  --min-block-size "${MIN_BLOCK_SIZE:-100000}" \
  --max-anchor-distance "${MAX_ANCHOR_DISTANCE:-1000000}"
