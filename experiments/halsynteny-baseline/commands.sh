#!/usr/bin/env bash
set -euo pipefail

HAL="${HAL:-data/cache/palaeognathae/PalaeognathaeAnc0.hal}"
OUT="${OUT:-halsynteny-output}"
mkdir -p "$OUT"

run_edge() {
  local child="$1"
  PYTHONPATH=src python scripts/run_halsynteny_edge.py \
    --hal "$HAL" --child "$child" --parent PalaeognathaeAnc3 --output-dir "$OUT"
}

run_edge GCF_036417845.1
run_edge GCF_036370855.1

for child in GCF_036417845.1 GCF_036370855.1; do
  for end in 100000 1000000 10000000; do
    PYTHONPATH=src python scripts/summarize_halsynteny_psl.py \
      --psl "$OUT/$child.psl" --child "$child" --parent PalaeognathaeAnc3 \
      --chrom PalaeognathaeAnc3refChr301 --start 0 --end "$end" \
      --output "$OUT/${child}.${end}.json"
  done
done
