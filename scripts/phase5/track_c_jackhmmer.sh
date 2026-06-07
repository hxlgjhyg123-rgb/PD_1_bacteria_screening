#!/bin/bash
# Track C — iterative profile search for distant homologs using jackhmmer
# (HMMER 3.4) against UHGG-90.
#
# jackhmmer is the local equivalent of PSI-BLAST / HHsuite-style profile
# iteration: build an HMM from initial hits, search again, accumulate
# distant homologs. Empirically detects 15-25% sequence identity homologs
# that pairwise BLAST misses.
#
# Outputs per Tier S query:
#   *_hits.tbl          # tabular per-sequence hit table
#   *_alignment.sto     # stockholm alignment of final iteration
#   *_run.log           # full jackhmmer log

set -euo pipefail
source ~/miniconda3/etc/profile.d/conda.sh
conda activate pdl1

UHGG=data/dbs/uhgp-90/uhgp-90.faa
OUT=results/phase5/tracks_C_hhpred
mkdir -p "$OUT/jackhmmer"

if [[ ! -f "$UHGG" ]]; then
  echo "[!] $UHGG not found"
  exit 1
fi

# 3 iterations -- balance of sensitivity vs runtime
ITERATIONS=3
# 1e-3 inclusion threshold (mid-strict)
INC_E=0.001

for FA in "$OUT"/*.fasta; do
  base=$(basename "$FA" .fasta)
  echo "=== $base ==="
  if [[ -f "$OUT/jackhmmer/${base}_hits.tbl" ]]; then
    echo "  cached, skipping"
    continue
  fi
  jackhmmer \
    --tblout "$OUT/jackhmmer/${base}_hits.tbl" \
    -A "$OUT/jackhmmer/${base}_alignment.sto" \
    -N "$ITERATIONS" \
    --incE "$INC_E" \
    --cpu 6 \
    "$FA" "$UHGG" \
    > "$OUT/jackhmmer/${base}_run.log" 2>&1
  n_hits=$(grep -vc "^#" "$OUT/jackhmmer/${base}_hits.tbl" || echo 0)
  echo "  $n_hits UHGG hits across $ITERATIONS iterations"
done

echo
echo "=== Summary ==="
for tbl in "$OUT"/jackhmmer/*_hits.tbl; do
  base=$(basename "$tbl" _hits.tbl)
  n=$(grep -vc "^#" "$tbl" || echo 0)
  echo "  $base: $n hits"
done
