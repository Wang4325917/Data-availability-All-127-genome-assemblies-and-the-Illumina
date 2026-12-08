#!/usr/bin/env bash
# Run Gubbins for A. pittii and A. xylosoxidans after the EA run finishes.
set -uo pipefail
ROOT=/mnt/d/DxEscape_2026
export PATH=/root/miniconda3/envs/gubbins2/bin:$PATH
cd "$ROOT/work/gubbins"

for i in $(seq 1 240); do
  [ -s ea.final_tree.tre ] && break
  sleep 60
done
[ -s ea.final_tree.tre ] || { echo "EA never finished"; exit 1; }

for spec in "ap a_pittii" "ax a_xylosoxidans_clean"; do
  set -- $spec
  p=$1; sp=$2
  [ -s "${p}.final_tree.tre" ] && { echo "$p exists"; continue; }
  echo "== gubbins $p =="
  run_gubbins.py -p "$p" --threads 8 \
    --starting-tree "../parsnp/${sp}_ml/parsnp.tree" \
    "../parsnp/${sp}_ml/core.aln.fa" > "../../logs/gubbins_${p}.log" 2>&1
  echo "$p exit=$?"
done
echo GUBBINS_CHAIN_DONE
