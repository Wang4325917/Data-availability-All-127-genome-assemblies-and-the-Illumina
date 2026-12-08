#!/usr/bin/env bash
# Core-SNP ML trees for the three non-EA species (reviewer point 9).
set -uo pipefail
ROOT=/mnt/d/DxEscape_2026
export PATH=/root/miniconda3/envs/parsnp/bin:$PATH
PY=/root/miniconda3/envs/parsnp/bin/python
LIST_PY=/root/miniconda3/bin/python
PARSNP=/root/miniconda3/envs/parsnp/bin/parsnp

for spec in "a_nosocomialis a_nosocomialis" "a_pittii a_pittii" "a_xylosoxidans_clean a_xylosoxidans"; do
  set -- $spec
  tag=$1; sp=$2
  list=$ROOT/work/${tag}_ml_files.txt
  $LIST_PY - "$ROOT/results/phasome/matrix/${tag}_tracts_split.tsv" "$ROOT/data/genomes/$sp" "$list" <<'PYEOF'
import os, sys
import pandas as pd
tr = pd.read_csv(sys.argv[1], sep="\t")
gdir = sys.argv[2]
genomes = sorted(tr["genome"].unique())
paths = [os.path.join(gdir, g + ".fna") for g in genomes]
paths = [p for p in paths if os.path.exists(p)]
open(sys.argv[3], "w").write("\n".join(paths) + "\n")
print(len(paths), "genomes for", sys.argv[3])
PYEOF
  ref=$(head -1 "$list")
  files=$(tail -n +2 "$list")
  echo "== $tag ref=$ref =="
  rm -rf "$ROOT/work/parsnp/${tag}_ml"
  $PY $PARSNP -r "$ref" -d $files -o "$ROOT/work/parsnp/${tag}_ml" -p 8 > "$ROOT/logs/parsnp_${tag}.log" 2>&1
  echo "$tag exit=$?"
done
echo ML_TREES_DONE
