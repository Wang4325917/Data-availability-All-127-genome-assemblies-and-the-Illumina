#!/usr/bin/env bash
# Rebuild the A. pittii core-SNP tree and lambda after removing the
# GCA_059815925.1 / GCF_059815925.1 mirror duplicate.
set -euo pipefail
ROOT=${ROOT:-/mnt/d/DxEscape_2026}
cd "$ROOT"

# 1. Genome list without the duplicate (30 unique assemblies)
grep -v "GCF_059815925" work/a_pittii_ml_files.txt > work/a_pittii_dedup_files.txt

# 2. Core-genome alignment and Parsnp/RAxML tree
export PATH=/root/miniconda3/envs/parsnp/bin:$PATH
ref=$(head -1 work/a_pittii_dedup_files.txt)
files=$(tail -n +2 work/a_pittii_dedup_files.txt)
rm -rf work/parsnp/a_pittii_dedup
parsnp -r "$ref" -d $files -o work/parsnp/a_pittii_dedup -p 8

# 3. Core alignment and SNP alignment
harvesttools -x work/parsnp/a_pittii_dedup/parsnp.xmfa -M work/parsnp/a_pittii_dedup/core.aln.fa
harvesttools -x work/parsnp/a_pittii_dedup/parsnp.xmfa -S work/parsnp/a_pittii_dedup/core.snps.fa

# 4. FastTree sensitivity tree
FastTree -gtr -nt work/parsnp/a_pittii_dedup/core.snps.fa \
  > work/parsnp/a_pittii_dedup/a_pittii_ft_dedup.nwk

# 5. Gubbins on the 30-genome core alignment
export PATH=/root/miniconda3/envs/gubbins2/bin:$PATH
cd work/gubbins
run_gubbins.py -p ap_dedup --threads 8 \
  --starting-tree ../parsnp/a_pittii_dedup/parsnp.tree \
  ../parsnp/a_pittii_dedup/core.aln.fa
cd "$ROOT"

# 6. Midpoint-root trees and strip .fna suffixes, then estimate lambda
/root/miniconda3/bin/python - <<'PY'
from Bio import Phylo
pairs = [
    ("work/parsnp/a_pittii_dedup/parsnp.tree", "work/parsnp/a_pittii_dedup/a_pittii_ml_dedup.nwk"),
    ("work/parsnp/a_pittii_dedup/a_pittii_ft_dedup.nwk", "work/parsnp/a_pittii_dedup/a_pittii_ft_dedup_rooted.nwk"),
    ("work/gubbins/ap_dedup.final_tree.tre", "work/gubbins/ap_dedup_rooted.nwk"),
]
for src, dst in pairs:
    t = Phylo.read(src, "newick")
    for c in t.get_terminals():
        c.name = c.name.replace(".fna", "")
    t.root_at_midpoint()
    Phylo.write(t, dst, "newick")
PY
for tree in work/parsnp/a_pittii_dedup/a_pittii_ml_dedup.nwk \
            work/parsnp/a_pittii_dedup/a_pittii_ft_dedup_rooted.nwk \
            work/gubbins/ap_dedup_rooted.nwk; do
  name=$(basename "$tree" .nwk)
  /root/miniconda3/bin/python scripts/pagel_lambda.py "$tree" \
    results/phasome/matrix/a_pittii_tracts_split.tsv \
    results/phasome/matrix/a_pittii_candidates_split.tsv \
    "work/${name}_lambda.tsv"
done
