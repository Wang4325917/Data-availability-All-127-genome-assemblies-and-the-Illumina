#!/usr/bin/env python3
"""Plan cross-species read validation of candidate loci (reviewer point A5).

For each species, pick up to three genomes with public Illumina runs and six
candidate loci that are variable (prevalence < 1, >=3 length alleles),
preferring informative (non-modal) tract lengths in that genome.
"""
import glob
import os
import sys

import pandas as pd

ROOT = "/mnt/d/DxEscape_2026"
MAT = f"{ROOT}/results/phasome/matrix"
OUT = f"{ROOT}/results/revision/a5_plan.tsv"
SPECIES = [("a_nosocomialis", "a_nosocomialis"),
           ("a_pittii", "a_pittii"),
           ("a_xylosoxidans_clean", "a_xylosoxidans")]
MAX_PER_SPECIES = 3
LOCI_PER_GENOME = 6


def runs_for(sp):
    p = f"{ROOT}/metadata/runs/{sp}_runs.tsv"
    if not os.path.exists(p):
        return None
    r = pd.read_csv(p, sep="\t")
    r = r[(r.instrument_platform == "ILLUMINA")
          & (r.library_strategy == "WGS")
          & (r.read_count.between(1e6, 2e7))]
    r["sample_accession"] = r["sample_accession"].astype(str)
    r = r.rename(columns={"sample_accession": "biosample"})
    return r.sort_values("base_count").drop_duplicates("biosample")


def main():
    rows = []
    for tag, sp in SPECIES:
        runs = runs_for(sp)
        if runs is None:
            print(f"{sp}: no run table yet")
            continue
        man = pd.read_csv(f"{ROOT}/metadata/{sp}_manifest.tsv", sep="\t")
        man = (man.sort_values(["assembly_name", "total_length", "accession"])
                  .drop_duplicates(["assembly_name", "total_length"]))
        man["biosample"] = man["biosample"].astype(str)
        tr = pd.read_csv(f"{MAT}/{tag}_tracts_split.tsv", sep="\t")
        cand = pd.read_csv(f"{MAT}/{tag}_candidates_split.tsv", sep="\t")
        # genomes in the matrix that have a run
        cand = cand[cand["prevalence"] < 1.0]
        cand = cand[cand["n_bp"] >= 3].sort_values("n_bp", ascending=False)
        genomes = tr["genome"].unique()
        acc2g = {}
        for g in genomes:
            acc = "_".join(g.split("_")[:2])
            acc2g[acc] = g
        man = man[man["accession"].isin(acc2g)]
        man = man.merge(runs, on="biosample", how="inner")
        man = man.drop_duplicates("accession")
        picked = 0
        for r in man.itertuples():
            if picked >= MAX_PER_SPECIES:
                break
            g = acc2g[r.accession]
            sub = tr[tr["genome"] == g]
            sub = sub[sub["cluster"].isin(set(cand["cluster"]))]
            if sub.empty:
                continue
            # informative: length differs from cluster mode
            rows_g = []
            for cl, d in sub.groupby("cluster"):
                allbp = tr[tr["cluster"] == cl]["bp"]
                mode = allbp.mode().iloc[0]
                bp = int(d.iloc[0]["bp"])
                if bp == mode:
                    continue
                rows_g.append((cl, bp, mode))
            if not rows_g:
                continue
            picked += 1
            for cl, bp, mode in rows_g[:LOCI_PER_GENOME]:
                d = sub[sub["cluster"] == cl].iloc[0]
                rows.append(dict(species=sp, genome=g, accession=r.accession,
                                 run=r.run_accession, cluster=cl,
                                 contig=d["contig"], location=int(d["location"]),
                                 ref_bp=int(d["bp"]), mode_bp=int(mode),
                                 locus=d["locus"], tract=d["tract"]))
        print(f"{sp}: {picked} genomes planned")
    pd.DataFrame(rows).to_csv(OUT, sep="\t", index=False)
    print(f"{len(rows)} loci -> {OUT}")


if __name__ == "__main__":
    main()
