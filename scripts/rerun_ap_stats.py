#!/usr/bin/env python3
"""Rebuild A. pittii candidate statistics after removing the GCA/GCF mirror."""
import os

import numpy as np
import pandas as pd

ROOT = r"D:\DxEscape_2026"
MAT = os.path.join(ROOT, "results", "phasome", "matrix")
OUT = os.path.join(ROOT, "results", "revision")
SUPP = os.path.join(ROOT, "Submission_Assets_2026-12-08", "A_Supplementary_Tables")


def wilson(k, n, z=1.96):
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (c - h) / d, (c + h) / d


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        idx = order[i]
        prev = min(prev, p[idx] * n / (i + 1))
        q[idx] = prev
    return q


tr = pd.read_csv(os.path.join(MAT, "a_pittii_dedup_tracts_split.tsv"), sep="\t")
cand = pd.read_csv(os.path.join(MAT, "a_pittii_dedup_candidates_split.tsv"), sep="\t")
summ = pd.read_csv(os.path.join(MAT, "a_pittii_dedup_cluster_summary_split.tsv"), sep="\t")
genomes = sorted(tr.genome.unique())
k = len(genomes)
print("genomes", k, "tracts", len(tr), "bins", len(summ), "candidates", len(cand))

# ---- prevalence CI ----
ci = []
for r in cand.itertuples():
    lo, hi = wilson(r.n_genomes, k)
    ci.append(dict(cluster=r.cluster, n_genomes=r.n_genomes, n_total=k,
                   prevalence=r.prevalence, ci_lo=round(lo, 4), ci_hi=round(hi, 4)))
ci = pd.DataFrame(ci)
ci.to_csv(os.path.join(OUT, "a_pittii_dedup_prevalence_ci.tsv"), sep="\t", index=False)

# ---- threshold sensitivity ----
prev = summ["n_genomes"] / k
static = ((~summ["units"].str.contains(";")) & (~summ["ambiguous"])
          & (summ["frac_single_copy"] >= 0.9) & (summ["n_bp"] > 1))
rows = []
sets = {}
for thr in (0.7, 0.8, 0.9):
    ok = static & (prev >= thr)
    sets[thr] = set(summ.loc[ok, "cluster"])
    rows.append(dict(threshold=thr, candidates=len(sets[thr])))
rows.append(dict(threshold="0.8_vs_0.9_overlap",
                 candidates=len(sets[0.8] & sets[0.9])))
pd.DataFrame(rows).to_csv(os.path.join(OUT, "a_pittii_dedup_threshold_sensitivity.tsv"),
                          sep="\t", index=False)
print(pd.DataFrame(rows).to_string(index=False))

# ---- rarefaction ----
bpm = tr.pivot_table(index="cluster", columns="genome", values="bp", aggfunc="max")
locm = tr.pivot_table(index="cluster", columns="genome", values="locus", aggfunc="nunique")
units = tr.groupby("cluster")["unit"].nunique()
rows_per = tr.groupby(["cluster", "genome"]).size().unstack(fill_value=0)
ambiguous = (rows_per > 1).any(axis=1)
static_raref = (units == 1) & (~ambiguous.reindex(units.index).fillna(False))

rng = np.random.default_rng(20261208)
rows = []
ks = [x for x in (5, 10, 15, 20, 25) if x <= k - 1] + [k]
for kk in ks:
    counts = []
    reps = 30 if kk < k else 1
    for _ in range(reps):
        cols = rng.choice(genomes, size=kk, replace=False)
        b = bpm[cols]
        present = b.notna()
        n_pres = present.sum(axis=1)
        single = ((locm[cols].where(present) == 1).sum(axis=1)
                  / n_pres.replace(0, np.nan))
        ok = ((n_pres / kk >= 0.8) & (b.nunique(axis=1) > 1) & (single >= 0.9)
              & static_raref.reindex(b.index).fillna(False)
              & (n_pres > 0))
        counts.append(int(ok.sum()))
    rows.append(dict(n_genomes=kk, median=float(np.median(counts)),
                     q25=float(np.percentile(counts, 25)),
                     q75=float(np.percentile(counts, 75))))
rar = pd.DataFrame(rows)
rar.to_csv(os.path.join(OUT, "a_pittii_dedup_rarefaction.tsv"), sep="\t", index=False)
print(rar.to_string(index=False))

# ---- merge lambda and build Table S2 ----
ml = pd.read_csv(os.path.join(ROOT, "work", "ap_new_ml.tsv"), sep="\t")
gb = pd.read_csv(os.path.join(ROOT, "work", "ap_new_gubbins.tsv"), sep="\t")
ml["q_ml"] = bh(ml.p)
gb["q_gubbins"] = bh(gb.p)

rep = (tr.sort_values(["cluster", "genome"])
       .drop_duplicates("cluster")[
           ["cluster", "genome", "contig", "locus", "tract", "repeat_unit",
            "repeats", "location", "strand"]])
tab = cand.merge(rep, on="cluster", how="left")
tab = tab.merge(ci[["cluster", "ci_lo", "ci_hi"]], on="cluster", how="left")
tab = tab.merge(ml[["cluster", "lambda_", "p", "q_ml"]].rename(
    columns={"lambda_": "lambda_ML", "p": "p_ML"}), on="cluster", how="left")
tab = tab.merge(gb[["cluster", "lambda_", "q_gubbins"]].rename(
    columns={"lambda_": "lambda_Gubbins"}), on="cluster", how="left")
cols = ["cluster", "n_genomes", "units", "n_bp", "bp_values", "n_loci",
        "prevalence", "frac_single_copy", "ambiguous", "genome", "contig",
        "locus", "tract", "repeat_unit", "repeats", "location", "strand",
        "ci_lo", "ci_hi", "lambda_ML", "p_ML", "q_ml", "lambda_Gubbins",
        "q_gubbins"]
tab = tab[cols]
tab.to_csv(os.path.join(MAT, "a_pittii_dedup_candidates_table.tsv"), sep="\t", index=False)
tab.to_csv(os.path.join(SUPP, "TableS2_candidates_a_pittii.tsv"), sep="\t", index=False)
print("S2 rows", len(tab), "with ML lambda", tab.lambda_ML.notna().sum())

# ---- Table S3 rows replacement ----
s3 = pd.read_csv(os.path.join(SUPP, "TableS3_sensitivity.tsv"), sep="\t")
s3 = s3[s3.species != "a_pittii"]
new = []
for r in pd.read_csv(os.path.join(OUT, "a_pittii_dedup_threshold_sensitivity.tsv"),
                     sep="\t").itertuples():
    new.append(dict(species="a_pittii", metric=f"prevalence>={r.threshold}",
                    value=r.candidates))
for r in rar.itertuples():
    new.append(dict(species="a_pittii", metric=f"rarefaction_n{int(r.n_genomes)}",
                    value=r.median))
s3 = pd.concat([s3, pd.DataFrame(new)], ignore_index=True)
order = {"e_anophelis": 0, "a_nosocomialis": 1, "a_pittii": 2,
         "a_xylosoxidans_clean": 3}
s3["o"] = s3.species.map(order)
s3 = s3.sort_values(["o", "metric"]).drop(columns="o")
s3.to_csv(os.path.join(SUPP, "TableS3_sensitivity.tsv"), sep="\t", index=False)
print("S3 rows", len(s3))
