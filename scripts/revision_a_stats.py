#!/usr/bin/env python3
"""Revision statistics for the A line (reviewer points A3/A6/A7/A9).

Outputs, per species, under results/revision/:
  <sp>_prevalence_ci.tsv          prevalence with Wilson 95% CI
  <sp>_threshold_sensitivity.tsv  candidate counts at prevalence 0.7/0.8/0.9
  <sp>_rarefaction.tsv            candidates vs subsampled genome number
  <sp>_lambda_fdr.tsv             BH-FDR for Pagel lambda tests
  <sp>_singlecopy_sensitivity.tsv candidates with/without the single-copy filter
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

ROOT = "/mnt/d/DxEscape_2026"
MAT = f"{ROOT}/results/phasome/matrix"
OUT = f"{ROOT}/results/revision"
SPECIES = [("e_anophelis", "e_anophelis"), ("a_nosocomialis", "a_nosocomialis"),
           ("a_pittii", "a_pittii"), ("a_xylosoxidans_clean", "a_xylosoxidans_clean")]


def wilson(k, n, z=1.96):
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return ((c - h) / d, (c + h) / d)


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


def matrices(tr):
    bpm = tr.pivot_table(index="cluster", columns="genome", values="bp", aggfunc="max")
    loc = tr.pivot_table(index="cluster", columns="genome", values="locus",
                         aggfunc="nunique")
    return bpm, loc


def passes(bpm, loc, k, prev_thr=0.8, static=None):
    present = bpm.notna()
    n_pres = present.sum(axis=1)
    prevalence = n_pres / k
    n_bp = bpm.nunique(axis=1)
    single = ((loc.where(present) == 1).sum(axis=1) / n_pres.replace(0, np.nan))
    ok = (prevalence >= prev_thr) & (n_bp > 1) & (single >= 0.9)
    if static is not None:
        ok = ok & static.reindex(bpm.index).fillna(False)
    return ok, prevalence, n_bp, single


def main():
    os.makedirs(OUT, exist_ok=True)
    rng = np.random.default_rng(20261207)
    for sp, tag in SPECIES:
        tr = pd.read_csv(f"{MAT}/{sp}_tracts_split.tsv", sep="\t")
        tr = tr.dropna(subset=["cluster"])
        genomes = sorted(tr.genome.unique())
        k = len(genomes)
        bpm, locm = matrices(tr)
        bpm = bpm.reindex(columns=genomes)
        locm = locm.reindex(columns=genomes)
        units = tr.groupby("cluster")["unit"].nunique()
        rows_per = tr.groupby(["cluster", "genome"]).size().unstack(fill_value=0)
        ambiguous = (rows_per > 1).any(axis=1)
        static = (units == 1) & (~ambiguous.reindex(units.index).fillna(False))

        # 1) prevalence CI for current candidates
        cand = pd.read_csv(f"{MAT}/{sp}_candidates_split.tsv", sep="\t")
        rows = []
        for r in cand.itertuples():
            lo, hi = wilson(r.n_genomes, k)
            rows.append(dict(cluster=r.cluster, n_genomes=r.n_genomes, n_total=k,
                             prevalence=r.prevalence, ci_lo=round(lo, 4),
                             ci_hi=round(hi, 4)))
        pd.DataFrame(rows).to_csv(f"{OUT}/{tag}_prevalence_ci.tsv", sep="\t", index=False)

        # 2) prevalence threshold sensitivity
        rows = []
        base = None
        for thr in (0.7, 0.8, 0.9):
            ok, prev, nbp, single = passes(bpm, locm, k, thr, static)
            ok = ok & (bpm.notna().sum(axis=1) > 0)
            cur = set(bpm.index[ok])
            if thr == 0.8:
                base = cur
            rows.append(dict(threshold=thr, candidates=len(cur)))
        rows.append(dict(threshold="0.8_vs_0.9_overlap", candidates=len(base)))
        pd.DataFrame(rows).to_csv(f"{OUT}/{tag}_threshold_sensitivity.tsv", sep="\t", index=False)

        # 3) rarefaction
        ks = [x for x in (5, 10, 15, 20, 25, 30, 35, 40) if x <= k - 1] + [k]
        rows = []
        for kk in ks:
            counts = []
            reps = 30 if kk < k else 1
            for _ in range(reps):
                cols = rng.choice(genomes, size=kk, replace=False)
                ok, _, _, _ = passes(bpm[cols], locm[cols], kk, 0.8, static)
                counts.append(int(ok.sum()))
            rows.append(dict(n_genomes=kk, median=float(np.median(counts)),
                             q25=float(np.percentile(counts, 25)),
                             q75=float(np.percentile(counts, 75))))
        pd.DataFrame(rows).to_csv(f"{OUT}/{tag}_rarefaction.tsv", sep="\t", index=False)

        # 4) lambda BH-FDR
        lam = pd.read_csv(f"{MAT}/{sp}_pagel_lambda_split.tsv", sep="\t")
        if len(lam):
            lam["q"] = bh(lam["p"])
            lam.to_csv(f"{OUT}/{tag}_lambda_fdr.tsv", sep="\t", index=False)

        # 5) single-copy filter sensitivity
        ok_all, prev, nbp, single = passes(bpm, locm, k, 0.8, static)
        present_any = bpm.notna().sum(axis=1) > 0
        with_sc = ok_all & present_any
        no_sc = (prev >= 0.8) & (nbp > 1) & present_any & static.reindex(bpm.index).fillna(False)
        rows = [dict(metric="candidates_with_single_copy>=0.9", value=int(with_sc.sum())),
                dict(metric="candidates_without_single_copy_filter", value=int(no_sc.sum())),
                dict(metric="extra_by_dropping_filter", value=int((no_sc & ~with_sc).sum()))]
        pd.DataFrame(rows).to_csv(f"{OUT}/{tag}_singlecopy_sensitivity.tsv",
                                  sep="\t", index=False)
        print(f"{sp}: k={k}, candidates={int(with_sc.sum())}, "
              f"rarefaction {rows[0]['value']} -> {rows[1]['value']}")


if __name__ == "__main__":
    main()
