#!/usr/bin/env python3
"""Functional enrichment with two backgrounds (reviewer point 8).

Background A: all split clusters that contain >=1 tract (bins).
Background B: one entry per orthologue cluster (gene-level), to avoid counting
multiple bins of the same gene as independent background units.
Fisher tests are one-sided (enrichment).
"""
import sys

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

sys.path.insert(0, "/mnt/d/DxEscape_2026/scripts")
from enrichment_bakta import category  # noqa: E402

ROOT = "/mnt/d/DxEscape_2026"
MAT = f"{ROOT}/results/phasome/matrix"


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


def run(bg, cases, label):
    bg = bg.dropna(subset=["top_product"]).copy()
    bg["cat"] = bg["top_product"].map(category)
    cases = cases.dropna(subset=["top_product"]).copy()
    cases["cat"] = cases["top_product"].map(category)
    N, K = len(bg), len(cases)
    rows = []
    for cat, nbg in bg["cat"].value_counts().items():
        a = int((cases["cat"] == cat).sum())
        b = K - a
        c = int(nbg) - a
        d = N - K - c
        if a == 0 or c < 0:
            continue
        odds, p = fisher_exact([[a, b], [c, d]], alternative="greater")
        rows.append(dict(background=label, category=cat, n_candidates=a,
                         n_background=int(nbg), frac_candidates=a / K,
                         frac_background=nbg / N, odds_ratio=odds, p=p))
    df = pd.DataFrame(rows)
    df["q"] = bh(df["p"])
    return df


def main():
    tr = pd.read_csv(f"{MAT}/e_anophelis_tracts_split.tsv", sep="\t")
    bh_bins = pd.read_csv(f"{MAT}/e_anophelis_cluster_functions_bakta_split.tsv",
                          sep="\t")
    ortho = tr[["cluster", "ortho_cluster"]].drop_duplicates("cluster")
    bh_bins = bh_bins.merge(ortho, on="cluster", how="left")
    bg_ortho = bh_bins.dropna(subset=["ortho_cluster"]).drop_duplicates("ortho_cluster")
    cases = pd.read_csv(f"{MAT}/e_anophelis_candidates_bakta_split.tsv", sep="\t")

    a = run(bh_bins, cases, "tract-containing bins")
    b = run(bg_ortho, cases, "orthologue clusters (gene-level)")
    out = pd.concat([a, b], ignore_index=True).sort_values(["background", "p"])
    out.to_csv(f"{ROOT}/results/revision/e_anophelis_enrichment_two_backgrounds.tsv",
               sep="\t", index=False)
    print(f"bins background: {len(bh_bins.dropna(subset=['top_product']))}")
    print(f"ortho background: {len(bg_ortho.dropna(subset=['top_product']))}")
    print(out[["background", "category", "n_candidates", "frac_candidates",
               "frac_background", "p", "q"]].to_string(index=False))


if __name__ == "__main__":
    main()
