#!/usr/bin/env python3
"""Functional enrichment of candidate phase-variable loci vs all genes.

Background: every split protein cluster with a Bakta product.
Cases: candidate loci (optionally split into intragenic / intergenic).

Usage: python3 enrichment_bakta.py <cluster_functions.tsv> <candidates.tsv> <out_prefix>
"""
import sys
from collections import Counter

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact


def category(p):
    if pd.isna(p):
        return "unknown"
    s = str(p).lower()
    if "hypothetical" in s or s.startswith("duf") or "uncharacterized" in s:
        return "hypothetical/DUF"
    if any(k in s for k in ["transcriptional regulator", "sigma factor",
                            "two-component", "histidine kinase", "hth",
                            "helix-turn-helix", "crp", "fnr", "tetr", "luxr",
                            "arac", "gntr", "asnc", "response regulator"]):
        return "transcriptional regulation/signal"
    if any(k in s for k in ["tonb", "transporter", "mfs", "rnd", "abc ",
                            "efflux", "permease", "channel", "porin", "receptor",
                            "outer membrane", "omp"]):
        return "transport/efflux/membrane"
    if any(k in s for k in ["transferase", "synthase", "dehydrogenase",
                            "hydrolase", "oxidase", "reductase", "kinase",
                            "phosphatase", "epimerase", "mutase", "lyase",
                            "isomerase", "fucosidase", "hydratase", "peptidase",
                            "lipase", "esterase"]):
        return "enzyme/metabolism"
    if any(k in s for k in ["lipoprotein", "fimbri", "pili", "glycosyl",
                            "capsul", "t9ss", "wg repeat", "adhesin"]):
        return "surface/host interaction"
    return "other"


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


def enrich(bg, cases, label, out):
    bg_c = bg["cat"].value_counts()
    ca_c = cases["cat"].value_counts()
    rows = []
    N, K = len(bg), len(cases)
    for cat in bg_c.index:
        a = int(ca_c.get(cat, 0))
        b = K - a
        c = int(bg_c[cat]) - a
        d = N - K - c
        if a == 0:
            continue
        odds, p = fisher_exact([[a, b], [c, d]], alternative="greater")
        rows.append(dict(scope=label, category=cat, n_candidates=a,
                         n_background=int(bg_c[cat]),
                         frac_candidates=round(a / K, 4),
                         frac_background=round(bg_c[cat] / N, 4),
                         odds_ratio=round(odds, 3), p=p))
    df = pd.DataFrame(rows)
    df["q"] = bh(df["p"])
    df = df.sort_values("p")
    df.to_csv(f"{out}_categories.tsv", sep="\t", index=False)
    print(f"\n== {label} (cases={K}, background={N})")
    print(df[["category", "n_candidates", "frac_candidates",
              "frac_background", "p", "q"]].to_string(index=False))
    return df


def main(bg_path, cand_path, out):
    bg = pd.read_csv(bg_path, sep="\t")
    bg = bg.dropna(subset=["top_product"]).copy()
    bg["cat"] = bg["top_product"].map(category)
    cd = pd.read_csv(cand_path, sep="\t")
    cd = cd.dropna(subset=["top_product"]).copy()
    cd["cat"] = cd["top_product"].map(category)
    cd["intragenic"] = cd["n_overlap"] / cd["n_annotated"] > 0.5

    all_df = enrich(bg, cd, "all candidates", out)
    intra = enrich(bg, cd[cd["intragenic"]], "intragenic", out)
    inter = enrich(bg, cd[~cd["intragenic"]], "intergenic/promoter", out)
    pd.concat([all_df, intra, inter]).to_csv(f"{out}_combined.tsv",
                                             sep="\t", index=False)


if __name__ == "__main__":
    main(*sys.argv[1:4])
