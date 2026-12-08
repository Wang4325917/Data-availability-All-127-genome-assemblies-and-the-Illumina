#!/usr/bin/env python3
"""Estimate Pagel's lambda for candidate SSR tract lengths on a tree.

Usage: python3 pagel_lambda.py <tree.nwk> <clustered.tsv> <candidates.tsv> <out.tsv>
"""
import sys

import numpy as np
import pandas as pd
from Bio import Phylo
from scipy.optimize import minimize_scalar
from scipy.stats import chi2


def ancestor_chains(tree):
    chains = {}

    def walk(clade, chain):
        chain = chain + [clade]
        if clade.is_terminal():
            chains[clade.name] = chain
        else:
            for c in clade.clades:
                walk(c, chain)

    walk(tree.root, [])
    return chains


def vcv(chains, names):
    n = len(names)
    C = np.zeros((n, n))
    for i, a in enumerate(names):
        ca = chains[a]
        C[i, i] = sum(c.branch_length or 0.0 for c in ca)
        for j in range(i):
            cb = chains[names[j]]
            k = 0
            while k < len(ca) and k < len(cb) and ca[k] is cb[k]:
                k += 1
            C[i, j] = C[j, i] = sum(c.branch_length or 0.0 for c in ca[:k])
    return C


def negloglik(lam, C, x):
    V = C.copy()
    off = ~np.eye(len(x), dtype=bool)
    V[off] *= lam
    sign, logdet = np.linalg.slogdet(V)
    if sign <= 0:
        return 1e12
    Vi = np.linalg.inv(V)
    one = np.ones(len(x))
    mu = (one @ Vi @ x) / (one @ Vi @ one)
    r = x - mu
    return 0.5 * (logdet + r @ Vi @ r)


def estimate(C, x):
    if np.ptp(x) == 0:
        return np.nan, np.nan
    res = minimize_scalar(lambda l: negloglik(l, C, x), bounds=(0, 1),
                          method="bounded")
    stat = max(0.0, 2 * (-res.fun + negloglik(0.0, C, x)))
    p = 0.5 * chi2.sf(stat, 1) if stat > 0 else 1.0
    return float(res.x), p


def main(tree_path, clustered, candidates, out):
    tree = Phylo.read(tree_path, "newick")
    chains = ancestor_chains(tree)
    tips = sorted(chains)
    Cfull = vcv(chains, tips)
    idx = {t: i for i, t in enumerate(tips)}

    tr = pd.read_csv(clustered, sep="\t")
    tr["genome"] = tr["genome"].str.replace(r"\.gbk$", "", regex=True)
    cand = pd.read_csv(candidates, sep="\t")
    rows = []
    for cl in cand["cluster"]:
        d = (tr[tr["cluster"] == cl].sort_values("bp", ascending=False)
               .drop_duplicates("genome"))
        d = d[d["genome"].isin(tips)]
        if len(d) < 0.8 * len(tips) or d["bp"].nunique() < 2:
            continue
        sub = [idx[t] for t in d["genome"]]
        C = Cfull[np.ix_(sub, sub)]
        lam, p = estimate(C, d["bp"].to_numpy(float))
        if np.isnan(lam):
            continue
        rows.append(dict(cluster=cl, n=len(d), n_bp=int(d["bp"].nunique()),
                         lambda_=round(lam, 3), p=round(p, 4),
                         bp_values=";".join(str(int(v)) for v in sorted(set(d["bp"])))))
    res = pd.DataFrame(rows).sort_values("p")
    res.to_csv(out, sep="\t", index=False)
    print(f"{len(res)} candidate traits tested -> {out}")
    if len(res):
        print(res.head(10).to_string(index=False))


if __name__ == "__main__":
    main(*sys.argv[1:5])
