#!/usr/bin/env python3
"""Compare Pagel lambda estimated on the ANI-NJ tree vs the core-SNP ML tree.

Usage: python3 lambda_tree_compare.py <nj.nwk> <ml.nwk> <nj_lambda.tsv> <ml_lambda.tsv> <out.tsv>
"""
import sys

import numpy as np
import pandas as pd
from Bio import Phylo
from scipy.stats import spearmanr


def patristic(tree):
    tips = [t.name for t in tree.get_terminals()]
    out = np.zeros((len(tips), len(tips)))
    for i, a in enumerate(tips):
        for j in range(i):
            out[i, j] = out[j, i] = tree.distance(a, tips[j])
    return tips, out


def main(nj_tree, ml_tree, nj_lam, ml_lam, out):
    nj = pd.read_csv(nj_lam, sep="\t")
    ml = pd.read_csv(ml_lam, sep="\t")
    m = nj.merge(ml, on="cluster", suffixes=("_nj", "_ml"))
    rho, p = spearmanr(m["lambda__nj"], m["lambda__ml"])
    m["abs_diff"] = (m["lambda__nj"] - m["lambda__ml"]).abs()
    m.to_csv(out, sep="\t", index=False)
    print(f"clusters compared: {len(m)}")
    print(f"lambda mean NJ={m['lambda__nj'].mean():.4f} ML={m['lambda__ml'].mean():.4f}")
    print(f"Spearman rho={rho:.4f} p={p:.2e}")
    print(f"|diff|>0.1: {(m['abs_diff'] > 0.1).sum()}  max diff {m['abs_diff'].max():.3f}")
    print(f"lambda<0.8 NJ={(m['lambda__nj'] < 0.8).sum()} ML={(m['lambda__ml'] < 0.8).sum()}")
    tn, dn = patristic(Phylo.read(nj_tree, "newick"))
    tm, dm = patristic(Phylo.read(ml_tree, "newick"))
    common = sorted(set(tn) & set(tm))
    i_n = [tn.index(x) for x in common]
    i_m = [tm.index(x) for x in common]
    a = dn[np.ix_(i_n, i_n)][np.triu_indices(len(common), 1)]
    b = dm[np.ix_(i_m, i_m)][np.triu_indices(len(common), 1)]
    print(f"tips NJ={len(tn)} ML={len(tm)} common={len(common)}")
    print(f"patristic Pearson r={np.corrcoef(a, b)[0, 1]:.4f}")


if __name__ == "__main__":
    main(*sys.argv[1:6])
