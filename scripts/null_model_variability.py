#!/usr/bin/env python3
"""Null model for candidate variability (reviewer point 17).

For each candidate-eligible bin, compute the probability that its genomes would
show >=2 distinct tract lengths if lengths were drawn independently from each
genome's global length distribution.  Summing gives the expected number of
variable bins under a no-site-specific-variation null, to compare with the
observed number.
"""
import sys
from collections import Counter

import numpy as np
import pandas as pd


def main(tag):
    tr = pd.read_csv(f"/mnt/d/DxEscape_2026/results/phasome/matrix/{tag}_tracts_split.tsv",
                     sep="\t").dropna(subset=["cluster"])
    # per-genome length distribution
    dist = {}
    for g, d in tr.groupby("genome"):
        c = Counter(d["bp"])
        n = sum(c.values())
        dist[g] = {k: v / n for k, v in c.items()}

    # eligible bins: prevalence >= 0.8, single copy per genome
    n_gen = tr["genome"].nunique()
    rows = []
    for cl, d in tr.groupby("cluster"):
        d = d.drop_duplicates("genome")
        if d["genome"].nunique() < 0.8 * n_gen:
            continue
        if (d.groupby("genome").size() > 1).any():
            continue
        rows.append((cl, d[["genome", "bp"]]))
    observed = sum(1 for _, d in rows if d["bp"].nunique() > 1)

    lengths = sorted({int(x) for x in tr["bp"].unique()})
    expected = 0.0
    for cl, d in rows:
        probs = []
        for g, bp in zip(d["genome"], d["bp"]):
            p = dist[g]
            probs.append([p.get(l, 0.0) for l in lengths])
        # P(all genomes share the same length)
        P = 0.0
        for j in range(len(lengths)):
            prod = 1.0
            for i in range(len(d)):
                prod *= probs[i][j]
            P += prod
        expected += 1 - P
    print(f"{tag}: eligible bins={len(rows)}, observed variable={observed}, "
          f"expected under null={expected:.1f}, ratio={observed/expected:.3f}")


if __name__ == "__main__":
    main(sys.argv[1])
