#!/usr/bin/env python3
"""Split multi-tract orthologue clusters into positionally distinct loci.

A protein cluster can contain several homopolymer tracts within the same gene
(e.g. an upstream tract plus one inside the CDS).  Treating them as one locus
mixes unrelated length variants and manufactures apparent convergence, so each
tract position is promoted to its own locus:

  * offset measured from the stop codon along the gene's coding direction:
        rel = end - location     (strand +)
        rel = location - start   (strand -)
    Distance to the stop codon is stable across strains even when Prodigal
    calls slightly different start codons, so this anchors orthologous tract
    positions better than the distance to the start codon.
  * calls whose offsets differ by <5 bp are the same run reported twice; the
    longer call is kept,
  * remaining tracts are grouped into positional bins (15 bp tolerance) and
    named <ortho_cluster>|t<bin>, regardless of how many tracts a genome has.

Usage: python3 split_multi_tract.py <species> <clustered.tsv> <out_prefix> [tol]
"""
import sys

import pandas as pd


def main(sp, clustered, prefix, tol=15):
    tr = pd.read_csv(clustered, sep="\t")
    n_gen = tr["genome"].nunique()
    before = tr["cluster"].nunique()

    tr["rel"] = ((tr["end"] - tr["location"]).where(tr["strand"] > 0,
                 tr["location"] - tr["start"]))
    tr = tr.dropna(subset=["cluster", "rel"])

    # collapse near-identical calls of the same run
    tr = (tr.sort_values("bp", ascending=False)
            .drop_duplicates(["cluster", "genome", "contig", "rel"], keep="first"))
    keep = []
    for _, d in tr.sort_values("rel").groupby(["cluster", "genome", "locus"]):
        last = None
        for idx, r in d.iterrows():
            if last is not None and abs(r["rel"] - last) < 5:
                continue
            keep.append(idx)
            last = r["rel"]
    tr = tr.loc[keep]

    # positional bins: the same physical run lands within a few bp of the
    # same stop-relative offset in every genome; rank order alone would pair
    # a genome's only tract with a different site present in other genomes.
    TOL = int(tol)
    tr = tr.sort_values("rel")
    bin_id = []
    prev = {}
    cur = {}
    for cl, rel in zip(tr["cluster"], tr["rel"]):
        if cl not in cur:
            cur[cl] = 0
            prev[cl] = rel
        elif rel - prev[cl] > TOL:
            cur[cl] += 1
            prev[cl] = rel
        bin_id.append(cur[cl])
    tr["rank"] = [b + 1 for b in bin_id]
    tr["ortho_cluster"] = tr["cluster"]
    tr["cluster"] = tr["cluster"] + "|t" + tr["rank"].astype(str)

    tr.to_csv(f"{prefix}_tracts_split.tsv", sep="\t", index=False)

    g = (tr.sort_values("bp", ascending=False)
           .drop_duplicates(["cluster", "genome", "unit"]))
    agg = g.groupby("cluster").agg(
        n_genomes=("genome", "nunique"),
        units=("unit", lambda x: ";".join(sorted(set(x)))),
        n_bp=("bp", "nunique"),
        bp_values=("bp", lambda x: ";".join(str(v) for v in sorted(set(x)))),
        n_loci=("locus", "nunique"),
    )
    agg["prevalence"] = agg["n_genomes"] / n_gen
    per = (tr.groupby(["cluster", "genome"])["locus"].nunique()
             .reset_index(name="n_loci_genome"))
    single = per.groupby("cluster")["n_loci_genome"].apply(lambda x: (x == 1).mean())
    agg["frac_single_copy"] = single.reindex(agg.index)

    # A bin holding two tracts of the same genome is ambiguous: the two runs
    # are 5-15 bp apart and the positional match cannot be resolved, so it is
    # excluded from candidate testing.
    per_bin = tr.groupby(["cluster", "genome"]).size()
    ambiguous = set(per_bin[per_bin > 1].index.get_level_values("cluster"))
    agg["ambiguous"] = agg.index.isin(ambiguous)

    cand = agg[(agg["prevalence"] >= 0.8) & (agg["frac_single_copy"] >= 0.9)
               & (agg["n_bp"] > 1) & (~agg["units"].str.contains(";"))
               & (~agg["ambiguous"])].copy()
    cand = cand.sort_values(["n_bp", "n_genomes"], ascending=False)
    cand.to_csv(f"{prefix}_candidates_split.tsv", sep="\t")
    agg.to_csv(f"{prefix}_cluster_summary_split.tsv", sep="\t")
    print(f"{sp}: {n_gen} genomes, {len(tr)} tracts, clusters {before} -> "
          f"{len(agg)}, candidates {len(cand)} "
          f"({len(ambiguous)} ambiguous bins excluded)")


if __name__ == "__main__":
    main(*sys.argv[1:4], tol=sys.argv[4] if len(sys.argv) > 4 else 15)
