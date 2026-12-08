#!/usr/bin/env python3
"""Flank-anchored physical sites: independent check of bin tolerance.

Two tracts from different genomes are the same physical homopolymer when their
25-bp left and right flanks are identical.  This grouping is independent of the
15/30-bp positional bins, so it can adjudicate:

  * anchor drift: spread of stop-relative offsets within a physical site,
  * whether 15 bp splits one site into several bins,
  * whether 30 bp merges several sites into one bin.

Usage: python3 flank_site_analysis.py <species> <split.tsv> <tol30_split.tsv> <genome_dir> <out_prefix>
"""
import os
import sys
from collections import defaultdict

import numpy as np
import pandas as pd

FLANK = 25


def load_genomes(gdir):
    seqs = {}
    for f in os.listdir(gdir):
        if not f.endswith(".fna"):
            continue
        name = f[:-4]
        cur = None
        chunks = []
        d = {}
        with open(os.path.join(gdir, f), encoding="utf-8", errors="ignore") as fh:
            for line in fh:
                if line.startswith(">"):
                    if cur:
                        d[cur] = "".join(chunks)
                    cur = line[1:].split()[0]
                    chunks = []
                else:
                    chunks.append(line.strip())
        if cur:
            d[cur] = "".join(chunks)
        seqs[name] = d
    return seqs


def main(sp, split_path, tol30_path, gdir, prefix):
    tr = pd.read_csv(split_path, sep="\t")
    tr30 = pd.read_csv(tol30_path, sep="\t")
    bin30 = tr30.set_index(["genome", "contig", "location"])["cluster"].to_dict()
    tr = tr.dropna(subset=["cluster"])
    seqs = load_genomes(gdir)

    rows = []
    for r in tr.itertuples():
        contig = r.contig
        s = seqs.get(r.genome, {}).get(contig)
        if not s:
            continue
        loc = int(r.location)
        bp = int(r.bp)
        if loc < FLANK or loc + bp + FLANK > len(s):
            continue
        left = s[loc - FLANK:loc]
        right = s[loc + bp:loc + bp + FLANK]
        rows.append((r.cluster, r.ortho_cluster, r.genome, r.rel,
                     left + "|" + right,
                     bin30.get((r.genome, contig, loc), ""),
                     contig, loc, bp))
    df = pd.DataFrame(rows, columns=["bin15", "ortho", "genome", "rel",
                                     "site", "bin30", "contig", "location", "bp"])
    # fuzzy site clustering: exact flanks fragment by SNPs, so merge keys
    # within <=4 mismatches across the 50-bp flanks (per orthologue cluster)
    def ham(a, b):
        return sum(x != y for x, y in zip(a, b))

    site_map = {}
    for ortho, d in df.groupby("ortho"):
        reps = []
        for key in d["site"].unique():
            hit = None
            for rep in reps:
                if ham(key, rep) <= 4:
                    hit = rep
                    break
            if hit is None:
                reps.append(key)
                hit = key
            site_map[(ortho, key)] = hit
    df["site"] = [site_map[(o, s)] for o, s in zip(df["ortho"], df["site"])]
    print(f"{len(df)} tracts with flanks; {df.site.nunique()} fuzzy flank sites")

    # 1) anchor drift within physical sites (>=5 genomes)
    g = df.groupby(["ortho", "site"])["rel"]
    n = g.size()
    spread = (g.max() - g.min())[n >= 5]
    print(f"sites with >=5 genomes: {len(spread)}")
    if len(spread):
        q = np.percentile(spread, [50, 90, 95, 99])
        print("rel spread quantiles 50/90/95/99:", np.round(q, 1),
              "max", int(spread.max()), "frac >15:", round((spread > 15).mean(), 4))

    # 2) site -> number of bins
    site_bins15 = df.groupby(["ortho", "site"])["bin15"].nunique()
    site_bins30 = df[df.bin30 != ""].groupby(["ortho", "site"])["bin30"].nunique()
    print("sites split by 15bp bins:", int((site_bins15 > 1).sum()),
          "/", len(site_bins15))
    print("sites split by 30bp bins:", int((site_bins30 > 1).sum()),
          "/", len(site_bins30))

    # 3) bin -> number of physical sites
    bin_sites15 = df.groupby("bin15")["site"].nunique()
    bin_sites30 = df[df.bin30 != ""].groupby("bin30")["site"].nunique()
    print("15bp bins merging >1 site:", int((bin_sites15 > 1).sum()),
          "/", len(bin_sites15))
    print("30bp bins merging >1 site:", int((bin_sites30 > 1).sum()),
          "/", len(bin_sites30))

    out = f"{prefix}_flank_summary.tsv"
    pd.DataFrame([
        dict(metric="tracts_with_flanks", value=len(df)),
        dict(metric="distinct_flank_pairs", value=df.site.nunique()),
        dict(metric="sites_ge5_genomes", value=len(spread)),
        dict(metric="anchor_drift_p95_bp",
             value=float(np.percentile(spread, 95)) if len(spread) else np.nan),
        dict(metric="anchor_drift_max_bp", value=int(spread.max()) if len(spread) else np.nan),
        dict(metric="sites_split_by_bin15", value=int((site_bins15 > 1).sum())),
        dict(metric="sites_split_by_bin30", value=int((site_bins30 > 1).sum())),
        dict(metric="bin15_merging_sites", value=int((bin_sites15 > 1).sum())),
        dict(metric="bin30_merging_sites", value=int((bin_sites30 > 1).sum())),
    ]).to_csv(out, sep="\t", index=False)
    df.to_csv(f"{prefix}_flank_tracts.tsv", sep="\t", index=False)
    print("->", out)


if __name__ == "__main__":
    main(*sys.argv[1:6])
