#!/usr/bin/env python3
"""Species-level normalisation of candidate counts (reviewer point A8)."""
import glob

import pandas as pd

ROOT = "/mnt/d/DxEscape_2026"
PAIRS = [("e_anophelis", "e_anophelis"), ("a_nosocomialis", "a_nosocomialis"),
         ("a_pittii", "a_pittii"),
         ("a_xylosoxidans_clean", "a_xylosoxidans")]


def gc_and_size(paths):
    tot = gc = 0
    for f in paths:
        with open(f, encoding="utf-8", errors="ignore") as fh:
            seq = "".join(line.strip() for line in fh if not line.startswith(">"))
        tot += len(seq)
        gc += seq.count("G") + seq.count("C")
    return tot / len(paths) / 1e6, 100 * gc / tot


def main():
    rows = []
    for tag, sp in PAIRS:
        cs = pd.read_csv(f"{ROOT}/results/phasome/matrix/{tag}_cluster_summary_split.tsv",
                         sep="\t")
        tr = pd.read_csv(f"{ROOT}/results/phasome/matrix/{tag}_tracts_split.tsv", sep="\t")
        cand = pd.read_csv(f"{ROOT}/results/phasome/matrix/{tag}_candidates_split.tsv",
                           sep="\t")
        paths = []
        for g in tr["genome"].unique():
            acc = "_".join(g.split("_")[:2])
            hit = glob.glob(f"{ROOT}/data/genomes/{sp}/{acc}_*.fna")
            if hit:
                paths.append(hit[0])
        mb, gc = gc_and_size(paths)
        rows.append(dict(species=tag, genomes=tr["genome"].nunique(),
                         clusters=len(cs), candidates=len(cand),
                         cand_per_1000_clusters=round(1000 * len(cand) / len(cs), 1),
                         mean_genome_Mb=round(mb, 2), GC=round(gc, 2)))
    df = pd.DataFrame(rows)
    df.to_csv(f"{ROOT}/results/revision/a_normalization.tsv", sep="\t", index=False)
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
