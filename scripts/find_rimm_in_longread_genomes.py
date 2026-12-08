#!/usr/bin/env python3
"""Locate the RimM homopolymer in long-read genomes and report its length."""
import glob
import subprocess

import pandas as pd
from Bio import SeqIO

ROOT = "/mnt/d/DxEscape_2026"
QUERY = f"{ROOT}/work/rimm_query.fa"
RUN_OFFSET = 250  # run starts 250 bp into the 508-bp query
RUN_LEN = 8


def load(f):
    return {r.id: str(r.seq).upper() for r in SeqIO.parse(f, "fasta")}


def main():
    man = pd.read_csv(f"{ROOT}/metadata/e_anophelis_manifest.tsv", sep="\t")
    man = man[man.accession.str.startswith("GCA_")]
    lr = pd.concat([
        pd.read_csv(f"{ROOT}/metadata/runs/ea_OXFORD_NANOPORE.tsv", sep="\t"),
        pd.read_csv(f"{ROOT}/metadata/runs/ea_PACBIO_SMRT.tsv", sep="\t")])
    for r in lr.itertuples():
        d = man[man.biosample == r.sample_accession]
        if d.empty:
            continue
        acc = d.iloc[0].accession
        hits = glob.glob(f"{ROOT}/data/genomes/e_anophelis/{acc}_*.fna")
        if not hits:
            continue
        f = hits[0]
        out = subprocess.run(["/root/bin/minimap2", "-x", "asm5", "-c",
                              f, QUERY], capture_output=True, text=True).stdout
        line = out.strip().split("\n")[0] if out.strip() else ""
        if not line:
            print(f"{r.run_accession}\t{acc}\t{r.instrument_model}\tNO_ALIGN")
            continue
        c = line.split("\t")
        tstart, tend = int(c[7]), int(c[8])
        seqs = load(f)
        seg = seqs.get(c[5], "")[tstart:tend]
        best, base = 0, "-"
        i = 0
        while i < len(seg):
            j = i
            while j + 1 < len(seg) and seg[j + 1] == seg[i]:
                j += 1
            if j - i + 1 > best:
                best, base = j - i + 1, seg[i]
            i = j + 1
        print(f"{r.run_accession}\t{acc}\t{r.instrument_model}\t"
              f"aligned={tend - tstart}\trun={best}{base}")


if __name__ == "__main__":
    main()
