#!/usr/bin/env python3
"""Per-read homopolymer haplotypes from a BAM at one locus.

For every read spanning the tract, the effective tract length is the assembly
length plus net insertions/deletions inside a small window around the tract.
This reveals within-isolate length heterogeneity (phase-variable subpopulations)
that a consensus call hides.

Usage: python3 haplotype_reads.py <bam> <contig> <loc0> <ref_len> <out.tsv> [window]
"""
import re
import subprocess
import sys
from collections import Counter

SAM = "/root/miniconda3/envs/abricate_env/bin/samtools"
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def main(bam, contig, loc, ref_len, out, win=5):
    loc = int(loc)
    ref_len = int(ref_len)
    win = int(win)
    start, end = loc - 60, loc + 60
    cmd = [SAM, "view", bam, f"{contig}:{start}-{end}"]
    rows = []
    with subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True) as p:
        for line in p.stdout:
            f = line.rstrip("\n").split("\t")
            if len(f) < 10:
                continue
            flag = int(f[1])
            if flag & 0x4 or flag & 0x100 or flag & 0x800:
                continue
            pos = int(f[3]) - 1  # 0-based ref start
            cigar = f[5]
            if cigar == "*":
                continue
            ref = pos
            ins = dele = 0
            spans = False
            for n, op in CIGAR.findall(cigar):
                n = int(n)
                if op in "M=X":
                    if ref <= loc < ref + n:
                        spans = True
                    ref += n
                elif op == "I":
                    if abs(ref - loc) <= win:
                        ins += n
                elif op in "DN":
                    if abs(ref - loc) <= win:
                        dele += n
                    ref += n
                elif op == "S":
                    continue
            if spans:
                rows.append(ref_len + ins - dele)
    hist = Counter(rows)
    with open(out, "w", encoding="utf-8") as fh:
        fh.write("length\treads\n")
        for k in sorted(hist):
            fh.write(f"{k}\t{hist[k]}\n")
    total = sum(hist.values())
    main_len = max(hist, key=hist.get) if hist else None
    print(f"{out}: {total} spanning reads; mode={main_len}; "
          f"distribution={dict(sorted(hist.items()))}")


if __name__ == "__main__":
    main(*sys.argv[1:6], *sys.argv[6:7]) if len(sys.argv) > 6 else main(*sys.argv[1:6])
