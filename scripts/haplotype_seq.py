#!/usr/bin/env python3
"""Per-read homopolymer length from long reads, using the aligned read bases.

Unlike haplotype_reads.py (which uses CIGAR indel counts only), this walks the
aligned read sequence around the tract and counts the longest run of the tract
base in the read itself.  Useful for noisy long reads where CIGAR arithmetic
accumulates error.

Usage:
  python3 haplotype_seq.py <bam> <contig> <loc0> <ref_len> <base> <out.tsv> [win]
"""
import re
import subprocess
import sys
from collections import Counter

SAM = "/root/miniconda3/envs/abricate_env/bin/samtools"
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def main(bam, contig, loc, ref_len, base, out, win=3):
    loc, ref_len, win = int(loc), int(ref_len), int(win)
    start, end = loc - 60, loc + 60
    cmd = [SAM, "view", bam, f"{contig}:{start}-{end}"]
    cig = Counter()
    seqc = Counter()
    with subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True) as p:
        for line in p.stdout:
            f = line.rstrip("\n").split("\t")
            if len(f) < 11:
                continue
            flag = int(f[1])
            if flag & 0x4 or flag & 0x100 or flag & 0x800:
                continue
            pos = int(f[3]) - 1
            cigar = f[5]
            seq = f[9]
            if cigar == "*" or seq == "*":
                continue
            ref, rd, ins = pos, 0, 0
            pieces = []
            spans = False
            for n, op in CIGAR.findall(cigar):
                n = int(n)
                if op in "M=X":
                    if ref <= loc < ref + n:
                        spans = True
                    # collect read bases over the window
                    a = max(ref, loc - win)
                    b = min(ref + n, loc + ref_len + win)
                    if a < b:
                        pieces.append(seq[rd + (a - ref):rd + (b - ref)])
                    ref += n
                    rd += n
                elif op == "I":
                    if abs(ref - loc) <= win:
                        ins += n
                        pieces.append(seq[rd:rd + n])
                    rd += n
                elif op in "DN":
                    if ref <= loc < ref + n:
                        spans = True
                    ref += n
                elif op == "S":
                    rd += n
            if not spans:
                continue
            cig[ref_len + ins] += 1
            s = "".join(pieces).upper()
            best = 0
            for m in re.finditer(f"{base}+", s):
                best = max(best, len(m.group()))
            if best:
                seqc[best] += 1
    with open(out, "w", encoding="utf-8") as fh:
        fh.write("length\tcigar_reads\tseq_reads\n")
        for v in sorted(set(cig) | set(seqc)):
            fh.write(f"{v}\t{cig.get(v, 0)}\t{seqc.get(v, 0)}\n")
    n = sum(cig.values())
    print(f"{n} spanning reads; cigar mode={cig.most_common(1)}; "
          f"seq mode={seqc.most_common(1)}")


if __name__ == "__main__":
    main(*sys.argv[1:7], win=sys.argv[7] if len(sys.argv) > 7 else 3)
