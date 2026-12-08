#!/usr/bin/env python3
"""Build a neighbour-joining tree from a skani triangle matrix.

The skani triangle file starts with the genome count, then one row per genome:
name<TAB>ANI vs all previous genomes.

Usage: python3 build_tree.py <triangle.txt> <out.newick>
"""
import os
import sys

from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor


def main(tri, out):
    with open(tri, encoding="utf-8") as fh:
        lines = [l for l in fh.read().strip().splitlines() if l]
    body = lines[1:]
    names, rows = [], []
    for k, line in enumerate(body):
        parts = line.rstrip("\n").split("\t")
        names.append(os.path.basename(parts[0]).replace(".fna", ""))
        vals = [100.0 - float(x) for x in parts[1:] if x]
        if len(vals) != k:
            raise SystemExit(f"row {k}: expected {k} values, got {len(vals)}")
        rows.append(vals + [0.0])
    dm = DistanceMatrix(names, rows)
    tree = DistanceTreeConstructor().nj(dm)
    tree.root_at_midpoint()
    tree.ladderize()
    with open(out, "w", encoding="utf-8") as fh:
        fh.write(tree.format("newick"))
    print(f"{len(names)} tips -> {out}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
