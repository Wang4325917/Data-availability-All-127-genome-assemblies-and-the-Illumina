#!/usr/bin/env python3
"""Supplementary tables for the A line (reviewer point A10).

TableS1: per-genome metadata, ANI to species reference, inclusion status
TableS2: candidate loci with coordinates, prevalence CI, lambda and function
TableS3: sensitivity summaries (prevalence thresholds and rarefaction)
"""
import glob
import os

import pandas as pd

ROOT = "/mnt/d/DxEscape_2026"
MAT = f"{ROOT}/results/phasome/matrix"
QC = f"{ROOT}/results/qc"
OUT = f"{ROOT}/results/supp"
SPECIES = [("e_anophelis", "e_anophelis", "ani_eanophelis_vs_Ag1.tsv"),
           ("a_nosocomialis", "a_nosocomialis", "a_nosocomialis_vs_ref.tsv"),
           ("a_pittii", "a_pittii", "a_pittii_vs_ref.tsv"),
           ("a_xylosoxidans", "a_xylosoxidans_clean", "a_xylosoxidans_vs_ref.tsv")]


def ani_map(path):
    d = pd.read_csv(path, sep="\t")
    d["accession"] = d["Query_file"].str.extract(r"/(GC[AF]_\d+\.\d+)_")
    d = d.sort_values("ANI", ascending=False).drop_duplicates("accession")
    return d.set_index("accession")[["ANI", "Align_fraction_query"]]


def main():
    os.makedirs(OUT, exist_ok=True)
    for sp, tag, ani_file in SPECIES:
        man = pd.read_csv(f"{ROOT}/metadata/{sp}_manifest.tsv", sep="\t")
        man = (man.sort_values(["assembly_name", "total_length", "accession"])
                  .drop_duplicates(["assembly_name", "total_length"]))
        tr = pd.read_csv(f"{MAT}/{tag}_tracts_split.tsv", sep="\t")
        used = set(tr["genome"].unique())

        def used_flag(row):
            if any(g.startswith(row["accession"]) for g in used):
                return True
            asm = str(row.get("assembly_name", ""))
            asm_norm = "".join(c if c.isalnum() else "_" for c in asm)
            return bool(asm) and any(asm in g or asm_norm in g for g in used)

        man["in_matrix"] = man.apply(used_flag, axis=1)

        matched = set()
        for g in used:
            for a in man.loc[man["in_matrix"], "accession"]:
                if g.startswith(a):
                    matched.add(g)
            for a, asm in zip(man.loc[man["in_matrix"], "accession"],
                              man.loc[man["in_matrix"], "assembly_name"]):
                asm_norm = "".join(c if c.isalnum() else "_" for c in str(asm))
                if asm_norm and asm_norm in g:
                    matched.add(g)
        extra = []
        for g in sorted(used - matched):
            acc = g.split("_")[0] + "_" + g.split("_")[1]
            cand_rows = man[man["assembly_name"].map(
                lambda a: "".join(c if c.isalnum() else "_" for c in str(a)) in g)]
            if len(cand_rows):
                r = cand_rows.iloc[0].copy()
                r["accession"] = acc
                r["in_matrix"] = True
                extra.append(r)
            else:
                extra.append(pd.Series({"accession": acc, "in_matrix": True}))
        if extra:
            man = pd.concat([man, pd.DataFrame(extra)], ignore_index=True)
        ani_path = f"{ROOT}/results/{ani_file}"
        if os.path.exists(ani_path):
            am = ani_map(ani_path)
            man["ANI_ref"] = man["accession"].map(am["ANI"])
            man["AF_query"] = man["accession"].map(am["Align_fraction_query"])
        flag_path = f"{QC}/{sp}_flagged.tsv"
        if os.path.exists(flag_path):
            fl = pd.read_csv(flag_path, sep="\t")
            col = "accession" if "accession" in fl.columns else fl.columns[0]
            man["qc_flag"] = man["accession"].isin(set(fl[col])).map(
                {True: "flagged", False: ""})
        cols = [c for c in ["accession", "assembly_name", "assembly_level",
                            "total_length", "contig_n50", "bioproject",
                            "geo_loc_name", "collection_date", "isolation_source",
                            "host", "ANI_ref", "AF_query", "in_matrix",
                            "qc_flag"] if c in man.columns]
        man[cols].to_csv(f"{OUT}/TableS1_genomes_{tag}.tsv", sep="\t", index=False)

        cand = pd.read_csv(f"{MAT}/{tag}_candidates_split.tsv", sep="\t")
        rep = (tr.sort_values(["cluster", "genome"])
                 .drop_duplicates("cluster")[
                     ["cluster", "genome", "contig", "locus", "tract",
                      "repeat_unit", "repeats", "location", "strand"]])
        cand = cand.merge(rep, on="cluster", how="left")
        lam = pd.read_csv(f"{ROOT}/results/revision/{tag}_lambda_fdr.tsv", sep="\t")
        cand = cand.merge(lam[["cluster", "lambda_", "p", "q"]], on="cluster",
                          how="left")
        prev = pd.read_csv(f"{ROOT}/results/revision/{tag}_prevalence_ci.tsv",
                           sep="\t")
        cand = cand.merge(prev[["cluster", "ci_lo", "ci_hi"]], on="cluster",
                          how="left")
        fun = f"{MAT}/e_anophelis_candidates_bakta_split.tsv"
        if sp == "e_anophelis" and os.path.exists(fun):
            fb = pd.read_csv(fun, sep="\t")
            cand = cand.merge(fb[["cluster", "top_product", "n_overlap",
                                  "n_annotated"]], on="cluster", how="left")
        cand.to_csv(f"{OUT}/TableS2_candidates_{tag}.tsv", sep="\t", index=False)
        print(f"{tag}: genomes {man['in_matrix'].sum()}, candidates {len(cand)}")

    rows = []
    for sp, tag, _ in SPECIES:
        th = pd.read_csv(f"{ROOT}/results/revision/{tag}_threshold_sensitivity.tsv",
                         sep="\t")
        for r in th.itertuples():
            rows.append(dict(species=tag, metric=f"prevalence>={r.threshold}",
                             value=r.candidates))
        rr = pd.read_csv(f"{ROOT}/results/revision/{tag}_rarefaction.tsv", sep="\t")
        for r in rr.itertuples():
            rows.append(dict(species=tag,
                             metric=f"rarefaction_n{int(r.n_genomes)}",
                             value=r.median))
    pd.DataFrame(rows).to_csv(f"{OUT}/TableS3_sensitivity.tsv", sep="\t",
                              index=False)


if __name__ == "__main__":
    main()
