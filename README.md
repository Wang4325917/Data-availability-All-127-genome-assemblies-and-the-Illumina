# Code for: A comparative phasome catalogue of four Gram-negative pathogens

This repository contains the custom analysis code for the manuscript:

> **A comparative phasome catalogue of four Gram-negative pathogens shows that recombination,
> not phase variation, dominates simple-sequence-repeat length variation.**

Repository: https://github.com/Wang4325917/Data-availability-All-128-genome-assemblies-and-the-Illumina

## Contents

```
scripts/            analysis scripts (Python and Bash)
metadata/           genome accessions and metadata (Supplementary Table S1)
requirements.txt    Python package versions
DATA_ACCESSIONS.md  public data accessions
```

No genome or read data are included. All assemblies and reads are public (NCBI); the
accession lists are in `metadata/` and in Supplementary Table S1.

## External software

Prodigal, PhasomeIt 1.1.5, MMseqs2, Bakta 1.12.2, Parsnp 2.1.5 (with RAxML and
harvesttools), FastTree, Gubbins 3.5, skani 0.4.0, BWA 0.7.19, samtools 1.25,
minimap2 2.28, SRA Toolkit 3.4.1. Python 3.10+ with the packages in `requirements.txt`.

## Path configuration

Scripts use a `ROOT` constant for the project tree (for example `D:\DxEscape_2026`
on Windows or `/mnt/d/DxEscape_2026` under WSL). Edit `ROOT` before running. Expected
inputs:

```
<ROOT>/data/genomes/<species>/<accession>_*.fna
<ROOT>/results/phasome/matrix/    # SSR matrices and candidate tables
<ROOT>/work/                      # Parsnp, Gubbins and read-mapping intermediates
```

## Analysis order

1. `split_multi_tract.py` — stop-codon-anchored 15-bp positional splitting of
   multi-tract orthologue groups and candidate filters.
2. `run_ml_trees.sh` — Parsnp core-genome alignment and RAxML tree per species.
3. `pagel_lambda.py` — Pagel's λ per candidate on a tree.
4. `gubbins_chain.sh` — Gubbins recombination detection and corrected trees.
5. `pagel_lambda.py` again on each Gubbins-corrected tree.
6. `revision_a_stats.py` — prevalence Wilson intervals, threshold sensitivity,
   rarefaction and BH-FDR.
7. `lambda_tree_compare.py`, `flank_site_analysis.py`, `null_model_variability.py`,
   `enrichment_two_backgrounds.py`, `a_normalization.py` — sensitivity and enrichment.
8. `select_a5_validation.py`, `run_a5_validation.sh` — read-level validation.
9. `haplotype_reads.py`, `haplotype_seq.py`, `find_rimm_in_longread_genomes.py` — RimM
   promoter haplotype analysis in short and long reads.
10. `make_supp_tables.py` — build the supplementary tables from the final matrices.
11. `rerun_ap_dedup.sh` — rebuild the *A. pittii* tree and λ after collapsing the
    GCA_059815925.1/GCF_059815925.1 mirror duplicate (30 unique assemblies).
12. `rerun_ap_stats.py` — recompute the *A. pittii* candidate table, prevalence
    intervals, threshold sensitivity and rarefaction on the 30-genome matrix.

## Note on the A. pittii genome set

The final analysis uses 30 unique *A. pittii* assemblies. The GCA/GCF mirror pair
`GCA_059815925.1`/`GCF_059815925.1` was identified as identical (ANI 100%, 100%
alignment fraction) and collapsed before the final tree, λ and candidate statistics.
`rerun_ap_dedup.sh` documents the exact commands; the final candidate statistics were
produced with the 30-genome matrix.

## Outputs

Intermediate tables are written to `results/` and `work/` and are not tracked here.
The published Supplementary Tables S1–S3 were generated from these tables.

## License

Add a `LICENSE` file of your choice (MIT or CC-BY-4.0 are common for analysis code)
before making the repository public.
