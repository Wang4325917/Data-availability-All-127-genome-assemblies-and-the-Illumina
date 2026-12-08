#!/usr/bin/env bash
# Cross-species read validation of candidate loci (reviewer point A5).
# For each planned genome: download run -> fastq -> BWA map -> per-locus haplotype.
set -uo pipefail
ROOT=/mnt/d/DxEscape_2026
PLAN=$ROOT/results/revision/a5_plan.tsv
RES=$ROOT/results/revision/a5_read_validation.tsv
WORK=$ROOT/work/a5
FT=/opt/sratoolkit.3.4.1-ubuntu64/bin/fasterq-dump
PY=/root/miniconda3/bin/python
export PATH=/root/miniconda3/envs/abricate_env/bin:$PATH
mkdir -p "$WORK"
[ -s "$RES" ] || printf "species\tgenome\tcluster\tcontig\tlocation\tref_bp\tmode_bp\treads\tmode\tdelta\n" > "$RES"

# unique genome/run pairs (fields: species genome accession run ...)
awk -F'\t' 'NR>1{print $1"|"$2"|"$4}' "$PLAN" | sort -u | while IFS='|' read -r sp genome run; do
  d=$WORK/$genome
  bam=$d/${genome}.bam
  mkdir -p "$d"
  if [ ! -s "$bam" ]; then
    echo "== map $genome $run =="
    size=$(curl -sI "https://sra-pub-run-odp.s3.amazonaws.com/sra/$run/$run" | tr -d '\r' | awk 'tolower($1)=="content-length:"{print $2}' | tail -1)
    bin=$d/parts/assembled.bin
    if [ ! -s "$bin" ] || [ "$(stat -c%s "$bin")" -ne "$size" ]; then
      rm -rf "$d/parts"
      $PY "$ROOT/scripts/chunk_download.py" \
        "https://sra-pub-run-odp.s3.amazonaws.com/sra/$run/$run" "$size" "$d/parts" \
        --chunk 16000000 --parallel 8 > "$d/dl.log" 2>&1
    fi
    [ -s "$bin" ] || { echo "download failed $run"; continue; }
    ( cd "$d" && $FT --split-files --threads 6 --outdir . "$bin" > fq.log 2>&1 )
    fqs=$(ls "$d"/*.fastq 2>/dev/null)
    [ -z "$fqs" ] && { echo "fastq failed $run"; continue; }
    ref=$ROOT/data/genomes/$sp/${genome}.fna
    [ -s "$ref" ] || { echo "no fasta for $genome"; continue; }
    bwa index "$ref" >/dev/null 2>&1
    samtools faidx "$ref"
    bwa mem -t 6 "$ref" $fqs 2>/dev/null \
      | samtools sort -@ 2 -m 1G -o "$bam" -
    samtools index "$bam"
    rm -f "$d"/*.fastq "$bin"
  fi
  [ -s "$bam" ] || { echo "no bam $genome"; continue; }
  awk -F'\t' -v g="$genome" 'NR>1 && $2==g {print $6"|"$7"|"$8"|"$5}' "$PLAN" | sort -u |
  while IFS='|' read -r contig loc refbp cl; do
    grep -q "^$sp	$genome	$cl	" "$RES" 2>/dev/null && continue
    out=$d/$(echo "$contig-$loc" | tr '.:' '__').tsv
    [ -s "$out" ] || $PY "$ROOT/scripts/haplotype_reads.py" "$bam" "$contig" "$loc" "$refbp" "$out" 5 > /dev/null
    reads=$(awk -F'\t' 'NR>1{s+=$2}END{print s+0}' "$out")
    mode=$(awk -F'\t' 'NR>1{if($2>m){m=$2;v=$1}}END{print v}' "$out")
    delta=$((mode - refbp))
    printf "%s\t%s\t%s\t%s\t%s\t%s\tNA\t%s\t%s\t%s\n" "$sp" "$genome" "$cl" "$contig" "$loc" "$refbp" "$reads" "$mode" "$delta" >> "$RES"
  done
done
echo A5_DONE
