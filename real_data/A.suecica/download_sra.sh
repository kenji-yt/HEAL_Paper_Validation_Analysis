#!/bin/bash
#SBATCH --job-name=sra
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=sra_%j.out
#
# Download runs from NCBI SRA with the SRA toolkit, one folder per sample, and check the number of read pairs
# against the run table. Uses runs.tsv written by download_samples.sh (columns: sample, run, ..., read_count).
#
# Usage (in an environment with sra-tools; pigz is used if present):
#   conda create -n sra -c conda-forge -c bioconda sra-tools pigz
#   conda activate sra
#   sbatch download_sra.sh runs.tsv <out dir>
# Writes <out dir>/<sample>/<run>_1.fastq.gz and _2.fastq.gz. Runs already complete are skipped.
set -euo pipefail
RUNS=${1:?usage: download_sra.sh <runs.tsv> <out dir>}; OUT=${2:?usage: download_sra.sh <runs.tsv> <out dir>}
T=${SLURM_CPUS_PER_TASK:-4}
GZ="gzip"; command -v pigz > /dev/null && GZ="pigz -p $T"
mkdir -p "$OUT/tmp"

tail -n +2 "$RUNS" | cut -f1,2,5 | while IFS=$'\t' read -r sample run expected; do
  d="$OUT/$sample"; mkdir -p "$d"
  if [ -s "$d/${run}_1.fastq.gz" ] && [ -s "$d/${run}_2.fastq.gz" ] && [ -f "$d/${run}.done" ]; then echo "already complete: $sample $run"; continue; fi
  echo "== $sample $run (expected $expected read pairs)"
  prefetch --max-size 100G -O "$OUT/tmp" "$run"
  fasterq-dump --split-files --threads "$T" --temp "$OUT/tmp" -O "$d" "$OUT/tmp/$run"
  # check: both files present, same number of reads, equal to the run table
  n1=$(( $(wc -l < "$d/${run}_1.fastq") / 4 )); n2=$(( $(wc -l < "$d/${run}_2.fastq") / 4 ))
  if [ "$n1" -ne "$n2" ] || { [ -n "$expected" ] && [ "$n1" -ne "$expected" ]; }; then
    echo "ERROR: $run has $n1 / $n2 reads in _1 / _2, expected $expected"; exit 1
  fi
  $GZ "$d/${run}_1.fastq" "$d/${run}_2.fastq"
  touch "$d/${run}.done"; rm -rf "$OUT/tmp/$run"
  echo "ok: $sample $run, $n1 read pairs"
done
rmdir "$OUT/tmp" 2>/dev/null || true
echo "Done."
