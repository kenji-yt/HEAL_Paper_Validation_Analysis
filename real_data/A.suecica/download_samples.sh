#!/bin/bash
#SBATCH --job-name=download
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH --output=download_%j.out
#
# Download the sequencing runs of chosen samples of a BioProject from ENA (which mirrors SRA), with MD5 checks.
# Sample names are looked up in the ENA run table (BioSample isolate, sample alias, sample title, experiment title, run alias),
# so the run accessions don't need to be known in advance. A sample with several runs gets all of them.
#
# Usage: sbatch download_samples.sh <out dir>
# Writes <out dir>/<sample>/<run>_1.fastq.gz, _2.fastq.gz, and <out dir>/runs.tsv (sample, run and file table).
# Needs curl and md5sum. If ENA has no FASTQ for a run, the script says so; then use the SRA toolkit:
#   prefetch <run> && fasterq-dump --split-files <run>
set -euo pipefail

PROJECT=PRJNA1103975
SAMPLES=(NAT_X_SYN_004 NAT_X_SYN_051 NAT_X_SYN_042 NAT_X_SYN_054 NAT_X_SYN_044)
OUT=${1:?usage: download_samples.sh <out dir>}
mkdir -p "$OUT"

# run table of the project
FIELDS=run_accession,sample_accession,sample_alias,sample_title,isolate,experiment_title,run_alias,library_strategy,library_layout,read_count,fastq_ftp,fastq_md5
if ! curl -sSf "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${PROJECT}&result=read_run&fields=${FIELDS}&format=tsv" \
     > "$OUT/project_runs.tsv"; then
  echo "ENA refused the field list. Fields it accepts for runs:"
  echo "  curl -s 'https://www.ebi.ac.uk/ena/portal/api/returnFields?result=read_run' | grep -i isolate"
  exit 1
fi
echo "Runs in $PROJECT: $(( $(wc -l < "$OUT/project_runs.tsv") - 1 ))"

# runs of the chosen samples: exact match of the name in a name column. Columns are found by their header,
# so the order in which ENA returns them doesn't matter.
NAMES=$(IFS=,; echo "${SAMPLES[*]}")
awk -F'\t' -v OFS='\t' -v names="$NAMES" '
  NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i
            print "sample", "run", "library_strategy", "library_layout", "read_count", "fastq_ftp", "fastq_md5"
            n = split(names, nm, ","); next }
  { for (k = 1; k <= n; k++)
      if ($c["isolate"] == nm[k] || $c["sample_alias"] == nm[k] || $c["sample_title"] == nm[k] || $c["experiment_title"] == nm[k] || $c["run_alias"] == nm[k])
        print nm[k], $c["run_accession"], $c["library_strategy"], $c["library_layout"], $c["read_count"], $c["fastq_ftp"], $c["fastq_md5"] }
' "$OUT/project_runs.tsv" > "$OUT/runs.tsv"
for s in "${SAMPLES[@]}"; do
  n=$(awk -F'\t' -v s="$s" '$1 == s' "$OUT/runs.tsv" | wc -l)
  [ "$n" -eq 0 ] && echo "WARNING: no run found for $s (check the names in $OUT/project_runs.tsv)" || echo "$s: $n run(s)"
done
cut -f1-5 "$OUT/runs.tsv"

# download and check every file
tail -n +2 "$OUT/runs.tsv" | while IFS=$'\t' read -r sample run strategy layout count ftp md5; do
  if [ -z "$ftp" ]; then echo "WARNING: no FASTQ on ENA for $run ($sample); use the SRA toolkit"; continue; fi
  mkdir -p "$OUT/$sample"
  IFS=';' read -ra urls <<< "$ftp"; IFS=';' read -ra sums <<< "$md5"
  for i in "${!urls[@]}"; do
    f="$OUT/$sample/$(basename "${urls[$i]}")"
    if [ -s "$f" ] && [ "$(md5sum "$f" | cut -d' ' -f1)" = "${sums[$i]}" ]; then echo "already complete: $f"; continue; fi
    echo "downloading ${urls[$i]}"
    curl -sSf --retry 5 --retry-delay 30 -C - -o "$f" "https://${urls[$i]}" || curl -sSf --retry 5 -o "$f" "https://${urls[$i]}"
    got=$(md5sum "$f" | cut -d' ' -f1)
    if [ "$got" != "${sums[$i]}" ]; then echo "ERROR: MD5 mismatch for $f (expected ${sums[$i]}, got $got)"; exit 1; fi
    echo "ok: $f"
  done
done
echo "Done. Files in $OUT/<sample>/, run table in $OUT/runs.tsv"
