#!/bin/bash
# Read misclassification of the exchange-free 10X sample (D*_K0_10x) of every simulated run.
# Simulated read names start with the subgenome the read came from (H or L). For each run, counts first-in-pair
# reads (-f 64) that are mapped, primary and not supplementary (-F 0x904) in each subgenome's classified BAM,
# split by their true origin. Misclassification of subgenome H = Lref_H / (Href_H + Lref_H), of L = Href_L / (Href_L + Lref_L).
# Usage (from the simulation folder; needs samtools):
#   bash count_misclassification.sh heal_runs       eval/misassignment_K0_10x.tsv        # Figure 2, Results
#   bash count_misclassification.sh heal_runs_noisc eval/misassignment_K0_10x_noisc.tsv  # --isc test
# Output, no header: run, Href_H, Href_L, Lref_H, Lref_L (reads of origin H and L in the H-reference BAM, then in the L-reference BAM)
set -euo pipefail
runs=${1%/}; out=$2

for dir in $runs/*/results/eagle_rc/D*_K0_10x; do
  run=${dir#$runs/}; run=${run%%/*}
  s=$(basename $dir)
  h=$(ls $dir/${s}_classified_H_*.ref.bam); l=$(ls $dir/${s}_classified_L_*.ref.bam)
  hl=$(samtools view -f 64 -F 0x904 $h | awk '{n[substr($1,1,1)]++} END {printf "%d\t%d", n["H"], n["L"]}')
  lh=$(samtools view -f 64 -F 0x904 $l | awk '{n[substr($1,1,1)]++} END {printf "%d\t%d", n["H"], n["L"]}')
  printf "%s\t%s\t%s\n" $run "$hl" "$lh"
done > $out
echo "$(wc -l < $out) runs written to $out"
