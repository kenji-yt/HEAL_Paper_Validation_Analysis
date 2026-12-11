#!/bin/bash
# Divergence between two assemblies (Supplementary Note 7): nucmer alignment, blocks of at least 1 kb
# (delta-filter -l 1000), 1-to-1 blocks (delta-filter -1); identity = length-weighted mean identity of the
# 1-to-1 blocks, divergence = 1 - identity; aligned fraction of each assembly in 1-to-1 blocks.
# Needs MUMmer4 (nucmer, delta-filter, show-coords) and samtools.
# Usage: bash divergence.sh <reference.fa> <query.fa> <out_prefix> [extra nucmer options]
# Calls used for the paper (the scaffold-level comparisons used nucmer --maxmatch, as dnadiff does; the
# chromosome-level comparison for D used nucmer's default anchoring):
#   D, chromosome-level A. halleri against A. lyrata:
#     bash divergence.sh Ahal_genome_8chr.fa Alyr_genome_8chr.fa D/hal_vs_lyr
#   d, A. halleri: scaffold-level gemmifera v2.2 (Ensembl Ahal2.2 toplevel) against chromosome-level:
#     bash divergence.sh Arabidopsis_halleri.Ahal2.2.dna.toplevel.fa Ahal_genome_8chr.fa hal_comp/out --maxmatch
#   d, A. lyrata: scaffold-level MN47 v1 (GCF_000004255.2) against chromosome-level:
#     bash divergence.sh GCF_000004255.2_v.1.0_genomic.fna Alyr_genome_8chr.fa lyr_comp/out --maxmatch
# Results: D 93.68% identity (44.9% of A. halleri, 50.6% of A. lyrata in 1-to-1 blocks); A. halleri 99.69%; A. lyrata 96.8%.
set -euo pipefail
ref=$1; qry=$2; p=$3; shift 3
mkdir -p "$(dirname "$p")"

nucmer -t "${THREADS:-16}" "$@" -p "$p" "$ref" "$qry"
delta-filter -l 1000 "$p.delta" > "$p.l.delta"
delta-filter -1 "$p.l.delta" > "$p.l1.delta"
show-coords -rclTH "$p.l1.delta" > "$p.l1.coords"

for f in "$ref" "$qry"; do [ -s "$f.fai" ] || samtools faidx "$f"; done
rlen=$(awk '{s += $2} END {print s}' "$ref.fai"); qlen=$(awk '{s += $2} END {print s}' "$qry.fai")
# show-coords -rclTH columns: S1 E1 S2 E2 LEN1 LEN2 %IDY LENR LENQ COVR COVQ TAGR TAGQ
awk -v r="$rlen" -v q="$qlen" -v p="$p" '{w += $5; s += $5 * $7; b += $6}
  END {printf "%s\tidentity %.3f%%\tdivergence %.4f\treference aligned %.1f%%\tquery aligned %.1f%%\n",
       p, s / w, 1 - s / w / 100, 100 * w / r, 100 * b / q}' "$p.l1.coords" | tee "$p.divergence.txt"
