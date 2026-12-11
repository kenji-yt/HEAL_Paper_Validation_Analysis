#!/bin/bash
#SBATCH --job-name=mappability
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=mappability_%j.out
#
# Average per-bin mappability of two genomes, computed as HEAL does it, and a statistical comparison.
#   HEAL (rules/bin_gc_map.smk): bedtools makewindows -w <bin>; genmap map -K <read length> -E 0 -bg;
#   per bin: sum(mappability x overlap) / bin size.
# Sequences shorter than <min seq length> (organelles, small unplaced contigs) are left out.
#
# Usage (needs genmap, bedtools, samtools and Rscript with data.table on the PATH):
#   sbatch compare_mappability.sh <genome 1 fasta> <name 1> <genome 2 fasta> <name 2> <read length> <bin size> <out dir> [min seq length, default 1000000]
# e.g. from BMC_re_analysis/suecica/data/references:
#   sbatch compare_mappability.sh \
#     A.arenosa/ncbi_dataset/data/GCA_905216605.1/Aare_filtered.fna arenosa \
#     A.thaliana/ncbi_dataset/data/GCA_000001735.2/GCA_000001735.2_TAIR10.1_genomic.fna thaliana \
#     150 100000 mappability_comparison
#
# Outputs in <out dir>: <name>_<bin>_mappability.bed (chr, start, end, mappability), <name>_kept_sequences.txt,
# summary.tsv and the test results printed at the end of the log.
set -euo pipefail
if [ $# -lt 7 ]; then sed -n '/^# Usage/,/^# Outputs/p' "$0"; exit 1; fi
fa1=$1; n1=$2; fa2=$3; n2=$4; K=$5; BIN=$6; OUT=$7; MINLEN=${8:-1000000}
THREADS=${SLURM_CPUS_PER_TASK:-4}
mkdir -p "$OUT"

for i in 1 2; do
  fa=$([ $i = 1 ] && echo "$fa1" || echo "$fa2"); n=$([ $i = 1 ] && echo "$n1" || echo "$n2")
  d="$OUT/$n"; mkdir -p "$d"
  echo "== $n: $fa"
  # keep sequences >= MINLEN
  samtools faidx "$fa"
  awk -v m="$MINLEN" '$2 >= m {print $1}' "$fa.fai" > "$OUT/${n}_kept_sequences.txt"
  awk -v m="$MINLEN" '$2 <  m {print "  left out: "$1" ("$2" bp)"}' "$fa.fai"
  samtools faidx "$fa" -r "$OUT/${n}_kept_sequences.txt" > "$d/genome.fa"
  samtools faidx "$d/genome.fa"
  echo "  kept $(wc -l < "$OUT/${n}_kept_sequences.txt") sequences, $(awk '{s+=$2} END {print s}' "$d/genome.fa.fai") bp"
  # bins and mappability, as in HEAL
  bedtools makewindows -g "$d/genome.fa.fai" -w "$BIN" > "$d/bins.bed"
  rm -rf "$d/index" "$d/map"
  genmap index -F "$d/genome.fa" -I "$d/index"
  mkdir -p "$d/map"   # genmap takes -O as a file prefix unless the folder exists
  genmap map -K "$K" -E 0 -I "$d/index" -O "$d/map" -bg -T "$THREADS"
  bg=$(find "$d/map" -name "*.genmap.bedgraph")
  bedtools intersect -a "$d/bins.bed" -b "$bg" -wo \
    | awk -v b="$BIN" '{k=$1"\t"$2"\t"$3; s[k]+=$(NF-1)*$NF} END {for (k in s) print k"\t"s[k]/b}' \
    | bedtools sort -i - > "$OUT/${n}_${BIN}_mappability.bed"
  rm -rf "$d"
done

Rscript - "$OUT/${n1}_${BIN}_mappability.bed" "$n1" "$OUT/${n2}_${BIN}_mappability.bed" "$n2" "$BIN" "$OUT" <<'EOF'
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE)
rd <- function(f, n) { x <- fread(f, col.names = c("chr", "start", "end", "map")); x[, genome := n]; setorder(x, chr, start); x }
x <- rbind(rd(a[1], a[2]), rd(a[3], a[4])); bin <- as.integer(a[5]); g <- c(a[2], a[4])
# HEAL divides by the bin size, so the last, shorter bin of each sequence is underestimated; leave those bins out
x <- x[end - start == bin]
thr <- c(0.9, 0.95, 0.98)

summ <- x[, c(list(bins = .N, mean = mean(map), median = median(map), sd = sd(map)),
              setNames(lapply(thr, function(t) mean(map >= t)), paste0("share_ge_", thr))), by = genome]
fwrite(summ, file.path(a[6], "summary.tsv"), sep = "\t")
cat("\nPer-bin mappability (full-size bins only):\n"); print(summ, digits = 3)

# rank-based comparison of the two distributions
m1 <- x[genome == g[1], map]; m2 <- x[genome == g[2], map]
w <- wilcox.test(m1, m2)
ps <- unname(w$statistic) / (length(m1) * length(m2))   # P(bin of genome 1 > bin of genome 2) + 0.5 P(equal)
cat(sprintf("\nWilcoxon rank-sum test: W = %.0f, p = %.3g\n", w$statistic, w$p.value))
cat(sprintf("Probability that a random %s bin has higher mappability than a random %s bin: %.3f (0.5 = no difference)\n", g[1], g[2], ps))

# block bootstrap: neighbouring bins are correlated, so resample blocks of 1 Mb (or 10 bins, whichever is larger)
B <- 2000; blen <- max(10L, as.integer(round(1e6 / bin)))
x[, block := paste(chr, (seq_len(.N) - 1L) %/% blen), by = .(genome, chr)]
blocks <- lapply(g, function(n) split(x[genome == n, map], x[genome == n, block]))
stat <- function(v) c(mean = mean(v), setNames(sapply(thr, function(t) mean(v >= t)), paste0("share_ge_", thr)))
set.seed(1)
boot <- t(replicate(B, {
  s <- lapply(blocks, function(bl) unlist(bl[sample.int(length(bl), length(bl), replace = TRUE)], use.names = FALSE))
  stat(s[[1]]) - stat(s[[2]])
}))
obs <- stat(m1) - stat(m2)
ci <- apply(boot, 2, quantile, c(0.025, 0.975))
res <- data.table(measure = names(obs), difference = obs, ci_low = ci[1, ], ci_high = ci[2, ])
cat(sprintf("\nDifference %s minus %s, with 95%% block-bootstrap intervals (%d resamples of %d-bin blocks):\n", g[1], g[2], B, blen))
print(res, digits = 3)
cat("An interval that does not include 0 means the difference is larger than expected from the variation along the genome.\n")
fwrite(res, file.path(a[6], "difference_bootstrap.tsv"), sep = "\t")
EOF
