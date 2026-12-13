# Read misclassification against accuracy, equal-reference runs at 10X and 10 kb bins (Figure 2, Results, Supplementary Note 6).
# Misclassification is measured on each run's exchange-free sample (count_misclassification.sh); accuracy is that of the
# filtered results (setting 38) for 3:1 and 1:3 genes and for 4:0 and 0:4 genes, over all samples with exchanges.
# Run from the repository root with healr's environment (data.table, ggplot2), after 'set -a; source config.sh; set +a':
#   Rscript simulations/04_evaluation/misclassification_vs_accuracy.R
# Output: $OUT_DIR/simulations/misclassification_vs_accuracy.tsv
# healr settings (rows of eval/settings.tsv, written by make_settings.R):
#   1     no filtering, global method
#   38    mappability 0.9, GC 2 standard deviations, count filter off, global method (filtered; Figure 2)
#   1382  as 38, local method

source("simulations/figures/fig_common.R")   # read_results(), CALLS, WRONG2, colsum()
need <- function(k) { v <- Sys.getenv(k); if (v == "") stop(k, " is not set: run 'set -a; source config.sh; set +a' first"); v }
SIM <- need("SIM_DIR"); OUT <- file.path(need("OUT_DIR"), "simulations"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
EV  <- file.path(SIM, "eval")

mis <- fread(file.path(EV, "misassignment_K0_10x.tsv"), header = FALSE, col.names = c("run", "Href_H", "Href_L", "Lref_H", "Lref_L"))
mis[, `:=`(m_L_in_H = Href_L / (Href_H + Href_L), m_H_in_L = Lref_H / (Lref_H + Lref_L))]
mis[, m := (Href_L + Lref_H) / (Href_H + Href_L + Lref_H + Lref_L)]
d <- read_results(file.path(EV, "results_countoff/bin10000"), 10000, 38)[cov == 10 & K0 == FALSE]
acc <- d[, .(acc31 = (sum(t1_c1) + sum(t3_c3)) / colsum(.SD, sprintf("t%d_%s", rep(c(1, 3), each = 6), CALLS[1:6])),
             acc40 = (sum(t0_c0) + sum(t4_c4)) / colsum(.SD, sprintf("t%d_%s", rep(c(0, 4), each = 6), CALLS[1:6]))),
         by = .(run, D, prot, H, L)]
x <- merge(acc, mis, by = "run")
fwrite(x, file.path(OUT, "misclassification_vs_accuracy.tsv"), sep = "\t")
print(x[H == L, .(run, m = round(m * 100, 1), mLH = round(m_L_in_H * 100, 1), mHL = round(m_H_in_L * 100, 1), acc31 = round(acc31 * 100), acc40 = round(acc40 * 100))][order(m)], nrows = 100)
