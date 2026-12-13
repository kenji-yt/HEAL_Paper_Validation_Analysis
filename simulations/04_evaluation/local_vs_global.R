# Global against local normalization for every run at 10X and 10 kb bins (Results, Supplementary Note 6: unequal references).
# For each run: accuracy (exchanged genes called correctly, among those called) and the share of 2:2 genes called
# wrongly (discordant counted as wrong; genes without a call in the unfiltered results excluded), with the filtered
# settings in the global (38) and local (1382) version.
# Run from the repository root with healr's environment (data.table), after 'set -a; source config.sh; set +a':
#   Rscript simulations/04_evaluation/local_vs_global.R
# Output: $OUT_DIR/simulations/local_vs_global.tsv
# healr settings (rows of eval/settings.tsv, written by make_settings.R):
#   1     no filtering, global method
#   38    mappability 0.9, GC 2 standard deviations, count filter off, global method (filtered; Figure 2)
#   1382  as 38, local method

source("simulations/figures/fig_common.R")   # read_results(), CALLS, WRONG2, colsum()
need <- function(k) { v <- Sys.getenv(k); if (v == "") stop(k, " is not set: run 'set -a; source config.sh; set +a' first"); v }
SIM <- need("SIM_DIR"); OUT <- file.path(need("OUT_DIR"), "simulations"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
EV  <- file.path(SIM, "eval")

nd <- file.path(EV, "results/bin10000")   # setting 1: genes without a call there are excluded from the 2:2 denominator
f <- function(dir, id) {
  x <- read_results(dir, 10000, id)[cov == 10]; y <- read_results(nd, 10000, 1)[cov == 10][x, on = c("run", "sample")]; EX <- c(0, 1, 3, 4)
  x[, `:=`(ex_call = rowSums(.SD[, sprintf("t%d_%s", rep(EX, each = 6), CALLS[1:6]), with = FALSE]), ex_ok = rowSums(.SD[, sprintf("t%d_c%d", EX, EX), with = FALSE]),
           b_n = rowSums(.SD[, paste0("t2_", CALLS), with = FALSE]), b_wrong = rowSums(.SD[, paste0("t2_", WRONG2), with = FALSE]))][, b_na := y[["t2_cnone"]]]
  x[, .(acc = sum(ex_ok[!K0]) / sum(ex_call[!K0]), w22 = sum(b_wrong) / sum(b_n - b_na)), by = .(run, prot, D, H, L)] }
g <- f(file.path(EV, "results_countoff/bin10000"), 38); l <- f(file.path(EV, "results/bin10000"), 1382)
m <- merge(g, l, by = c("run", "prot", "D", "H", "L"), suffixes = c("_glob", "_loc"))
fwrite(m, file.path(OUT, "local_vs_global.tsv"), sep = "\t")
m[, bad_glob := acc_glob < 0.9 | w22_glob > 0.01]; m[, bad_loc := acc_loc < 0.9 | w22_loc > 0.01]
cat("equal refs, global good -> local:\n"); print(m[H == L & !bad_glob, .(n = .N, acc_change_max = round(max(abs(acc_loc - acc_glob)) * 100, 1), w22_loc_max = signif(max(w22_loc) * 100, 2))])
print(m[(bad_glob | bad_loc), .(run, acc_g = round(acc_glob * 100), acc_l = round(acc_loc * 100), w_g = signif(w22_glob * 100, 2), w_l = signif(w22_loc * 100, 2))][order(run)], nrows = 200)
