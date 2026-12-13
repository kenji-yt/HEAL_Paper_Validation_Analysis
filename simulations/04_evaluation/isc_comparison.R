# HEAL with and without EAGLE-RC's --isc option (Results, Supplementary Note 6: soft clipping).
# For the standard DNA runs rerun without --isc (03_heal_runs/run_heal_noisc.sh): read misclassification of the
# exchange-free sample, reads assigned, and accuracy (all exchanges, 3:1 and 1:3, 4:0 and 0:4) and 2:2 genes called
# wrongly with the filtered settings (38), at 10X and 10 kb bins, with --isc (default) and without.
# Run from the repository root with healr's environment (data.table), after 'set -a; source config.sh; set +a':
#   Rscript simulations/04_evaluation/isc_comparison.R
# Output: $OUT_DIR/simulations/isc_comparison.tsv
# healr settings (rows of eval/settings.tsv): 38 = mappability 0.9, GC 2, count filter off, global; 1 = no filtering.

source("simulations/figures/fig_common.R")   # read_results(), CALLS, WRONG2
need <- function(k) { v <- Sys.getenv(k); if (v == "") stop(k, " is not set: run 'set -a; source config.sh; set +a' first"); v }
SIM <- need("SIM_DIR"); OUT <- file.path(need("OUT_DIR"), "simulations"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
EV  <- file.path(SIM, "eval")
rd <- function(f) { m <- fread(f, header = FALSE, col.names = c("run", "Href_H", "Href_L", "Lref_H", "Lref_L"))
  m[, .(run, m = (Href_L + Lref_H) / (Href_H + Href_L + Lref_H + Lref_L), assigned = Href_H + Href_L + Lref_H + Lref_L)] }
mis <- rbind(cbind(version = "with --isc", rd(file.path(EV, "misassignment_K0_10x.tsv"))),
             cbind(version = "without --isc", rd(file.path(EV, "misassignment_K0_10x_noisc.tsv"))))
metr <- function(dir, id, none_dir) {
  x <- read_results(dir, 10000, id)[cov == 10]; y <- read_results(none_dir, 10000, 1)[cov == 10][x, on = c("run", "sample")]
  EX <- c(0, 1, 3, 4)
  x[, `:=`(ex_call = rowSums(.SD[, sprintf("t%d_%s", rep(EX, each = 6), CALLS[1:6]), with = FALSE]),
           ex_ok = rowSums(.SD[, sprintf("t%d_c%d", EX, EX), with = FALSE]),
           b_n = rowSums(.SD[, paste0("t2_", CALLS), with = FALSE]), b_wrong = rowSums(.SD[, paste0("t2_", WRONG2), with = FALSE]))]
  x[, b_na := y[["t2_cnone"]]]
  x[, .(accuracy = sum(ex_ok[!K0]) / sum(ex_call[!K0]),
        acc31 = (sum(t1_c1[!K0]) + sum(t3_c3[!K0])) / sum(rowSums(.SD[!K0, sprintf("t%d_%s", rep(c(1, 3), each = 6), CALLS[1:6]), with = FALSE])),
        acc40 = (sum(t0_c0[!K0]) + sum(t4_c4[!K0])) / sum(rowSums(.SD[!K0, sprintf("t%d_%s", rep(c(0, 4), each = 6), CALLS[1:6]), with = FALSE])),
        wrong_2_2 = sum(b_wrong) / sum(b_n - b_na)), by = .(run, D, H)] }
nd <- file.path(EV, "results/heal_runs_noisc")
a <- rbind(cbind(version = "with --isc", metr(file.path(EV, "results_countoff/bin10000"), 38, file.path(EV, "results/bin10000"))),
           cbind(version = "without --isc", metr(nd, 38, nd)))
a <- merge(a, mis, by = c("version", "run"))
a <- a[run %in% a[version == "without --isc", run]]
fwrite(a, file.path(OUT, "isc_comparison.tsv"), sep = "\t")
w <- dcast(a, run ~ version, value.var = c("m", "accuracy", "acc31", "acc40", "wrong_2_2", "assigned"))
print(w[, .(run, m_isc = round(`m_with --isc` * 100, 1), m_noisc = round(`m_without --isc` * 100, 1),
            acc_isc = round(`accuracy_with --isc` * 100, 1), acc_noisc = round(`accuracy_without --isc` * 100, 1),
            a31 = round(`acc31_without --isc` * 100), a40 = round(`acc40_without --isc` * 100),
            w_isc = signif(`wrong_2_2_with --isc` * 100, 2), w_noisc = signif(`wrong_2_2_without --isc` * 100, 2),
            assigned_change = round(`assigned_without --isc` / `assigned_with --isc`, 3))])
