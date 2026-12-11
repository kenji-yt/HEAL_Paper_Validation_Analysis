# Two performance numbers per condition and setting, and the best setting per condition.
#
#   exchange recall      genes truly not 2:2 that HEAL calls with the right dosage, as a share of
#                        all truly exchanged genes (no call and discordant count as missed)
#   false exchange rate  genes truly 2:2 that HEAL calls as an exchange (concordant, not 2:2), as a
#                        share of all truly 2:2 genes
# Genes spanning a true breakpoint are left out. Counts are pooled over the samples of a condition
# (run x bin size x coverage): KM1-KM5 for recall, K0-KM5 for the false exchange rate.
#
# Best setting: the highest exchange recall among settings whose false exchange rate stays at or
# below a cap: the default's rate in the same condition, or max_false if that is higher
# (so tuning cannot buy recall with many false exchanges).
#
# Also exchange recall per size class of the true constant-dosage segment containing each gene
# (columns t<h>_s<size>_c<x> of eval_healr_grid.R), pooled the same way over KM1-KM5.
#
# Usage: Rscript summarize_eval.R <results dir> <settings.tsv> <out prefix> [max_false, default 0.001]
# Writes <prefix>_metrics.tsv (every setting), <prefix>_best.tsv (default vs best per condition) and
# <prefix>_recall_by_size.tsv (every setting x size class).

suppressPackageStartupMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE)
res_dir <- a[1]; settings_f <- a[2]; prefix <- a[3]
max_false <- if (length(a) >= 4) as.numeric(a[4]) else 0.001

files <- list.files(res_dir, pattern = "\\.tsv$", recursive = TRUE, full.names = TRUE)
d <- rbindlist(lapply(files, fread), fill = TRUE)
d[is.na(d)] <- 0L
d[, coverage := as.integer(sub(".*_([0-9]+)x$", "\\1", sample))]
d[, karyotype := sub("^D[0-9]+_(K[A-Za-z0-9]+)_.*", "\\1", sample)]

col <- function(t, c) { n <- paste0("t", t, "_", c); if (n %in% names(d)) d[[n]] else 0L }
exch <- c(0, 1, 3, 4)
d[, n_exchanged := Reduce(`+`, lapply(exch, function(h) Reduce(`+`, lapply(c(paste0("c", 0:4), "cdis", "cnone"), function(c) col(h, c)))))]
d[, n_exch_correct := Reduce(`+`, lapply(exch, function(h) col(h, paste0("c", h))))]
d[, n_balanced := Reduce(`+`, lapply(c(paste0("c", 0:4), "cdis", "cnone"), function(c) col(2, c)))]
d[, n_false := col(2, "c0") + col(2, "c1") + col(2, "c3") + col(2, "c4")]

m <- d[, .(n_exchanged = sum(n_exchanged[karyotype != "K0"]),
           n_exch_correct = sum(n_exch_correct[karyotype != "K0"]),
           n_balanced = sum(n_balanced), n_false = sum(n_false),
           failed = any(failed)),
       by = .(run, bin, coverage, setting)]
m[, exchange_recall := n_exch_correct / n_exchanged]
m[, false_exchange_rate := n_false / n_balanced]

s <- fread(settings_f, colClasses = "character")
m <- merge(m, s, by = "setting")
fwrite(m, paste0(prefix, "_metrics.tsv"), sep = "\t")

# Recall by segment size class
size_labels <- c("lt50k", "50k-100k", "100k-250k", "250k-500k", "500k-1M", "1M-2.5M", "gt2.5M")
km <- d[karyotype != "K0"]
by_size <- rbindlist(lapply(size_labels, function(sz) {
  cols_all <- grep(paste0("^t[0134]_s", sz, "_"), names(km), value = TRUE, fixed = FALSE)
  cols_ok  <- intersect(paste0("t", exch, "_s", sz, "_c", exch), names(km))
  if (length(cols_all) == 0) return(NULL)
  km[, .(size_class = sz,
         n_exchanged = sum(rowSums(.SD[, cols_all, with = FALSE])),
         n_exch_correct = sum(rowSums(.SD[, cols_ok, with = FALSE]))),
     by = .(run, bin, coverage, setting)]
}))
by_size[, exchange_recall := fifelse(n_exchanged > 0, n_exch_correct / n_exchanged, NA_real_)]
by_size[, size_class := factor(size_class, levels = size_labels)]
setorder(by_size, run, bin, coverage, setting, size_class)
fwrite(by_size, paste0(prefix, "_recall_by_size.tsv"), sep = "\t")

def <- m[is_default == "TRUE", .(run, bin, coverage, def_setting = setting,
                                 def_recall = exchange_recall, def_false = false_exchange_rate)]
best <- merge(m, def, by = c("run", "bin", "coverage"))
best <- best[false_exchange_rate <= pmax(def_false, max_false) + 1e-12]
best <- best[order(-exchange_recall, false_exchange_rate), .SD[1], by = .(run, bin, coverage)]
best <- best[, .(run, bin, coverage,
                 default_recall = round(def_recall, 4), default_false = round(def_false, 5),
                 best_recall = round(exchange_recall, 4), best_false = round(false_exchange_rate, 5),
                 best_setting = setting, mappability_threshold, gc_threshold, count_threshold,
                 unknown_threshold, method)]
setorder(best, run, bin, coverage)
fwrite(best, paste0(prefix, "_best.tsv"), sep = "\t")
print(best)
