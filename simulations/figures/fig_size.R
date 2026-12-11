#!/usr/bin/env Rscript
# Figure: exchange recall by exchange size, for several bin sizes and all coverages, filtered and unfiltered.
# One figure per data type.
# Usage (from BMC_simulations, in HEAL's healr conda environment):
#   Rscript eval/fig_size.R [--accuracy] <DNA|WGBS> <out prefix> <bin>:<filtered dir>:<unfiltered dir> [<bin>:<filtered dir>:<unfiltered dir> ...]
# --accuracy: plot accuracy (correct among called exchanged genes; discordant = wrong) instead of recall, without the dashed lines.
# e.g.
#   Rscript eval/fig_size.R DNA eval/figs/fig_size_DNA \
#     1000:eval/results/bin1000:eval/results/bin1000 \
#     10000:eval/results_countoff/bin10000:eval/results/bin10000 \
#     100000:eval/results/bin100000:eval/results/bin100000
# Filtered = setting 38 (default filtering without the read count filter), unfiltered = setting 1 (no filtering).
# Conditions: equal references at reference distance 0.009 or less (subgenome itself, 0.004, 0.009), D 0.04-0.20;
# genes in exchanges of KM1-KM5, pooled over runs and karyotypes.
# Recall is over anchored genes only. Genes without a GENESPACE anchor pair are taken to be those not called
# without filtering (same run, sample and bin size); this matches the true number to within 0-3 genes per sample.
# Dashed lines (filtered column): share of anchored genes passing filtering, per bin size.
# Writes <out prefix>.svg, <out prefix>_recall.tsv and <out prefix>_called.tsv.
args <- commandArgs(trailingOnly = TRUE)
ACC <- "--accuracy" %in% args; args <- setdiff(args, "--accuracy")
if (length(args) < 3) stop("usage: fig_size.R <DNA|WGBS> <out prefix> <bin>:<filtered dir>:<unfiltered dir> ...")
script_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(script_dir, "fig_common.R"))
data_type <- args[1]; out <- args[2]; specs <- strsplit(args[-(1:2)], ":", fixed = TRUE)
if (!data_type %in% names(PROT_LAB)) stop("data type must be DNA or WGBS")
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)

# read both settings for every bin size; keep this data type, the conditions that work and samples with exchanges
d <- rbindlist(lapply(specs, function(s) {
  b <- as.integer(s[1])
  rbind(cbind(bin = b, setting = "filtered", read_results(s[2], b, 38)),
        cbind(bin = b, setting = "none",     read_results(s[3], b, 1)), fill = TRUE)
}), fill = TRUE)
d <- good_conditions(d)[prot == data_type & K0 == FALSE]

# genes without an anchor = genes not called without filtering, matched by bin size, run and sample
key  <- c("bin", "run", "sample")
none <- d[setting == "none"]
EX   <- c(0, 1, 3, 4)
rec <- rbindlist(lapply(c("filtered", "none"), function(s) rbindlist(lapply(SIZES, function(sz) {
  x <- d[setting == s]; y <- none[x, on = key]
  n   <- rowSums(x[, sprintf("t%d_s%s_%s", rep(EX, each = length(CALLS)), sz, CALLS), with = FALSE])
  na  <- rowSums(y[, sprintf("t%d_s%s_cnone", EX, sz), with = FALSE])
  k   <- rowSums(x[, sprintf("t%d_s%s_c%d", EX, sz, EX), with = FALSE])
  nc  <- rowSums(x[, sprintf("t%d_s%s_cnone", EX, sz), with = FALSE])
  data.table(x[, .(bin, setting, cov)], size = sz, genes = n, anchored = n - na, called = n - nc, correct = k)
}))))
rec <- rec[, .(genes = sum(genes), anchored = sum(anchored), called = sum(called), correct = sum(correct)), by = .(bin, setting, cov, size)]
rec[, recall := correct / anchored]
rec[, accuracy := correct / called]

# share of anchored genes passing filtering (all genes of KM1-KM5, including those spanning breakpoints)
HC <- c(0, 1, 2, 3, 4, "mix")
ALLCOLS <- as.vector(outer(HC, CALLS, function(h, k) sprintf("t%s_%s", h, k)))
cs <- d[, .(total = colsum(.SD, ALLCOLS), uncalled = colsum(.SD, sprintf("t%s_cnone", HC))), by = .(bin, setting, cov)]
cs <- merge(cs[setting == "filtered"], cs[setting == "none", .(bin, cov, unanchored = uncalled)], by = c("bin", "cov"))
cs[, called_of_anchored := (total - uncalled) / (total - unanchored)]

fwrite(rec, paste0(out, "_recall.tsv"), sep = "\t")
fwrite(cs,  paste0(out, "_called.tsv"), sep = "\t")

# labels and plot
bins <- sort(unique(rec$bin))
bin_lab <- paste(format(bins / 1000, trim = TRUE), "kb")
ramp <- c("#6da7ec", "#2a78d6", "#0d366b", "#86b6ef", "#184f95")[seq_along(bins)]   # light to dark with bin size
names(ramp) <- bin_lab
shapes <- setNames(c(16, 15, 17, 18, 25)[seq_along(bins)], bin_lab)
lab <- function(x) {
  x[, binf := factor(bin, levels = bins, labels = bin_lab)]
  x[, setf := factor(setting, levels = c("filtered", "none"), labels = c("Filtered", "No filtering"))]
  x[, covf := factor(paste0(cov, "×"), levels = paste0(sort(unique(cov)), "×"))]
  x }
rec <- lab(rec)[, size := factor(size, levels = SIZES, labels = SLAB)]
cs  <- lab(cs)

rec[, y := if (ACC) accuracy else recall]
p <- ggplot(rec, aes(size, y * 100, colour = binf, shape = binf, group = binf)) +
  (if (!ACC) geom_hline(data = cs, aes(yintercept = called_of_anchored * 100, colour = binf),
             linetype = "dashed", linewidth = 0.45, show.legend = FALSE)) +
  geom_line(linewidth = 0.7) + geom_point(size = 1.9) +
  facet_grid(covf ~ setf) +
  scale_colour_manual(values = ramp, name = "Bin size") + scale_shape_manual(values = shapes, name = "Bin size") +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25), expand = expansion(mult = c(0.03, 0.03))) +
  labs(x = "Size of the exchange containing the gene",
       y = if (ACC) "Accuracy (% of called exchanged genes)" else "Exchange recall (% of anchored genes)",
       title = PROT_LAB[[data_type]],
       caption = if (ACC) NULL else "Dashed lines: share of anchored genes passing filtering, per bin size") +
  theme_sim() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), axis.line = element_blank(),
        legend.title = element_text(colour = INK2),
        strip.text.y = element_text(angle = 0, hjust = 0), strip.text.x = element_text(hjust = 0.5),
        strip.background = element_rect(fill = "#f3f2ef", colour = INK2, linewidth = 0.4),
        panel.border = element_rect(colour = INK2, fill = NA, linewidth = 0.4),
        panel.spacing = unit(12, "pt"),
        plot.caption = element_text(colour = INK2, hjust = 0))

save_stack(list(p), paste0(out, ".svg"), width = 7.2, heights = 8.6)
print(dcast(rec, setting + cov + bin ~ size, value.var = if (ACC) "accuracy" else "recall"), digits = 2)
print(cs[, .(bin, called_of_anchored = round(called_of_anchored, 3))][!duplicated(bin)])
