#!/usr/bin/env Rscript
# Figure: performance against subgenome divergence D, one line per reference distance d (equal references).
# Columns: standard DNA, bisulfite. Rows: accuracy on exchanged genes, wrong calls on 2:2 genes (both 0-100%).
# Usage (from BMC_simulations, in HEAL's healr conda environment):
#   Rscript eval/fig_divergence.R <out prefix> <filtered dir> <unfiltered dir> [bin, default 10000] [coverage, default 10]
# e.g.
#   Rscript eval/fig_divergence.R eval/figs/fig_divergence eval/results_countoff/bin10000 eval/results/bin10000
# Shown: filtered = setting 38 (default filtering without the read count filter).
# The unfiltered results (setting 1) are only used to identify genes without a GENESPACE anchor pair
# (genes not called without filtering, same run and sample; within 0-3 genes per sample of the true number).
# Definitions (per run, pooled over karyotypes):
#   accuracy  = correct exchanged genes / called exchanged genes, discordant = wrong (KM1-KM5)
#   wrong 2:2 = 2:2 genes called as exchange or discordant / anchored 2:2 genes (all karyotypes)
# Writes <out prefix>.svg and <out prefix>_runs.tsv.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: fig_divergence.R <out prefix> <filtered dir> <unfiltered dir> [bin] [coverage]")
script_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(script_dir, "fig_common.R"))
out <- args[1]; filt_dir <- args[2]; none_dir <- args[3]
bin <- if (length(args) >= 4) as.integer(args[4]) else 10000L
cvg <- if (length(args) >= 5) as.integer(args[5]) else 10L
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)

d <- rbind(cbind(setting = "filtered", read_results(filt_dir, bin, 38)),
           cbind(setting = "none",     read_results(none_dir, bin, 1)), fill = TRUE)
d <- d[H == L & cov == cvg]

# per-run measures for the filtered setting; unanchored 2:2 genes from the unfiltered result of the same sample
x <- d[setting == "filtered"]; y <- d[setting == "none"][x, on = c("run", "sample")]
EX <- c(0, 1, 3, 4)
m <- data.table(x[, .(run, D, prot, H, K0)],
  ex_call = rowSums(x[, sprintf("t%d_%s", rep(EX, each = 6), CALLS[1:6]), with = FALSE]),
  ex_ok   = rowSums(x[, sprintf("t%d_c%d", EX, EX), with = FALSE]),
  b_n     = rowSums(x[, paste0("t2_", CALLS), with = FALSE]),
  b_na    = y[["t2_cnone"]],
  b_wrong = rowSums(x[, paste0("t2_", WRONG2), with = FALSE]))
r <- m[, .(accuracy  = sum(ex_ok[!K0]) / sum(ex_call[!K0]),
           wrong_2_2 = sum(b_wrong) / sum(b_n - b_na)), by = .(run, D, prot, H)]
fwrite(r[order(prot, H, D)], paste0(out, "_runs.tsv"), sep = "\t")

# long format: one row per run and measure
REF     <- c("sub", "d004", "d009", "d020", "d044")
REF_LAB <- c("subgenome", "0.004", "0.009", "0.02", "0.044")
REF_COL <- setNames(c("#ee9065", "#e66a35", "#c4501f", "#97391a", "#6a2410"), REF_LAB)   # orange ramp, light to dark
REF_SHP <- setNames(c(21, 22, 24, 23, 25), REF_LAB)
MEAS    <- c(accuracy = "Accuracy on exchanged genes", wrong_2_2 = "Wrong calls on 2:2 genes")
long <- melt(r, id.vars = c("run", "D", "prot", "H"), measure.vars = names(MEAS), variable.name = "measure", value.name = "value")
long[, ref     := factor(H, levels = REF, labels = REF_LAB)]
long[, protf   := factor(prot, levels = names(PROT_LAB), labels = PROT_LAB)]
long[, measure := factor(measure, levels = names(MEAS), labels = MEAS)]
Ds <- sort(unique(long$D))

p <- ggplot(long, aes(D, value * 100, colour = ref, fill = ref, shape = ref, group = ref)) +
  geom_line(linewidth = 0.7) + geom_point(size = 2.1, stroke = 0.6) +
  facet_grid(measure ~ protf, switch = "y") +
  scale_colour_manual(values = REF_COL, name = "Reference distance d") +
  scale_fill_manual(values = REF_COL, name = "Reference distance d") +
  scale_shape_manual(values = REF_SHP, name = "Reference distance d") +
  scale_x_continuous(breaks = Ds, labels = sprintf("%.2f", Ds)) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25), labels = function(v) paste0(v, "%")) +
  labs(x = "Subgenome divergence D", y = NULL) +
  theme_sim() +
  theme(axis.line = element_blank(), panel.grid.major.x = element_blank(),
        panel.border = element_rect(colour = INK2, fill = NA, linewidth = 0.4), panel.spacing = unit(12, "pt"),
        strip.placement = "outside", strip.text.x = element_text(size = 11, face = "bold", hjust = 0.5),
        strip.text.y.left = element_text(size = 10, face = "bold", angle = 90),
        legend.title = element_text(colour = INK2))

save_stack(list(p), paste0(out, ".svg"), width = 7.6, heights = 6.9)
print(dcast(r, prot + H ~ D, value.var = "accuracy"), digits = 2)
print(r[, .(wrong_2_2_max_pct = signif(max(wrong_2_2) * 100, 2)), by = .(prot, H)])
