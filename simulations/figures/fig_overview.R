#!/usr/bin/env Rscript
# Figure: overview of all runs of one data type, filtered against unfiltered.
# Three panels: exchange recall (of anchored genes), accuracy on exchanged genes, wrong calls on 2:2 genes (log scale).
# One dot per run, coloured by condition group.
# Usage (from BMC_simulations, in HEAL's healr conda environment):
#   Rscript eval/fig_overview.R <DNA|WGBS> <out prefix> <filtered dir> <unfiltered dir> [bin, default 10000] [coverage, default 10]
# e.g.
#   Rscript eval/fig_overview.R DNA eval/figs/fig_overview_DNA eval/results_countoff/bin10000 eval/results/bin10000
# Filtered = setting 38 (default filtering without the read count filter), unfiltered = setting 1 (no filtering).
# Definitions (per run, pooled over karyotypes):
#   recall    = correct exchanged genes / anchored exchanged genes (KM1-KM5)
#   accuracy  = correct exchanged genes / called exchanged genes, discordant = wrong (KM1-KM5)
#   wrong 2:2 = 2:2 genes called as exchange or discordant / anchored 2:2 genes (all karyotypes)
#   Genes without a GENESPACE anchor pair are taken to be those not called without filtering (same run and sample);
#   this matches the true number to within 0-3 genes per sample.
# Writes <out prefix>.svg and <out prefix>_runs.tsv.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("usage: fig_overview.R <DNA|WGBS> <out prefix> <filtered dir> <unfiltered dir> [bin] [coverage]")
script_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(script_dir, "fig_common.R"))
data_type <- args[1]; out <- args[2]; filt_dir <- args[3]; none_dir <- args[4]
bin <- if (length(args) >= 5) as.integer(args[5]) else 10000L
cvg <- if (length(args) >= 6) as.integer(args[6]) else 10L
if (!data_type %in% names(PROT_LAB)) stop("data type must be DNA or WGBS")
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)

d <- rbind(cbind(setting = "filtered", read_results(filt_dir, bin, 38)),
           cbind(setting = "none",     read_results(none_dir, bin, 1)), fill = TRUE)
d <- d[prot == data_type & cov == cvg]

# per-sample counts; unanchored genes from the unfiltered result of the same run and sample
key <- c("run", "sample"); none <- d[setting == "none"]; EX <- c(0, 1, 3, 4)
m <- rbindlist(lapply(c("filtered", "none"), function(s) {
  x <- d[setting == s]; y <- none[x, on = key]
  data.table(x[, .(setting, run, D, H, L, K0)],
    ex_n    = rowSums(x[, sprintf("t%d_%s", rep(EX, each = length(CALLS)), CALLS), with = FALSE]),
    ex_na   = rowSums(y[, sprintf("t%d_cnone", EX), with = FALSE]),
    ex_call = rowSums(x[, sprintf("t%d_%s", rep(EX, each = 6), CALLS[1:6]), with = FALSE]),
    ex_ok   = rowSums(x[, sprintf("t%d_c%d", EX, EX), with = FALSE]),
    b_n     = rowSums(x[, paste0("t2_", CALLS), with = FALSE]),
    b_na    = y[["t2_cnone"]],
    b_wrong = rowSums(x[, paste0("t2_", WRONG2), with = FALSE]))
}))
r <- m[, .(recall     = sum(ex_ok[!K0]) / sum(ex_n[!K0] - ex_na[!K0]),
           accuracy   = sum(ex_ok[!K0]) / sum(ex_call[!K0]),
           wrong_2_2  = sum(b_wrong) / sum(b_n - b_na)), by = .(setting, run, D, H, L)]

# condition groups
GL <- c("Equal references, d ≤ 0.009", "Equal references, d 0.02 or 0.044", "D 0.02", "Unequal references")
r[, group := fifelse(H != L, GL[4], fifelse(D == 0.02, GL[3], fifelse(H %in% c("d020", "d044"), GL[2], GL[1])))]
fwrite(r, paste0(out, "_runs.tsv"), sep = "\t")
n_runs <- r[setting == "filtered", .N, by = group]
glab <- setNames(paste0(GL, " (", n_runs[match(GL, group), N], ")"), GL)
r[, group := factor(group, levels = GL)]
r[, setf  := factor(setting, levels = c("filtered", "none"), labels = c("Filtered", "No filtering"))]
GCOL <- setNames(c("#2a78d6", "#eb6834", "#1baf7a", "#e87ba4"), GL)

th <- theme_sim() + theme(panel.border = element_rect(colour = INK2, fill = NA, linewidth = 0.4), axis.line = element_blank(),
                          panel.grid.major.x = element_blank(),
                          plot.title = element_text(size = 9.5, face = "bold", colour = INK))
pj <- position_jitter(width = 0.22, height = 0, seed = 1)
panel <- function(y, ttl, log = FALSE) {
  p <- ggplot(r, aes(setf, pmax(.data[[y]] * 100, if (log) 0.01 else 0), colour = group)) +
    geom_point(position = pj, size = 1.5, alpha = 0.85, shape = 16) +
    scale_colour_manual(values = GCOL, labels = glab, drop = FALSE, name = NULL) +
    guides(colour = guide_legend(nrow = 2, override.aes = list(size = 2.5, alpha = 1))) +
    labs(x = NULL, y = NULL, title = ttl) + th
  if (log) p + scale_y_log10(limits = c(0.01, 100), breaks = c(0.01, 0.1, 1, 10, 100),
                             labels = c("0.01%", "0.1%", "1%", "10%", "100%"))
  else p + scale_y_continuous(limits = c(0, 100), labels = function(v) paste0(v, "%"))
}
ps <- list(panel("recall", "Exchange recall\n(of anchored genes)"),
           panel("accuracy", "Accuracy on\nexchanged genes"),
           panel("wrong_2_2", "Wrong calls on\n2:2 genes", log = TRUE))

if (any(r$wrong_2_2 < 1e-4)) message("note: wrong calls on 2:2 genes below 0.01% are drawn at 0.01%")
# legend taken from the first panel, panels drawn without it
g <- ggplotGrob(ps[[1]])
legend <- g$grobs[[which(grepl("guide-box", g$layout$name) & vapply(g$grobs, inherits, logical(1), "gtable"))[1]]]
ps <- lapply(ps, function(p) p + theme(legend.position = "none"))

width <- 8.4; heights <- c(0.35, 3.2, 0.6)
if (requireNamespace("svglite", quietly = TRUE)) {
  svglite::svglite(paste0(out, ".svg"), width = width, height = sum(heights), fix_text_size = FALSE)
} else {
  warning("svglite not installed: text in the SVG will not be editable"); grDevices::svg(paste0(out, ".svg"), width = width, height = sum(heights))
}
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(3, 3, heights = grid::unit(heights, "in"))))
grid::grid.text(sprintf("%s  (%s kb bins, %d×)", PROT_LAB[[data_type]], format(bin / 1000), cvg), x = 0.01, hjust = 0,
                gp = grid::gpar(fontsize = 11, col = INK), vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1:3))
for (i in 1:3) print(ps[[i]], vp = grid::viewport(layout.pos.row = 2, layout.pos.col = i))
grid::pushViewport(grid::viewport(layout.pos.row = 3, layout.pos.col = 1:3)); grid::grid.draw(legend); grid::popViewport()
invisible(grDevices::dev.off())
message("wrote ", out, ".svg")
print(r[, .(runs = .N, recall = paste(round(range(recall) * 100, 1), collapse = "-"),
            wrong_2_2 = paste(signif(range(wrong_2_2) * 100, 2), collapse = "-")), by = .(setting, group)][order(setting, group)])
