#!/usr/bin/env Rscript
# Figure: where HEAL breaks down (left) and an example of a manual scale (right).
# Left: accuracy against measured read misassignment for every equal-reference run (10 kb bins, 10x, filtered),
#       for 3:1/1:3 genes and 4:0/0:4 genes, with the limits 25% and 12.5% predicted by the misassignment model.
#       Curated equal-reference runs also show their accuracy with the manual scale (diamond), joined by an arrow.
# Right: healr's own copy-number plots (plot_bins) for one chromosome of one sample, for both subgenomes:
#        top row with the default scale and the DNAcopy segment means, bottom row with a manual scale.
#        Filtering and copy numbers as in the evaluation (mappability 0.9, GC 2, no count filter, global, no GC correction).
# Usage (from BMC_simulations, in HEAL's healr conda environment):
#   Rscript eval/fig_breaks.R <out prefix> <filtered dir> <manual dir> <misassignment tsv> <healr_list dir> <sample> <chr> <manual scale> [runs without a manual result]
# or, for the left panel alone:
#   Rscript eval/fig_breaks.R <out prefix> <filtered dir> <manual dir> <misassignment tsv> [runs without a manual result]
# e.g.
#   Rscript eval/fig_breaks.R eval/figs/fig_breaks eval/results_countoff/bin10000 eval/results/manual \
#     eval/misassignment_K0_10x.tsv heal_runs/D020_DNA_H_d009_L_d009/results/healr_bin10000/healr_list \
#     D020_KM4_10x chr3 0.7,1.3,2,2.7,3 D100_WGBS_H_d044_L_d044
# Inputs: filtered = setting 38 (global), manual dir = output of run_manual.sh
# (setting 38 or 1382 with a manual scale), misassignment = the K0 10x read-origin counts (run, H and L reads in
# the BAM assigned to H, H and L reads in the BAM assigned to L).
# Runs listed in the last argument are shown without their manual-scale point (no scale improved them).
# Writes <out prefix>.svg and <out prefix>_mechanism.tsv.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4 || length(args) %in% 6:7) stop("usage: fig_breaks.R <out prefix> <filtered dir> <manual dir> <misassignment tsv> [<healr_list dir> <sample> <chr> <manual scale>] [runs]")
left_only <- length(args) <= 5
script_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(script_dir, "fig_common.R"))
out <- args[1]; filt_dir <- args[2]; man_dir <- args[3]; mis_file <- args[4]
if (left_only) {
  no_manual <- if (length(args) == 5) strsplit(args[5], ",", fixed = TRUE)[[1]] else character(0)
} else {
  hl_dir <- args[5]; ex_smp <- args[6]; ex_chr <- args[7]; ex_scale <- as.numeric(strsplit(args[8], ",")[[1]])
  no_manual <- if (length(args) >= 9) strsplit(args[9], ",", fixed = TRUE)[[1]] else character(0)
}
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
BIN <- 10000L; COV <- 10L

# ---- accuracy per run (exchanged genes of KM1-KM5; discordant = wrong) ----
EX <- c(0, 1, 3, 4)
accuracy <- function(d) {
  d <- d[cov == COV & K0 == FALSE]
  called <- function(x, h) rowSums(x[, sprintf("t%d_%s", rep(h, each = 6), CALLS[1:6]), with = FALSE])
  correct <- function(x, h) rowSums(x[, sprintf("t%d_c%d", h, h), with = FALSE])
  d[, `:=`(c_all = called(.SD, EX), k_all = correct(.SD, EX), c31 = called(.SD, c(1, 3)), k31 = correct(.SD, c(1, 3)),
           c40 = called(.SD, c(0, 4)), k40 = correct(.SD, c(0, 4)))]
  d[, .(accuracy = sum(k_all) / sum(c_all), acc31 = sum(k31) / sum(c31), acc40 = sum(k40) / sum(c40)),
    by = .(run, D, prot, H, L)]
}

# ---- misassignment (K0, 10x): reads from the other subgenome among all assigned reads ----
mis <- fread(mis_file, header = FALSE, col.names = c("run", "Href_H", "Href_L", "Lref_H", "Lref_L"))
mis[, m := (Href_L + Lref_H) / (Href_H + Href_L + Lref_H + Lref_L)]

# ---- manual-scale results (both panels) ----
man <- rbind(read_results(man_dir, BIN, 38), read_results(man_dir, BIN, 1382), fill = TRUE)
runs <- unique(man$run)
man_acc <- accuracy(man)

# ---- left: mechanism ----
glob_acc <- accuracy(read_results(filt_dir, BIN, 38))
mech <- merge(glob_acc, mis[, .(run, m)], by = "run")[H == L]
fwrite(mech[order(prot, m)], paste0(out, "_mechanism.tsv"), sep = "\t")
mech[, grp := fifelse(prot == "DNA", "Standard DNA", fifelse(H == "d044", "Bisulfite, d 0.044", "Bisulfite"))]
long <- rbind(mech[, .(grp, m, panel = "3:1 and 1:3 genes", acc = acc31)],
              mech[, .(grp, m, panel = "4:0 and 0:4 genes", acc = acc40)])
lims <- data.table(panel = c("3:1 and 1:3 genes", "4:0 and 0:4 genes"), lim = c(25, 12.5))
# curated equal-reference runs: accuracy with the manual scale, at the same misassignment, joined by an arrow
mm <- merge(man_acc[H == L & !run %in% no_manual, .(run, acc31_m = acc31, acc40_m = acc40)], mech[, .(run, m, acc31, acc40)], by = "run")
arrows <- rbind(mm[, .(m, panel = "3:1 and 1:3 genes", from = acc31, to = acc31_m)],
                mm[, .(m, panel = "4:0 and 0:4 genes", from = acc40, to = acc40_m)])
arrows <- arrows[abs(to - from) >= 0.02]          # no arrow where the manual scale changed little
manpts <- rbind(mm[, .(m, panel = "3:1 and 1:3 genes", acc = acc31_m)], mm[, .(m, panel = "4:0 and 0:4 genes", acc = acc40_m)])
manpts[, grp := "Manual scale"]
GCOL <- c("Standard DNA" = "#0d366b", "Manual scale" = "#5fb4e8", "Bisulfite" = "#1b6b3a", "Bisulfite, d 0.044" = "#1b6b3a")   # dark blue, sky blue, dark green
GSHP <- c("Standard DNA" = 16, "Manual scale" = 18, "Bisulfite" = 17, "Bisulfite, d 0.044" = 2)
box <- theme(axis.line = element_blank(), panel.border = element_rect(colour = INK2, fill = NA, linewidth = 0.4),
             plot.title = element_text(size = 10, face = "bold"), legend.position = "bottom")
p1 <- ggplot(long, aes(m * 100, acc * 100, colour = grp, shape = grp)) +
  geom_vline(data = lims, aes(xintercept = lim), linetype = "dashed", colour = INK2, linewidth = 0.4) +
  geom_segment(data = arrows, aes(x = m * 100, xend = m * 100, y = from * 100, yend = to * 100), inherit.aes = FALSE,
               colour = "#a8a7a2", linewidth = 0.45, arrow = grid::arrow(length = grid::unit(0.06, "in"), type = "closed")) +
  geom_point(size = 1.9, stroke = 0.8) + geom_point(data = manpts, size = 2.6) + facet_wrap(~ panel, ncol = 1) +
  scale_colour_manual(values = GCOL, breaks = names(GCOL), name = NULL) +
  scale_shape_manual(values = GSHP, breaks = names(GSHP), name = NULL) +
  guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)) +
  scale_x_continuous(limits = c(0, 50), labels = function(v) paste0(v, "%")) +
  scale_y_continuous(limits = c(0, 100), labels = function(v) paste0(v, "%")) +
  labs(x = "Read misclassification", y = sprintf("Accuracy (%d×, 10 kb bins)", COV), title = "A  Where it breaks") + theme_sim() + box +
  theme(panel.grid.major.x = element_line(colour = GRID, linewidth = 0.4), strip.text = element_text(hjust = 0.5))



# ---- right: healr's plots, default scale with DNAcopy segments (top) and manual scale (bottom) ----
# heal_list: filtered heal list; avg: NULL for healr's global median, or a per-sample average list (method "manual")
example_panels <- function(filt, smp, chr, mscale, avg = NULL) {
  m <- if (is.null(avg)) "global" else "manual"; al <- if (is.null(avg)) FALSE else avg
  cn_def <- healr::get_cn(filt, method = m, average_list = al, full_output = TRUE)
  cn_man <- healr::get_cn(filt, method = m, average_list = al, full_output = TRUE, manual_scale = mscale)
  pb <- function(cn, dnacopy) healr::plot_bins(cn, view_sample = smp, specific_chr = chr, plot_cn = TRUE, add_DNAcopy = dnacopy,
                                               return_list = TRUE, method = m, average_list = al, ylim_max = 5,
                                               bin_point_size = 0.6, linewidth = 1.2)
  pd <- pb(cn_def, TRUE); pm <- pb(cn_man, FALSE)
  progs <- names(filt); sg <- setNames(paste("Subgenome", seq_along(progs)), progs)
  tidy <- function(p, ttl) p + ggplot2::labs(title = ttl, x = sprintf("Position on %s (Mb)", chr), y = "Copy\nnumber") +
    ggplot2::scale_x_continuous(labels = function(v) v / 1e6) + ggplot2::theme(plot.title = ggplot2::element_text(size = 10))
  # healr's default colour per subgenome; one legend, from the first top plot (it also shows the segment mean)
  pl <- c(lapply(seq_along(progs), function(i) { p <- progs[i]; g <- tidy(pd[[p]][[chr]], sprintf("%s, default scale", sg[[p]]))
            if (i > 1) g + ggplot2::theme(legend.position = "none") else g }),
          lapply(progs, function(p) tidy(pm[[p]][[chr]], sprintf("%s, manual scale (%s)", sg[[p]], paste(mscale, collapse = ", "))) +
                   ggplot2::theme(legend.position = "none")))
  patchwork::wrap_plots(pl, ncol = length(progs), byrow = TRUE) + patchwork::plot_layout(guides = "collect") +
    patchwork::plot_annotation(title = sprintf("B  %s, %s: default and manual scale", smp, chr))
}
svg_open <- function(file, width, height) {
  if (requireNamespace("svglite", quietly = TRUE)) svglite::svglite(file, width = width, height = height, fix_text_size = FALSE)
  else { warning("svglite not installed: text in the SVG will not be editable"); grDevices::svg(file, width = width, height = height) }
}
if (left_only) {
  svg_open(paste0(out, ".svg"), 4.5, 6.5); print(p1 + labs(title = "Where it breaks")); invisible(grDevices::dev.off())
  message("wrote ", out, ".svg")
} else if (!exists("PREVIEW")) {
  hl <- healr::read_heal_list(hl_dir)
  filt <- healr::filter_bins(hl, mappability_threshold = 0.9, gc_threshold = 2, count_threshold = FALSE, unknown_threshold = FALSE)
  p2 <- example_panels(filt, ex_smp, ex_chr, ex_scale)

  # ---- write: two panels side by side ----
  w <- c(4, 9); h <- 6.5
  if (requireNamespace("svglite", quietly = TRUE)) {
    svglite::svglite(paste0(out, ".svg"), width = sum(w), height = h, fix_text_size = FALSE)
  } else {
    warning("svglite not installed: text in the SVG will not be editable"); grDevices::svg(paste0(out, ".svg"), width = sum(w), height = h)
  }
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 2, widths = grid::unit(w, "in"))))
  print(p1, vp = grid::viewport(layout.pos.col = 1)); print(p2, vp = grid::viewport(layout.pos.col = 2))
  invisible(grDevices::dev.off())
  message("wrote ", out, ".svg")
}
