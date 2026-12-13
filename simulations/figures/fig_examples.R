# Examples from single simulated runs (10 kb bins, count filter off):
#   Supplementary Figure 9   global and local medians of read counts with unequal references (D 0.04, bisulfite,
#                            references at d 0.009 and 0.02), exchange-free 10X sample, chromosome 1
#   Supplementary Figure 11  copy numbers before and after a manual scale (D 0.02, standard DNA, references at d 0.009)
# Run from the repository root with healr 1.1.0, after loading the paths:
#   set -a; source config.sh; set +a; Rscript simulations/figures/fig_examples.R

library(healr)

need <- function(k) { v <- Sys.getenv(k); if (v == "") stop(k, " is not set: run 'set -a; source config.sh; set +a' first"); v }
SIM <- need("SIM_DIR")
OUT <- file.path(need("OUT_DIR"), "simulations/figures")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
run_list <- function(run) read_heal_list(file.path(SIM, "heal_runs", run, "results/healr_bin10000/healr_list"))

#### Supplementary Figure 9
filt_uneq <- filter_bins(run_list("D040_WGBS_H_d009_L_d020"), count_threshold = F)

smp <- "D040_K0_10x"; chr <- "chr1"
progs <- names(filt_uneq)                                  # e.g. "H_d009", "L_d020"
lab   <- c("Subgenome 1 (reference d = 0.009)", "Subgenome 2 (reference d = 0.02)")
glob  <- median(unlist(lapply(filt_uneq, function(p) p$bins[[smp]])), na.rm = TRUE)   # both subgenomes
ymax  <- max(unlist(lapply(filt_uneq, function(p) p$bins[[smp]][p$bins$chr == chr])), na.rm = TRUE) * 1.05

svg(file.path(OUT, "supp_fig_9_unequal_medians.svg"), width = 10, height = 4.5)
layout(matrix(1:3, 1), widths = c(1, 1, 0.5)); par(mar = c(5, 5, 3, 1), oma = c(0, 2, 0, 0))
for (i in seq_along(progs)) {
  b   <- filt_uneq[[progs[i]]]$bins
  loc <- median(b[[smp]], na.rm = TRUE)                                              # this subgenome only
  x   <- b$chr == chr
  plot(b$start[x], b[[smp]][x], pch = 16, cex = 0.4, ylim = c(0, ymax),
       xlab = "Position (bp)", ylab = "", main = paste(lab[i], "chromosome 1"), las = 1)
  abline(h = glob, col = "red", lwd = 1.5); abline(h = loc, col = "green", lwd = 2.5)
}
mtext("Counts (10 kb bins)", side = 2, outer = TRUE, line = 0)
plot.new(); legend("center", legend = c("Global median", "Local median"), pt.bg = c("red", "green"),
                   pch = 21, pt.cex = 2, bty = "n")
dev.off()

#### Supplementary Figure 11
filt_man <- filter_bins(run_list("D020_DNA_H_d009_L_d009"), count_threshold = F)
cn_man <- get_cn(filt_man, full_output = T)
cn_man_man <- get_cn(filt_man, manual_scale = c(0.7, 1.3, 2, 2.7, 3.3), full_output = T)

plot_bins(cn_man, view_sample = "D020_KM1_10x", plot_cn = T, ylim_max = 5,
          add_DNAcopy = T, specific_chr = "chr4", output_dir = file.path(OUT, "supp_fig_11/before_manual"), device = "svg")
plot_bins(cn_man_man, view_sample = "D020_KM1_10x",
          specific_chr = c("chr4"), plot_cn = T, ylim_max = 5,
          add_DNAcopy = F, output_dir = file.path(OUT, "supp_fig_11/after_manual"), device = "svg")
