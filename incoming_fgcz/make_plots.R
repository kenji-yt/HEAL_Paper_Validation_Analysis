library(healr)

#######################
# Getting the results #
#######################

#### Read in data
dna_raw <- read_heal_list("/srv/kenlab/kenji/BMC_REVISION_WORK/revision_2/wgbs_vs_dna_vs_rna/data/dna_list")
wgbs_raw <- read_heal_list("/srv/kenlab/kenji/BMC_REVISION_WORK/revision_2/wgbs_vs_dna_vs_rna/data/wgbs_list")

#### Filtering
dna_filt <- filter_bins(dna_raw)
wgbs_filt <- filter_bins(wgbs_raw)

#### GC correction
dna_cor <- correct_gc(dna_filt, pch = ".", n_windows = 15, output_dir = "/srv/kenlab/kenji/BMC_REVISION_WORK/revision_2/plots/WGBS_vs_DNA/DNA_gc_correction", device = "svg")
wgbs_cor <- correct_gc(wgbs_filt, pch = ".", n_windows = 15, output_dir = "/srv/kenlab/kenji/BMC_REVISION_WORK/revision_2/plots/WGBS_vs_DNA/WGBS_gc_correction", device = "svg")

#### Get CN
dna_cn <- get_cn(dna_filt, n_threads = 10)
dna_cor_cn <- get_cn(dna_cor, n_threads = 10)
wgbs_cn <-  get_cn(wgbs_filt, n_threads = 10)
wgbs_cor_cn <- get_cn(wgbs_cor, n_threads = 10)

#### Get aln 
dna_aln <- get_heal_aln(dna_cn, genespace_dir = "/srv/kenlab/kenji/BMC_REVISION_WORK/revision_2/wgbs_vs_dna_vs_rna/data/genespace/", n_threads = 10)
dna_aln_cor <- get_heal_aln(dna_cor_cn, genespace_dir = "/srv/kenlab/kenji/BMC_REVISION_WORK/revision_2/wgbs_vs_dna_vs_rna/data/genespace/", n_threads = 10)
wgbs_aln <- get_heal_aln(wgbs_cn, genespace_dir = "/srv/kenlab/kenji/BMC_REVISION_WORK/revision_2/wgbs_vs_dna_vs_rna/data/genespace/", n_threads = 10)
wgbs_aln_cor <- get_heal_aln(wgbs_cor_cn, genespace_dir = "/srv/kenlab/kenji/BMC_REVISION_WORK/revision_2/wgbs_vs_dna_vs_rna/data/genespace/", n_threads = 10)


#### Get unequal for Supplementary Figure 7
raw_uneq <- read_heal_list("/srv/kenlab/kenji/BMC_REVISION_WORK/revision_2/plots/supp_fig_7/healr_list_D040_WGBS_H_d009_L_d020")
filt_uneq <- filter_bins(raw_uneq, count_threshold = F)
cn_uneq <- get_cn(filt_uneq)
cn_uneq_loc <- get_cn(filt_uneq, method = "local")

#### Get manual scale plot for Supplementarty Figure 8
raw_man <- read_heal_list("/srv/kenlab/kenji/BMC_simulations/results/manual_curation/heal_runs/D020_DNA_H_d009_L_d009/results/healr_bin10000/healr_list/")
filt_man <- filter_bins(raw_man, count_threshold = F)
cn_man <- get_cn(filt_man, full_output = T)
cn_man_man <- get_cn(filt_man, manual_scale = c(0.7, 1.3, 2, 2.7, 3.3), full_output = T)

####################
# Making the plots #
####################

#### Figure 3 A
plot_aln(wgbs_cor_cn, wgbs_aln_cor, view_sample = "HM_RS7_G1_3", ylim_max = 6, width = 8,
         color_map = c("purple3", "goldenrod"), alpha = 0.1, specific_chr = "chr5",
         add_bins = "all", device = "svg", output_dir = "/srv/kenlab/kenji/BMC_REVISION_WORK/revision_2/plots/figure3_A")

#### Figure 3 B
plot_aln_heat(wgbs_aln_cor, view_samples = "HM_RS7_G1_3",
              xrange = 0:4, yrange = 0:4, device = "svg", output_dir = "/srv/kenlab/kenji/BMC_REVISION_WORK/revision_2/plots/figure3_B")

#### Figure 3 C
plot_cn_heat(wgbs_cor_cn, chr_labels = TRUE, subgenome_labels = TRUE, width = 12,
             height = 3, chr_limits = TRUE, view_samples = paste0("HM_RS7_G1_", 1:3),
             device = "svg", output_dir = "/srv/kenlab/kenji/BMC_REVISION_WORK/revision_2/plots/figure3_C")

#### Supplementary Figure 3
plot_bins(dna_cor_cn, view_sample = "HM_RS7_G4_2", ylim_max = 6, height = 8, width = 10,
          specific_chr = "chr5", output_dir = "/srv/kenlab/kenji/BMC_REVISION_WORK/revision_2/plots/sup_fig_2",
          add_bins = T, plot_cn = T, bin_stats = c("mappability", "gc", "unknown"), device = "svg")


#### Supplementary Figure 7
smp <- "D040_K0_10x"; chr <- "chr1"
progs <- names(filt_uneq)                                  # e.g. "H_d009", "L_d020"
lab   <- c("Subgenome 1 (reference d = 0.009)", "Subgenome 2 (reference d = 0.02)")
glob  <- median(unlist(lapply(filt_uneq, function(p) p$bins[[smp]])), na.rm = TRUE)   # both subgenomes
ymax  <- max(unlist(lapply(filt_uneq, function(p) p$bins[[smp]][p$bins$chr == chr])), na.rm = TRUE) * 1.05

svg("/srv/kenlab/kenji/BMC_REVISION_WORK/revision_2/plots/supp_fig_7/supp_fig_7_uneq.svg", width = 10, height = 4.5)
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

#### Supplementary Figure 8
plot_bins(cn_man, view_sample = "D020_KM1_10x", plot_cn = T, ylim_max = 5,
          add_DNAcopy = T, specific_chr = "chr4", output_dir = "/srv/kenlab/kenji/BMC_REVISION_WORK/revision_2/plots/supp_fig_8/before_manual", device = "svg")
plot_bins(cn_man_man, view_sample = "D020_KM1_10x", 
          specific_chr = c("chr4"), plot_cn = T, ylim_max = 5,
          add_DNAcopy = F, output_dir = "/srv/kenlab/kenji/BMC_REVISION_WORK/revision_2/plots/supp_fig_8/after_manual", device = "svg")