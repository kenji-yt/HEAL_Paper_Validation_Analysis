# A. kamchatica figures from the chromosome-level HEAL runs (12 RS7 samples, standard DNA and bisulfite):
#   Figure 4 A-C           bisulfite data, GC-corrected
#   Supplementary Figure 3  standard DNA, GC-corrected, with bin statistics
#   GC-correction plots of both data types (written by correct_gc; bisulfite: Supplementary Figure 18)
# Run from the repository root with healr 1.1.0, after loading the paths:
#   set -a; source config.sh; set +a; Rscript real_data/A.kamchatica/figures/make_plots.R
# The simulation examples once made here (Supplementary Figures 9 and 11) are in simulations/figures/fig_examples.R.

library(healr)

need <- function(k) { v <- Sys.getenv(k); if (v == "") stop(k, " is not set: run 'set -a; source config.sh; set +a' first"); v }
AKAM <- need("AKAM_DIR")
OUT  <- file.path(need("OUT_DIR"), "A.kamchatica/figures")
GENESPACE <- file.path(AKAM, "rs7/HEAL_dna/results/genespace/run_dir")

#######################
# Getting the results #
#######################

#### Read in data
dna_raw <- read_heal_list(file.path(AKAM, "rs7/HEAL_dna/10kb/healr/healr_list"))
wgbs_raw <- read_heal_list(file.path(AKAM, "rs7/HEAL_wgbs/results_run_1/healr/healr_list"))

#### Filtering
dna_filt <- filter_bins(dna_raw)
wgbs_filt <- filter_bins(wgbs_raw)

#### GC correction
dna_cor <- correct_gc(dna_filt, pch = ".", n_windows = 15, output_dir = file.path(OUT, "WGBS_vs_DNA/DNA_gc_correction"), device = "svg")
wgbs_cor <- correct_gc(wgbs_filt, pch = ".", n_windows = 15, output_dir = file.path(OUT, "supp_fig_18_gc_correction_bisulfite"), device = "svg")

#### Get CN
dna_cor_cn <- get_cn(dna_cor, n_threads = 10)
wgbs_cor_cn <- get_cn(wgbs_cor, n_threads = 10)

#### Get aln
wgbs_aln_cor <- get_heal_aln(wgbs_cor_cn, genespace_dir = GENESPACE, n_threads = 10)

####################
# Making the plots #
####################

#### Figure 4 A
plot_aln(wgbs_cor_cn, wgbs_aln_cor, view_sample = "HM_RS7_G1_3", ylim_max = 6, width = 8,
         color_map = c("purple3", "goldenrod"), alpha = 0.1, specific_chr = "chr5",
         add_bins = "all", device = "svg", output_dir = file.path(OUT, "figure4_A"))

#### Figure 4 B
plot_aln_heat(wgbs_aln_cor, view_samples = "HM_RS7_G1_3",
              xrange = 0:4, yrange = 0:4, device = "svg", output_dir = file.path(OUT, "figure4_B"))

#### Figure 4 C
plot_cn_heat(wgbs_cor_cn, chr_labels = TRUE, subgenome_labels = TRUE, width = 12,
             height = 3, chr_limits = TRUE, view_samples = paste0("HM_RS7_G1_", 1:3),
             device = "svg", output_dir = file.path(OUT, "figure4_C"))

#### Supplementary Figure 3
plot_bins(dna_cor_cn, view_sample = "HM_RS7_G4_2", ylim_max = 6, height = 8, width = 10,
          specific_chr = "chr5", output_dir = file.path(OUT, "supp_fig_3"),
          add_bins = T, plot_cn = T, bin_stats = c("mappability", "gc", "unknown"), device = "svg")
