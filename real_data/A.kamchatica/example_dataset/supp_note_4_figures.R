# Supplementary Note 4 (bin size and filtering), on the A. kamchatica example dataset included in this repository:
# synthetic allotetraploid LL_RS7_G1_3, standard DNA (run DRR893466), reads of chromosome 1 only (see make_example_reads.sh),
# analysed with HEAL at 1 kb, 10 kb and 500 kb bins (see run_heal.slurm).
#   Supplementary Figure 5   unfiltered read counts, 10 kb bins
#   Supplementary Figure 6   read counts within 1 standard deviation of the median, 10 kb bins
#   Supplementary Figure 7   copy number alignment, 10 kb: left count filter only, right also mappability >= 0.95
#   Supplementary Figure 8   copy number alignment: left 1 kb (mappability >= 0.99), right 500 kb (mappability >= 0.6)
# Run from the repository root with healr 1.1.0:  Rscript real_data/A.kamchatica/example_dataset/supp_note_4_figures.R
# Needs no config: the data are in data/A.kamchatica_example/. Figures go to output/A.kamchatica_example/.

library(healr)

DATA      <- "data/A.kamchatica_example"
GENESPACE <- file.path(DATA, "syntenicHits")
OUT       <- "output/A.kamchatica_example"
SMP <- "test_sample"; CHR <- "chr1"
COLS <- c(A.halleri = "purple3", A.lyrata = "goldenrod")
# Widths: healr 1.1.0 writes the y-axis title horizontally; the extra width keeps the plotting area as with
# width 6 and a vertical title ("Counts" +0.4 inch, "Copy Number" +0.7 inch).
THREADS <- 4

# 10 kb
raw_10 <- read_heal_list(file.path(DATA, "10kb/healr_list"))
plot_bins(raw_10, view_sample = SMP, height = 5, width = 6.4, specific_chr = CHR,
          output_dir = file.path(OUT, "supp_fig_5"), device = "svg", color_map = COLS)

high_count_filter <- filter_bins(raw_10, mappability_threshold = F, gc_threshold = F, count_threshold = 1)
plot_bins(high_count_filter, view_sample = SMP, height = 5, width = 6.4, specific_chr = CHR,
          output_dir = file.path(OUT, "supp_fig_6"), device = "svg", color_map = COLS)

no_map_filt <- get_cn(high_count_filter, n_threads = THREADS)
aln <- get_heal_aln(no_map_filt, genespace_dir = GENESPACE, n_threads = THREADS)
plot_aln(no_map_filt, aln, view_sample = SMP, add_bins = "all", alpha = 0.05, specific_chr = CHR,
         height = 5, width = 6.7, output_dir = file.path(OUT, "supp_fig_7_left"), device = "svg", color_map = COLS)

map_filt <- filter_bins(raw_10, count_threshold = 1, mappability_threshold = 0.95, gc_threshold = F)
cn <- get_cn(map_filt, n_threads = THREADS)
aln_2 <- get_heal_aln(cn, genespace_dir = GENESPACE, n_threads = THREADS)
plot_aln(cn, aln_2, view_sample = SMP, add_bins = "all", alpha = 0.05, specific_chr = CHR,
         height = 5, width = 6.7, output_dir = file.path(OUT, "supp_fig_7_right"), device = "svg", color_map = COLS)

# 1 kb
raw_1 <- read_heal_list(file.path(DATA, "1kb/healr_list"))
filt_1 <- filter_bins(raw_1, mappability_threshold = 0.99, gc_threshold = F, count_threshold = 1)
cn_1 <- get_cn(filt_1, n_threads = THREADS)
aln_1 <- get_heal_aln(cn_1, genespace_dir = GENESPACE, n_threads = THREADS)
plot_aln(cn_1, aln_1, view_sample = SMP, add_bins = "all", alpha = 0.005, specific_chr = CHR,
         height = 5, width = 6.7, output_dir = file.path(OUT, "supp_fig_8_left"), device = "svg", color_map = COLS)

# 500 kb
raw_500 <- read_heal_list(file.path(DATA, "500kb/healr_list"))
filt_500 <- filter_bins(raw_500, mappability_threshold = 0.6, gc_threshold = F, count_threshold = 1)
cn_500 <- get_cn(filt_500, n_threads = THREADS)
aln_500 <- get_heal_aln(cn_500, genespace_dir = GENESPACE, n_threads = THREADS)
plot_aln(cn_500, aln_500, view_sample = SMP, add_bins = "all", alpha = 1, specific_chr = CHR,
         height = 5, width = 6.7, output_dir = file.path(OUT, "supp_fig_8_right"), device = "svg", color_map = COLS)
