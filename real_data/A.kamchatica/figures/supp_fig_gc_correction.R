# Supplementary Figure 4: GC correction of the A. kamchatica standard DNA read counts (chromosome-level run).
# Run from the repository root with healr 1.1.0, after loading the paths:
#   set -a; source config.sh; set +a; Rscript real_data/A.kamchatica/figures/supp_fig_gc_correction.R

library(healr)

need <- function(k) { v <- Sys.getenv(k); if (v == "") stop(k, " is not set: run 'set -a; source config.sh; set +a' first"); v }

#### Read in data
dna_raw <- read_heal_list(file.path(need("AKAM_DIR"), "rs7/HEAL_dna/results/healr/healr_list"))

#### Supplementary Figure 4: GC correction plot
sup_fig_filt <- filter_bins(dna_raw, gc_threshold = 2.5)
dna_gc_correct <- correct_gc(sup_fig_filt,
                             output_dir = file.path(need("OUT_DIR"), "A.kamchatica/figures/supp_fig_4_gc_correction"),
                             n_threads = 30, cex = 0.1, ymax = 4.5, device = "svg")
