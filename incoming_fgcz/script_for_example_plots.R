# Load packages
library(healr)

# Load & filter data
kam_raw <- read_heal_list("/srv/kenlab/kenji/BMC_REVISION_WORK/revision_2/wgbs_vs_dna_vs_rna/data/dna_list")
kam_filt <- filter_bins(kam_raw, count_threshold = 0.7)
kam_cor <- correct_gc(kam_filt)

# Get copy number & alignment
kam_cn <- get_cn(kam_cor, n_threads = 10, full_output = T)
kam_aln <- get_heal_aln(kam_cn, n_threads = 10,
                        genespace_dir = "/srv/kenlab/kenji/BMC_REVISION_WORK/revision_2/wgbs_vs_dna_vs_rna/data/genespace/")

# Plots
plot_cn_heat(kam_cn, view_samples = paste0("LL_RS7_G4_", 1:3),
             chr_limits = T, chr_limit_thickness = 0.3,
             chr_labels = T)

plot_all_bins(kam_cn, view_samples = paste0("LL_RS7_G4_", 1:3),
              add_bins = T, bin_point_size = 0.1, plot_cn = T)

plot_bins(kam_cn, view_sample = "LL_RS7_G4_1", plot_cn = T, add_bins = T,bin_stats = c("mappability", "gc", "unknown"))

plot_riparian(kam_aln, kam_cn, view_samples = "LL_RS7_G4_1",
              genespace_dir = "/srv/kenlab/kenji/BMC_REVISION_WORK/revision_2/wgbs_vs_dna_vs_rna/data/genespace/")
              