library(healr)

#### Read in data
dna_raw <- read_heal_list("/srv/kenlab/kenji/BMC_REVISION_WORK/revision_2/wgbs_vs_dna_vs_rna/data/dna_list")

#### Supplementary Figure 2: GC correction plot
sup_fig_2_filt <- filter_bins(dna_raw, gc_threshold = 2.5)
dna_gc_correct <- correct_gc(sup_fig_2_filt, 
                             output_dir = "/srv/kenlab/kenji/BMC_REVISION_WORK/revision_2/plots/supplementary_figure_2/gc_correct_plots",
                             n_threads = 30, cex = 0.1, ymax = 4.5, device = "svg")
