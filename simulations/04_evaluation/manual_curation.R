# Manual curation of simulated runs: for each run, the default call and the manual scale chosen by eye
# (recorded in manual_scales.tsv and evaluated with run_manual.sh). Interactive: plots open in the session.
# Run from the repository root with healr 1.1.0, after 'set -a; source config.sh; set +a'.
library(healr)

need <- function(k) { v <- Sys.getenv(k); if (v == "") stop(k, " is not set: run 'set -a; source config.sh; set +a' first"); v }
run_list <- function(run) read_heal_list(file.path(need("SIM_DIR"), "heal_runs", run, "results/healr_bin10000/healr_list"))

# D020_DNA_H_d009_L_d009
raw <- run_list("D020_DNA_H_d009_L_d009")
filt <- filter_bins(raw, count_threshold = F)
cn <- get_cn(filt, full_output = T)
plot_bins(cn, view_sample = "D020_KM1_10x", plot_cn = T, add_DNAcopy = T)
cn_man <- get_cn(filt, manual_scale = c(0.7, 1.3, 2, 2.7, 3.3), full_output = T)
plot_bins(cn_man, view_sample = "D020_KM1_10x", specific_chr = c("chr4", "chr3"), plot_cn = T, add_DNAcopy = T)

# D040_DNA_H_d020_L_d020
raw <- run_list("D040_DNA_H_d020_L_d020")
filt <- filter_bins(raw)
cn <- get_cn(filt, full_output = T)
plot_bins(cn, view_sample = "D040_KM1_10x", specific_chr = c("chr4", "chr3"), plot_cn = T, add_DNAcopy = T)
cn_man <- get_cn(filt, manual_scale = c(0.7, 1.3, 2, 2.7, 3), full_output = T)
plot_bins(cn_man, view_sample = "D040_KM1_10x", specific_chr = c("chr4", "chr3"), plot_cn = T, add_DNAcopy = T)

# D200_DNA_H_d020_L_d020
raw <- run_list("D200_DNA_H_d020_L_d020")
filt <- filter_bins(raw)
cn <- get_cn(filt, full_output = T)
plot_bins(cn, view_sample = "D200_KM1_10x", specific_chr = c("chr4", "chr3"), plot_cn = T, add_DNAcopy = T)
cn_man <- get_cn(filt, manual_scale = c(0.8, 1.3, 2, 2.6, 3), full_output = T)
plot_bins(cn_man, view_sample = "D200_KM1_10x", specific_chr = c("chr4", "chr3"), plot_cn = T, add_DNAcopy = T)

# D060_DNA_H_d044_L_d044
raw <- run_list("D060_DNA_H_d044_L_d044")
filt <- filter_bins(raw)
cn <- get_cn(filt, full_output = T)
plot_bins(cn, view_sample = "D060_KM1_10x", specific_chr = c("chr4", "chr3", "chr5", "chr7"), plot_cn = T, add_DNAcopy = T)
cn_man <- get_cn(filt, manual_scale = c(1.2, 1.75, 2, 2.25, 2.8), full_output = T)
plot_bins(cn_man, view_sample = "D060_KM1_10x", specific_chr = c("chr4", "chr3"), plot_cn = T, add_DNAcopy = T)

# D200_DNA_H_d044_L_d044
raw <- run_list("D200_DNA_H_d044_L_d044")
filt <- filter_bins(raw)
cn <- get_cn(filt, full_output = T)
plot_bins(cn, view_sample = "D200_KM1_10x",specific_chr = c("chr4", "chr3", "chr5", "chr7"), plot_cn = T, add_DNAcopy = T)
cn_man <- get_cn(filt, manual_scale = c(1.5, 1.8, 2, 2.2, 2.6), full_output = T)
plot_bins(cn_man, view_sample = "D200_KM1_10x", specific_chr = c("chr4", "chr3"), plot_cn = T, add_DNAcopy = T)

# D020_WGBS_H_d009_L_d009
raw <- run_list("D020_WGBS_H_d009_L_d009")
filt <- filter_bins(raw)
cn <- get_cn(filt, full_output = T)
plot_bins(cn, view_sample = "D020_KM1_10x", specific_chr = c("chr4", "chr3"), plot_cn = T, add_DNAcopy = T)
cn_man <- get_cn(filt, manual_scale = c(0.7, 1.2, 2, 2.8, 3.3), full_output = T)
plot_bins(cn_man, view_sample = "D020_KM1_10x", specific_chr = c("chr4", "chr3"), plot_cn = T, add_DNAcopy = T)

# D100_DNA_H_d044_L_d009
raw <- run_list("D100_DNA_H_d044_L_d009")
filt <- filter_bins(raw)
cn <- get_cn(filt, full_output = T)
plot_bins(cn, view_sample = "D100_KM1_10x", specific_chr = c("chr4", "chr3"), plot_cn = T, add_DNAcopy = T)
cn_man <- get_cn(filt, method = "local", manual_scale = c(0.1, 1.1, 2, 2.9, 3.9), full_output = T)
plot_bins(cn_man, view_sample = "D100_KM1_10x", specific_chr = c("chr4", "chr3"), plot_cn = T, add_DNAcopy = T, method = "local")
#### HERE THE ISSUE IS THAT L has very compressed scale and H not, so one manual scale cannot fit both. 

# D150_DNA_H_d009_L_d020
raw <- run_list("D150_DNA_H_d009_L_d020")
filt <- filter_bins(raw)
cn <- get_cn(filt, full_output = T)
plot_bins(cn, view_sample = "D150_KM1_10x", specific_chr = c("chr4", "chr3"), plot_cn = T, add_DNAcopy = T)
cn_man <- get_cn(filt, manual_scale = c(0.6, 1.3, 2, 2.7, 3.4), full_output = T, method = "local")
plot_bins(cn_man, view_sample = "D150_KM1_10x", specific_chr = c("chr4", "chr3"), plot_cn = T, add_DNAcopy = T, method = "local")

# D100_WGBS_H_d044_L_d044
raw <- run_list("D100_WGBS_H_d044_L_d044")
filt <- filter_bins(raw)
cn <- get_cn(filt, full_output = T)
plot_bins(cn, view_sample = "D100_KM1_10x", specific_chr = c("chr4", "chr3"), plot_cn = T, add_DNAcopy = T)
cn_man <- get_cn(filt, manual_scale = c(0.3, 1.1, 2, 2.7, 3.2), full_output = T)
plot_bins(cn_man, view_sample = "D100_KM1_10x", specific_chr = c("chr4", "chr3"), plot_cn = T, add_DNAcopy = T)
### HERE the behaviour is really problematic and hard to solve.


# D150_DNA_H_d020_L_d020
raw <- run_list("D150_DNA_H_d020_L_d020")
filt <- filter_bins(raw)
cn <- get_cn(filt, full_output = T)
plot_bins(cn, view_sample = "D150_KM1_10x", specific_chr = c("chr4", "chr3"), plot_cn = T, add_DNAcopy = T)
cn_man <- get_cn(filt, manual_scale = c(0.9, 1.5, 2, 2.6, 3), full_output = T)
plot_bins(cn_man, view_sample = "D150_KM1_10x", specific_chr = c("chr4", "chr3"), plot_cn = T, add_DNAcopy = T)

# D100_DNA_H_d044_L_d044
raw <- run_list("D100_DNA_H_d044_L_d044")
filt <- filter_bins(raw)
cn <- get_cn(filt, full_output = T)
plot_bins(cn, view_sample = "D100_KM1_10x", specific_chr = c("chr6"), plot_cn = T, add_DNAcopy = T)
cn_man <- get_cn(filt, manual_scale = c(1.1, 1.6, 2, 2.4, 2.9), full_output = T)
plot_bins(cn_man, view_sample = "D100_KM1_10x", specific_chr = c("chr4", "chr3"), plot_cn = T, add_DNAcopy = T)
