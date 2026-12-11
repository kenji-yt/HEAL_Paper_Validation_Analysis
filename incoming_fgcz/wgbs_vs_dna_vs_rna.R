library(healr)
library(foreach)
library(data.table)

#### Functions

# Get Coverage
get_cov <- function(heal_list){
  samples <- setdiff(colnames(heal_list$A.halleri$bins), c("chr",
                                                          "start", "mappability", 
                                                          "gc_content", "end"))
  cov <- unlist(foreach(s = samples)%do%{
    med <- median(c(heal_list$A.halleri$bins[[s]], heal_list$A.lyrata$bins[[s]]), na.rm = T)
    cov <- med*150/10000
    return(cov)
  })
  names(cov) <- samples
  return(cov)
}

# Compare CN
compare_cn <- function(list_a, list_b) {
  per_prog <- list(); bins <- list()
  for (prog in intersect(names(list_a), names(list_b))) {
    a <- data.table::as.data.table(list_a[[prog]]$CN); b <- data.table::as.data.table(list_b[[prog]]$CN)
    samples <- setdiff(intersect(names(a), names(b)), c("chr", "start", "end", "gc_content", "mappability"))
    m <- merge(a[, c("chr", "start", samples), with = FALSE], b[, c("chr", "start", samples), with = FALSE],
               by = c("chr", "start"), suffixes = c("_a", "_b"))
    # Bin information (GC content, mappability, unknown reads) from list a, or list b if a has none
    info <- list_a[[prog]]$bin_info
    if (is.null(info)) info <- list_b[[prog]]$bin_info
    if (is.null(info)) info <- a[, intersect(c("chr", "start", "gc_content", "mappability"), names(a)), with = FALSE]
    info <- data.table::as.data.table(info)
    for (smp in samples) {
      x <- m[[paste0(smp, "_a")]]; y <- m[[paste0(smp, "_b")]]; both <- !is.na(x) & !is.na(y)
      per_prog[[length(per_prog) + 1]] <- data.table::data.table(sample = smp, both_called = sum(both), different = sum(x[both] != y[both]))
      unk_col <- paste0(smp, "_unknown")
      bin_dt <- data.table::data.table(subgenome = prog, sample = smp, chr = m$chr, start = m$start, cn_a = x, cn_b = y,
                                       status = ifelse(both, ifelse(x == y, "same", "different"), NA_character_))
      keep_cols <- intersect(c("chr", "start", "gc_content", "mappability", unk_col), names(info))
      bin_dt <- merge(bin_dt, info[, keep_cols, with = FALSE], by = c("chr", "start"), all.x = TRUE, sort = FALSE)
      if (unk_col %in% names(bin_dt)) data.table::setnames(bin_dt, unk_col, "unknown_reads") else bin_dt[, unknown_reads := NA_real_]
      data.table::setcolorder(bin_dt, c("subgenome", "sample", "chr", "start", "cn_a", "cn_b", "status"))
      bins[[length(bins) + 1]] <- bin_dt
    }
  }
  summary <- data.table::rbindlist(per_prog)[, .(both_called = sum(both_called), different = sum(different)), by = sample]
  summary[, percent_different := round(100 * different / both_called, 2)]
  return(list(summary = summary, bins = data.table::rbindlist(bins, use.names = TRUE, fill = TRUE)))
}

# Compare aln: list a is the reference (e.g. standard DNA), list b is compared with it (e.g. bisulfite).
# One call per anchor (rows of the same anchor that disagree count as discordant), matched on the gene IDs.
#   accuracy:            anchors exchanged in a (concordant, not balanced) that b calls the same, among those called in b
#   false_exchange_rate: anchors balanced (2:2) in a that b calls differently (exchange or discordant), among those called in b
#   false_exchange_only: same, counting only concordant exchange calls in b (discordant calls excluded)
compare_aln <- function(aln_a, aln_b) {
  one_call <- function(x, id_cols, cn_cols) {
    x <- unique(data.table::as.data.table(x)[, c(id_cols, cn_cols), with = FALSE])
    x[, .(call = if (.N > 1) "dis"
          else if (anyNA(unlist(.SD))) NA_character_
          else if (sum(unlist(.SD)) != 2 * length(cn_cols)) "dis"
          else paste(unlist(.SD), collapse = ":")), by = id_cols, .SDcols = cn_cols]
  }
  out <- list()
  for (smp in intersect(names(aln_a), names(aln_b))) {
    id_cols <- grep("^id_", names(aln_a[[smp]]), value = TRUE); cn_cols <- sub("^id_", "cn_", id_cols)
    balanced <- paste(rep(2, length(cn_cols)), collapse = ":")
    m <- merge(one_call(aln_a[[smp]], id_cols, cn_cols), one_call(aln_b[[smp]], id_cols, cn_cols),
               by = id_cols, suffixes = c("_a", "_b"))
    m <- m[!is.na(call_a) & !is.na(call_b)]                        # called in both
    ex  <- m[call_a != balanced & call_a != "dis"]                 # exchanged in a
    bal <- m[call_a == balanced]                                   # balanced in a
    out[[smp]] <- data.table::data.table(
      sample = smp, both_called = nrow(m), different = sum(m$call_a != m$call_b),
      percent_different = round(100 * mean(m$call_a != m$call_b), 2),
      exchanged_a = nrow(ex), accuracy = round(100 * mean(ex$call_b == ex$call_a), 2),
      balanced_a = nrow(bal), false_exchange_rate = round(100 * mean(bal$call_b != balanced), 3),
      false_exchange_only = round(100 * mean(bal$call_b != balanced & bal$call_b != "dis"), 3))
  }
  data.table::rbindlist(out)
}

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


#### Compare 
aln_diff <- compare_aln(dna_aln, wgbs_aln)
aln_diff_cor <- compare_aln(dna_aln, wgbs_aln_cor)
aln_diff_cor_cor <- compare_aln(dna_aln_cor, wgbs_aln_cor)

aln_diff_vec <- aln_diff$percent_different
aln_diff_cor_vec <- aln_diff_cor$percent_different
aln_diff_cor_cor_vec <- aln_diff_cor_cor$percent_different

names(aln_diff_vec) <- aln_diff$sample
names(aln_diff_cor_vec) <- aln_diff_cor$sample
names(aln_diff_cor_cor_vec) <- aln_diff_cor_cor$sample

# m20_cn_diff <- compare_cn(dna_cn, m20_cn)
# wgbs_cn_diff <- compare_cn(dna_cn, wgbs_cn)
# wgbs_cn_cor_diff <- compare_cn(dna_cn, wgbs_cn_corrected)
#   
# par(mfrow=c(1,2))
# plot(as.factor(m20_cn_diff$bins$status), m20_cn_diff$bins$gc_content,
#      main = "20M", ylab = "GC content", 
#      xlab = "CN status")
# plot(as.factor(wgbs_cn_diff$bins$status), wgbs_cn_diff$bins$gc_content,
#      main = "WGBS", ylab = "GC content", 
#      xlab = "CN status")
# 
# plot(as.factor(m20_cn_diff$bins$status), m20_cn_diff$bins$mappability,
#      main = "20M", ylab = "mappability", 
#      xlab = "CN status")
# plot(as.factor(wgbs_cn_diff$bins$status), wgbs_cn_diff$bins$mappability,
#      main = "WGBS", ylab = "mappability", 
#      xlab = "CN status")
# 
# 
# plot(as.factor(m20_cn_diff$bins$status), log(m20_cn_diff$bins$unknown_reads),
#      main = "20M", ylab = "Unknown reads", 
#      xlab = "CN status")
# plot(as.factor(wgbs_cn_diff$bins$status), log(wgbs_cn_diff$bins$unknown_reads),
#      main = "WGBS", ylab = "Unknown reads", 
#      xlab = "CN status")
# 
# plot(as.factor(cn_diff$bins$status), cn_diff$bins$gc_content)
# plot(as.factor(cn_diff$bins$status), cn_diff$bins$mappability)
# plot(as.factor(cn_diff$bins$status), log(cn_diff$bins$unknown_reads))
# 
# wilcox.test(cn_diff$bins$gc_content[cn_diff$bins$status=="same"], cn_diff$bins$gc_content[cn_diff$bins$status=="different"])
# wilcox.test(cn_diff$bins$mappability[cn_diff$bins$status=="same"], cn_diff$bins$mappability[cn_diff$bins$status=="different"])
# wilcox.test(cn_diff$bins$unknown_reads[cn_diff$bins$status=="same"], cn_diff$bins$unknown_reads[cn_diff$bins$status=="different"])
# 
# plot(rep(wgbs_cn$A.halleri$bin_info$gc_content, length(6:ncol(wgbs_cn$A.halleri$bin_info)), unlist(wgbs_cn$A.halleri$bin_info[,6:ncol(wgbs_cn$A.halleri$bin_info)])))
# 

aln_diff <- compare_aln(dna_aln, wgbs_aln)
aln_diff_cor <- compare_aln(dna_aln, wgbs_aln_cor)
aln_diff_cor_cor <- compare_aln(dna_aln_cor, wgbs_aln_cor)

aln_diff_vec <- aln_diff$percent_different
aln_diff_cor_vec <- aln_diff_cor$percent_different
aln_diff_cor_cor_vec <- aln_diff_cor_cor$percent_different

names(aln_diff_vec) <- aln_diff$sample
names(aln_diff_cor_vec) <- aln_diff_cor$sample
names(aln_diff_cor_cor_vec) <- aln_diff_cor_cor$sample

# Get coverage 
wgbs_cov <- get_cov(wgbs_raw)
plot(wgbs_cov, cn_diff_vec, pch=16)
plot(c(wgbs_cov,wgbs_cov), c(aln_diff_vec, aln_diff_cor_vec),
     col=c(rep("red", length(aln_diff_vec)), rep("green3", length(aln_diff_vec))), pch=16)
plot(wgbs_cov, aln_diff_cor_vec, pch=16)


plot_bins(wgbs_cn, output_dir = "/srv/kenlab/kenji/BMC_REVISION_WORK/revision_2/wgbs_vs_dna_vs_rna/results/error_chr4_plots", specific_chr = "chr4", plot_cn = T, alpha = 0.5, bin_stats = c("mappability", "gc", "unknown"))

areli <- rle(wgbs_cn$A.halleri$CN$HM_RS7_G4_1[wgbs_cn$A.halleri$CN$chr=="chr4"])
areli <- cumsum(areli$lengths)
wgbs_cn$A.halleri$CN$HM_RS7_G4_1[wgbs_cn$A.halleri$CN$chr=="chr4"][725:731]
wgbs_cn$A.halleri$CN$end[wgbs_cn$A.halleri$CN$chr=="chr4"][725:731]

plot_bins(wgbs_cn, view_sample = "HM_RS7_G4_1", specific_chr = "chr4", plot_cn = T, alpha = 0.5, bin_stats = c("mappability", "gc", "unknown"))
plot_bins(wgbs_cn_corrected, view_sample = "HM_RS7_G4_1", specific_chr = "chr4", plot_cn = T, alpha = 0.5, bin_stats = c("mappability", "gc", "unknown"))

gc_area <- wgbs_cn$A.halleri$bin_info$gc_content[wgbs_cn$A.halleri$bin_info$start<15860000 & wgbs_cn$A.halleri$bin_info$chr=="chr4"]
median(gc_area)
median(wgbs_cn$A.halleri$bin_info$gc_content)

plot_cn_heat(dna_cn, view_samples = c("HM_RS7_G1_1","HM_RS7_G1_2","HM_RS7_G1_3"), chr_limits = T, chr_labels = T, subgenome_labels = T)
#plot_cn_heat(rna_cn, view_samples = c("HM_RS7_G1_1","HM_RS7_G1_2","HM_RS7_G1_3"))
plot_cn_heat(wgbs_cn, view_samples = c("HM_RS7_G1_1","HM_RS7_G1_2","HM_RS7_G1_3"))

