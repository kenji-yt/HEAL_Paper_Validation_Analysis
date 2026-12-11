# Compare HEAL copy-number calls for the 12 synthetic A. kamchatica RS7 samples made with two reference sets:
#   complete:   chromosome-level assemblies of the parental accessions (d ~ 0): the reference result
#   fragmented: scaffold-level assemblies of other accessions (A. halleri gemmifera v2.2, A. lyrata MN47 v1)
# for standard DNA and bisulfite data. Genes are matched across the four assemblies by reciprocal best hits among
# GENESPACE anchors (gene quartets), and calls are compared per gene pair, joined on gene IDs.
#
# Versions of the fragmented run, each compared with the complete run processed as in the rest of the paper:
#   default    healr defaults (global method, no GC correction)
#   local      each subgenome normalized to its own median (get_cn method "local")
#   local_gc   GC correction fitted on locally normalized counts, then method "local"
# Fragmented runs: scaffolds shorter than MIN_BINS bins are removed before copy number calling (on one-bin
# scaffolds DNAcopy's smoothing can give negative segment means).
#
# Run in R with healr 1.1.0. Paths and settings are in the CONFIG block.
# Outputs in OUT_DIR:
#   per_sample.tsv          one row per data type, version and sample
#   summary.tsv             median, minimum and maximum over samples (also printed)
#   confusion_<type>_<version>.tsv   complete call (rows) x fragmented call (columns), summed over samples
# A call is "H:L" (A. halleri : A. lyrata copies) when the two add up to 4, "dis" when they don't (or when rows of
# the same gene pair disagree) and "none" when the gene pair has no call.

suppressPackageStartupMessages({ library(healr); library(data.table) })

# ============================== CONFIG ==============================
# Usage: Rscript compare_frag_complete_rs7.R <DATA> <GEN_DIR> <OUT_DIR> [THREADS]
#   DATA     folder holding rs7/ and frag/ (the HEAL runs, or the unpacked frag_compare_input.tar.gz)
#   GEN_DIR  syntenicHits folder of the GENESPACE run on all four assemblies
#   OUT_DIR  output folder
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: Rscript compare_frag_complete_rs7.R <DATA> <GEN_DIR> <OUT_DIR> [THREADS]")
DATA <- args[1]; GEN_DIR <- args[2]; OUT_DIR <- args[3]
THREADS  <- if (length(args) >= 4) as.integer(args[4]) else 10
MIN_BINS <- 5

RUNS <- list(
  DNA  = list(comp = "rs7/HEAL_dna/results",         frag = "frag/dna_HEAL/results"),
  WGBS = list(comp = "rs7/HEAL_wgbs/results_run_1",  frag = "frag/wgbs_HEAL/results"))
# GENESPACE output of the same assemblies (both data types share one per reference set)
GS <- list(comp = "rs7/HEAL_dna/results/genespace/run_dir", frag = "frag/dna_HEAL/results/genespace/run_dir")
# Processing of the complete (reference) run: defaults for standard DNA, GC-corrected for bisulfite (as in Figure 3)
COMP_GC <- c(DNA = FALSE, WGBS = TRUE)
# ====================================================================

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

drop_short <- function(hl, min_bins) {
  lapply(hl, function(p) {
    keep <- p$bins[, .N, by = chr][N >= min_bins, chr]
    lapply(p, function(x) if (is.data.table(x) && "chr" %in% names(x)) x[chr %in% keep] else x)
  })
}
aln_of <- function(hl, method, gc, local_gc, gs) {
  if (gc) hl <- correct_gc(hl, n_threads = THREADS, local_normalize = local_gc)
  get_heal_aln(get_cn(hl, method = method, n_threads = THREADS), genespace_dir = gs, n_threads = THREADS)
}

# ---- gene quartets across the four assemblies (reciprocal best hits among anchors, as before) ----
rbh <- function(dt, s1, s2) {
  a <- dt[order(-bitScore), .SD[1], by = id1]; b <- dt[order(-bitScore), .SD[1], by = id2]
  x <- merge(a[, .(id1, id2)], b[, .(id1, id2)], by = c("id1", "id2"))
  setnames(x, c("id1", "id2"), c(s1, s2))[]
}
hits <- list()
for (f in grep("synHits", list.files(GEN_DIR, full.names = TRUE), value = TRUE)) {
  dt <- fread(cmd = paste("zcat", shQuote(f)))[isAnchor == TRUE]   # zcat: no R.utils needed
  if (uniqueN(dt$genome1) == 1 && unique(dt$genome1) != unique(dt$genome2))
    hits[[paste0(unique(dt$genome1), "_VS_", unique(dt$genome2))]] <- dt
}
q <- rbh(hits$A.halleri_same_VS_A.lyrata_other, "id_hal_same", "id_lyr")
q <- q[rbh(hits$A.halleri_same_VS_A.halleri_other, "id_hal_same", "id_hal"), on = "id_hal_same", nomatch = 0]
q <- q[rbh(hits$A.halleri_same_VS_A.lyrata_same, "id_hal_same", "id_lyr_same"), on = "id_hal_same", nomatch = 0]
q <- q[rbh(hits$A.halleri_other_VS_A.lyrata_other, "id_hal", "id_lyr"), on = c("id_hal", "id_lyr"), nomatch = 0]
q <- q[rbh(hits$A.lyrata_same_VS_A.halleri_other, "id_lyr_same", "id_hal"), on = c("id_lyr_same", "id_hal"), nomatch = 0]
q <- q[rbh(hits$A.lyrata_same_VS_A.lyrata_other, "id_lyr_same", "id_lyr"), on = c("id_lyr_same", "id_lyr"), nomatch = 0]
q <- unique(q[, .(id_hal_same, id_lyr_same, id_hal, id_lyr)])
cat("Gene quartets matched across the four assemblies:", nrow(q), "(earlier analysis: 19,845)\n")

# ---- one call per gene pair, and the comparison ----
pair_calls <- function(aln_smp) {
  d <- unique(as.data.table(aln_smp)[, .(id_h = id_A.halleri, id_l = id_A.lyrata, h = cn_A.halleri, l = cn_A.lyrata)])
  d[, .(call = if (.N > 1) "dis" else if (is.na(h) || is.na(l)) "none" else if (h + l != 4) "dis" else paste0(h, ":", l)),
    by = .(id_h, id_l)]
}
ORDER <- c("4:0", "3:1", "2:2", "1:3", "0:4", "dis", "none")
gene_table <- function(comp_smp, frag_smp) {
  g <- merge(q, pair_calls(comp_smp)[, .(id_hal_same = id_h, id_lyr_same = id_l, complete = call)],
             by = c("id_hal_same", "id_lyr_same"), all.x = TRUE)
  g <- merge(g, pair_calls(frag_smp)[, .(id_hal = id_h, id_lyr = id_l, fragmented = call)],
             by = c("id_hal", "id_lyr"), all.x = TRUE)
  g[is.na(complete), complete := "none"][is.na(fragmented), fragmented := "none"][]
}
stats <- function(g) {
  both <- g[complete != "none" & fragmented != "none"]
  ex <- both[!complete %in% c("2:2", "dis")]; bal <- both[complete == "2:2"]
  data.table(called_complete = g[complete != "none", .N], called_fragmented = g[fragmented != "none", .N],
             called_both = nrow(both),
             same_call = 100 * mean(both$complete == both$fragmented),
             exchanges_complete = nrow(ex),
             exchanges_different = 100 * mean(ex$fragmented != ex$complete),   # 100 - accuracy
             balanced_complete = nrow(bal),
             balanced_different = 100 * mean(bal$fragmented != "2:2"))         # false exchange rate, discordant included
}

per_sample <- list(); conf <- list()
for (type in names(RUNS)) {
  comp_raw  <- read_heal_list(file.path(DATA, RUNS[[type]]$comp, "healr/healr_list"))
  frag_filt <- drop_short(filter_bins(read_heal_list(file.path(DATA, RUNS[[type]]$frag, "healr/healr_list"))), MIN_BINS)
  comp_aln  <- aln_of(filter_bins(comp_raw), "global", COMP_GC[[type]], FALSE, file.path(DATA, GS$comp))
  versions <- list(default  = aln_of(frag_filt, "global", FALSE, FALSE, file.path(DATA, GS$frag)),
                   local    = aln_of(frag_filt, "local",  FALSE, FALSE, file.path(DATA, GS$frag)),
                   local_gc = aln_of(frag_filt, "local",  TRUE,  TRUE,  file.path(DATA, GS$frag)))
  samples <- intersect(names(comp_aln), names(versions$default))
  cat(type, ": ", length(samples), " samples in both runs\n", sep = "")
  for (v in names(versions)) {
    gs <- lapply(samples, function(s) gene_table(comp_aln[[s]], versions[[v]][[s]]))
    per_sample[[paste(type, v)]] <- rbindlist(lapply(seq_along(samples), function(i)
      cbind(data.table(type = type, version = v, sample = samples[i]), stats(gs[[i]]))))
    all_g <- rbindlist(gs)
    conf_v <- dcast(all_g[, .N, by = .(complete = factor(complete, ORDER), fragmented = factor(fragmented, ORDER))],
                    complete ~ fragmented, value.var = "N", fill = 0, drop = FALSE)
    fwrite(conf_v, file.path(OUT_DIR, sprintf("confusion_%s_%s.tsv", type, v)), sep = "\t")
  }
}

ps <- rbindlist(per_sample)
fwrite(ps, file.path(OUT_DIR, "per_sample.tsv"), sep = "\t")
num <- c("same_call", "exchanges_different", "balanced_different")
summ <- ps[, c(list(samples = .N, median_called_both = median(called_both)),
               unlist(lapply(.SD, function(x) list(median = round(median(x), 1), min = round(min(x), 1),
                                                   max = round(max(x), 1))), recursive = FALSE)),
           by = .(type, version), .SDcols = num]
fwrite(summ, file.path(OUT_DIR, "summary.tsv"), sep = "\t")
print(summ)
cat("\nsame_call: % of gene pairs with the same call, among those called with both references\n",
    "exchanges_different: % of complete-reference exchanges called differently (100 - accuracy)\n",
    "balanced_different: % of complete-reference 2:2 gene pairs called differently, discordant included\n", sep = "")
