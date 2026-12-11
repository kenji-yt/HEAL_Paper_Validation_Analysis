# Standard DNA against bisulfite (WGBS) data of the same A. kamchatica samples: where do HEAL's calls differ,
# what characterises those regions, and does GC correction reduce the differences?
#
# Run from the repository root with healr 1.1.0, after loading the paths:
#   set -a; source config.sh; set +a; Rscript real_data/A.kamchatica/compare_dna_wgbs.R
# Inputs are the chromosome-level HEAL runs in AKAM_DIR; sample matching and settings are in the CONFIG block.
# Checks, in order:
#   1. sample matching between the two data types and coverage of every sample
#   2. anchor-level agreement (one call per anchor), standard DNA as reference: agreement on all anchors, on 2:2 anchors
#      and on exchanged anchors, anchors called in only one data type, confusion table
#   3. the same with GC correction (bisulfite corrected only, and both corrected), and whether it reduces differences
#   4. bin-level: GC content, distance from the median GC content, mappability and share of unknown reads (each data type) of bins where calls differ against bins where they
#      agree, as differences in medians with block-bootstrap intervals (neighbouring bins are not independent)
#   5. whether disagreement follows the coverage of the bisulfite samples
# Outputs in OUT_DIR: coverage.tsv, anchors_<comparison>.tsv (per sample), confusion_<comparison>.tsv,
# bin_features_<comparison>.tsv, gc_effect.tsv, GC correction plots; the main results are also printed.
#
# Coverage: count_heal_data() counts with Rsubread::featureCounts(isPairedEnd = paired_end, allowMultiOverlap = TRUE)
# and the Rsubread defaults countReadPairs = TRUE and countMultiMappingReads = TRUE. For paired-end data a count is
# therefore one read pair (fragment), multi-mapping pairs are counted at every location, and a pair overlapping two bins
# is counted in both. Coverage per subgenome = median count x 2 x read length / bin size.

suppressPackageStartupMessages({ library(healr); library(data.table) })

# ============================== CONFIG ==============================
need <- function(k) { v <- Sys.getenv(k); if (v == "") stop(k, " is not set: run 'set -a; source config.sh; set +a' first"); v }
AKAM      <- need("AKAM_DIR")
DNA_LIST  <- file.path(AKAM, "rs7/HEAL_dna/results/healr/healr_list")
WGBS_LIST <- file.path(AKAM, "rs7/HEAL_wgbs/results_run_1/healr/healr_list")
GENESPACE <- file.path(AKAM, "rs7/HEAL_dna/results/genespace/run_dir")
OUT_DIR   <- file.path(need("OUT_DIR"), "A.kamchatica/dna_vs_wgbs")
THREADS   <- 10
READ_LEN  <- c(DNA = 150, WGBS = 150)   # read length of each data type (after trimming, if trimmed)
PAIRED    <- c(DNA = TRUE, WGBS = TRUE)  # paired-end: a count is a read pair
# Matching samples: a table with columns dna and wgbs. NULL = samples with the same name in both lists.
SAMPLE_MAP <- NULL
# e.g. SAMPLE_MAP <- data.table(dna = c("HM_1_DNA", "HM_2_DNA"), wgbs = c("HM_RS7_G1_1", "HM_RS7_G1_2"))
B_BOOT <- 1000; BLOCK <- 1e6               # block bootstrap: resamples, block size (bp)
# ====================================================================

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
INFO_COLS <- c("chr", "start", "end", "gc_content", "mappability")
samples_of <- function(hl) setdiff(colnames(hl[[1]]$bins), INFO_COLS)

# ---- 1. data, sample matching, coverage ----
dna_raw  <- read_heal_list(DNA_LIST)
wgbs_raw <- read_heal_list(WGBS_LIST)
if (!identical(sort(names(dna_raw)), sort(names(wgbs_raw)))) stop("The two lists have different subgenomes")
PROGS <- names(dna_raw)
if (is.null(SAMPLE_MAP)) SAMPLE_MAP <- data.table(dna = intersect(samples_of(dna_raw), samples_of(wgbs_raw)))[, wgbs := dna]
SAMPLE_MAP <- SAMPLE_MAP[dna %in% samples_of(dna_raw) & wgbs %in% samples_of(wgbs_raw)]
if (nrow(SAMPLE_MAP) == 0) stop("No matching samples. Standard DNA: ", paste(samples_of(dna_raw), collapse = ", "),
                                "\nBisulfite: ", paste(samples_of(wgbs_raw), collapse = ", "), "\nSet SAMPLE_MAP.")
cat("Matched samples:", nrow(SAMPLE_MAP), "\n"); print(SAMPLE_MAP)

coverage <- function(hl, type) {
  bin <- median(hl[[1]]$bins$end - hl[[1]]$bins$start)
  rbindlist(lapply(samples_of(hl), function(s) {
    med <- median(unlist(lapply(hl, function(p) p$bins[[s]])), na.rm = TRUE)   # 2 copies, one subgenome
    data.table(type = type, sample = s, median_count = med,
               coverage_per_subgenome = med * READ_LEN[[type]] * (if (PAIRED[[type]]) 2 else 1) / bin)
  }))
}
cov <- rbind(coverage(dna_raw, "DNA"), coverage(wgbs_raw, "WGBS"))
fwrite(cov, file.path(OUT_DIR, "coverage.tsv"), sep = "\t")
cat("\nCoverage per subgenome (two copies; the median bin over both subgenomes):\n"); print(cov, digits = 3)

# ---- copy numbers and alignments ----
keep_samples <- function(hl, smps) lapply(hl, function(p) {
  p$bins <- as.data.table(p$bins)[, c(intersect(INFO_COLS, colnames(p$bins)), smps), with = FALSE]; p })
dna_filt  <- filter_bins(keep_samples(dna_raw, SAMPLE_MAP$dna))
wgbs_filt <- filter_bins(keep_samples(wgbs_raw, SAMPLE_MAP$wgbs))
dna_gc  <- correct_gc(dna_filt,  n_threads = THREADS, pch = ".", output_dir = file.path(OUT_DIR, "gc_DNA"))
wgbs_gc <- correct_gc(wgbs_filt, n_threads = THREADS, pch = ".", output_dir = file.path(OUT_DIR, "gc_WGBS"))
run <- function(hl) { cn <- get_cn(hl, n_threads = THREADS); list(cn = cn, aln = get_heal_aln(cn, genespace_dir = GENESPACE, n_threads = THREADS)) }
R <- list(dna = run(dna_filt), wgbs = run(wgbs_filt), dna_gc = run(dna_gc), wgbs_gc = run(wgbs_gc))

# ---- 2-3. anchor-level comparison ----
ORDER <- c("4:0", "3:1", "2:2", "1:3", "0:4", "dis", "none")
anchor_calls <- function(aln_smp) {
  a <- as.data.table(aln_smp)
  ids <- paste0("id_", PROGS); cns <- paste0("cn_", PROGS)
  a <- unique(a[, c(ids, cns), with = FALSE])
  a[, call := { v <- unlist(.SD[1, cns, with = FALSE])
                if (.N > 1) "dis" else if (anyNA(v)) "none" else if (sum(v) != 2 * length(PROGS)) "dis" else paste(v, collapse = ":") },
    by = ids]
  unique(a[, c(ids, "call"), with = FALSE])
}
compare_anchors <- function(ref, test, label) {
  ids <- paste0("id_", PROGS)
  per <- rbindlist(lapply(seq_len(nrow(SAMPLE_MAP)), function(i) {
    a <- anchor_calls(ref$aln[[SAMPLE_MAP$dna[i]]]); b <- anchor_calls(test$aln[[SAMPLE_MAP$wgbs[i]]])
    m <- merge(a, b, by = ids, all = TRUE, suffixes = c("_dna", "_wgbs"))
    m[is.na(call_dna), call_dna := "none"][is.na(call_wgbs), call_wgbs := "none"]
    m[, sample := SAMPLE_MAP$dna[i]]
  }))
  both <- per[call_dna != "none" & call_wgbs != "none"]
  s <- both[, .(anchors_called_both = .N,
                different = mean(call_dna != call_wgbs),
                different_on_2_2 = mean(call_wgbs[call_dna == "2:2"] != "2:2"),
                exchanged_dna = sum(!call_dna %in% c("2:2", "dis")),
                agree_on_exchanged = mean(call_wgbs[!call_dna %in% c("2:2", "dis")] == call_dna[!call_dna %in% c("2:2", "dis")])),
            by = sample]
  only <- per[, .(called_dna_only = sum(call_dna != "none" & call_wgbs == "none"),
                  called_wgbs_only = sum(call_dna == "none" & call_wgbs != "none")), by = sample]
  s <- merge(s, only, by = "sample")[, comparison := label]
  conf <- dcast(per[, .N, by = .(dna = factor(call_dna, ORDER), wgbs = factor(call_wgbs, ORDER))],
                dna ~ wgbs, value.var = "N", fill = 0, drop = FALSE)
  fwrite(s, file.path(OUT_DIR, sprintf("anchors_%s.tsv", label)), sep = "\t")
  fwrite(conf, file.path(OUT_DIR, sprintf("confusion_%s.tsv", label)), sep = "\t")
  cat("\n== Anchors:", label, "(rows: standard DNA, columns: bisulfite; all samples) ==\n"); print(conf)
  s
}
anch <- rbind(compare_anchors(R$dna, R$wgbs, "uncorrected"),
              compare_anchors(R$dna, R$wgbs_gc, "wgbs_gc_corrected"),
              compare_anchors(R$dna_gc, R$wgbs_gc, "both_gc_corrected"))
cat("\nAnchor agreement per sample (shares; agree_on_exchanged: standard DNA exchanges called the same in bisulfite):\n")
print(anch, digits = 3)

# effect of GC correction on the share of differing anchors: samples are the independent units
gc_eff <- dcast(anch, sample ~ comparison, value.var = "different")
gc_eff[, `:=`(change_wgbs_corrected = wgbs_gc_corrected - uncorrected, change_both_corrected = both_gc_corrected - uncorrected)]
fwrite(gc_eff, file.path(OUT_DIR, "gc_effect.tsv"), sep = "\t")
cat("\nChange in share of differing anchors with GC correction (negative = fewer differences):\n"); print(gc_eff, digits = 3)
for (col in c("change_wgbs_corrected", "change_both_corrected")) {
  v <- gc_eff[[col]]
  if (length(v) >= 5) { w <- wilcox.test(v, exact = FALSE)
    cat(sprintf("%s: median %.4f, %d of %d samples lower, Wilcoxon signed-rank p = %.3g\n", col, median(v), sum(v < 0), length(v), w$p.value))
  } else cat(col, ": too few samples for a test; median", round(median(v), 4), "\n")
}

# ---- 4. bin-level features of differing bins ----
bin_compare <- function(ref, test, label) {
  rows <- list()
  for (p in PROGS) {
    a <- as.data.table(ref$cn[[p]]$CN); b <- as.data.table(test$cn[[p]]$CN)
    info <- as.data.table(dna_raw[[p]]$bin_info)[, .(chr, start, gc_content, mappability)]   # same references in both lists
    # share of reads EAGLE-RC could not assign to a subgenome, per bin and data type (NA without unknown-read counts)
    unk_share <- function(hl, smp) {
      bi <- as.data.table(hl[[p]]$bin_info); u <- paste0(smp, "_unknown")
      if (!u %in% names(bi)) return(NULL)
      x <- merge(bi[, .(chr, start, unk = get(u))], as.data.table(hl[[p]]$bins)[, .(chr, start, reads = get(smp))], by = c("chr", "start"))
      x[, .(chr, start, share = unk / (unk + reads))]
    }
    for (i in seq_len(nrow(SAMPLE_MAP))) {
      sd_ <- SAMPLE_MAP$dna[i]; sw <- SAMPLE_MAP$wgbs[i]
      m <- merge(a[, .(chr, start, cn_dna = get(sd_))], b[, .(chr, start, cn_wgbs = get(sw))], by = c("chr", "start"))
      m <- merge(m[!is.na(cn_dna) & !is.na(cn_wgbs)], info, by = c("chr", "start"))
      for (tp in c("dna", "wgbs")) {
        u <- if (tp == "dna") unk_share(dna_raw, sd_) else unk_share(wgbs_raw, sw)
        col <- paste0("unknown_share_", tp)
        if (is.null(u)) m[, (col) := NA_real_] else { setnames(u, "share", col); m <- merge(m, u, by = c("chr", "start"), all.x = TRUE) }
      }
      rows[[length(rows) + 1]] <- m[, .(subgenome = p, sample = sd_, chr, start, differs = cn_dna != cn_wgbs,
                                        gc_content, mappability, unknown_share_dna, unknown_share_wgbs)]
    }
  }
  d <- rbindlist(rows)
  d[, block := paste(subgenome, chr, start %/% BLOCK)]
  # distance from the subgenome's median GC content: a GC bias affecting both low- and high-GC bins shows here,
  # not in the median GC content itself
  d[, gc_distance := abs(gc_content - median(gc_content, na.rm = TRUE)), by = subgenome]
  feats <- c("gc_content", "gc_distance", "mappability", "unknown_share_dna", "unknown_share_wgbs")
  stat <- function(x) sapply(feats, function(f) median(x[differs == TRUE][[f]], na.rm = TRUE) - median(x[differs == FALSE][[f]], na.rm = TRUE))
  set.seed(1)
  blocks <- split(seq_len(nrow(d)), d$block)
  boot <- replicate(B_BOOT, stat(d[unlist(blocks[sample.int(length(blocks), replace = TRUE)], use.names = FALSE)]))
  res <- data.table(comparison = label, feature = feats,
                    median_differing = sapply(feats, function(f) median(d[differs == TRUE][[f]], na.rm = TRUE)),
                    median_agreeing = sapply(feats, function(f) median(d[differs == FALSE][[f]], na.rm = TRUE)),
                    difference = stat(d), ci_low = apply(boot, 1, quantile, 0.025, na.rm = TRUE), ci_high = apply(boot, 1, quantile, 0.975, na.rm = TRUE),
                    share_bins_differing = mean(d$differs))
  fwrite(res, file.path(OUT_DIR, sprintf("bin_features_%s.tsv", label)), sep = "\t")
  res
}
bins <- rbind(bin_compare(R$dna, R$wgbs, "uncorrected"), bin_compare(R$dna, R$wgbs_gc, "wgbs_gc_corrected"),
              bin_compare(R$dna_gc, R$wgbs_gc, "both_gc_corrected"))
cat(sprintf("\nBins where calls differ against bins where they agree: difference in medians, 95%% block-bootstrap interval (%g Mb blocks):\n", BLOCK / 1e6))
print(bins, digits = 3)

# ---- 5. disagreement against bisulfite coverage ----
cw <- cov[type == "WGBS", .(sample_wgbs = sample, coverage_wgbs = coverage_per_subgenome)]
x <- merge(anch[comparison == "uncorrected"], SAMPLE_MAP[, .(sample = dna, sample_wgbs = wgbs)], by = "sample")
x <- merge(x, cw, by = "sample_wgbs")
if (nrow(x) >= 5) {
  ct <- cor.test(x$coverage_wgbs, x$different, method = "spearman", exact = FALSE)
  cat(sprintf("\nShare of differing anchors against bisulfite coverage: Spearman rho = %.2f, p = %.3g (n = %d samples)\n", ct$estimate, ct$p.value, nrow(x)))
} else cat("\nToo few samples to relate disagreement to coverage.\n")
cat("\nResults written to", OUT_DIR, "\n")
