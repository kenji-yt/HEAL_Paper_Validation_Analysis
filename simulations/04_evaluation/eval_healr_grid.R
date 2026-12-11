# Score healr settings against the simulated truth, per homoeologous gene.
#
# For one HEAL run and one bin size, reruns healr from the saved raw counts (healr_list) for each
# setting in a range of rows of the settings table, exactly as HEAL does but without GC correction:
#   filter_bins() -> get_cn() -> get_heal_aln()
# and compares the called dosage of every gene of the ancestral annotation with its true dosage.
#
# Usage:
#   Rscript eval_healr_grid.R --run_dir heal_runs/<run> --bin 10000 \
#       --root_bed <ancestral GENESPACE bed> --design_dir karyotypes/design \
#       --settings settings.tsv --first 1 --last 500 --threads 4 --out <file.tsv> \
#       [--manual_scale 0.9,1.5,2,2.6,3]
# --manual_scale (optional): levels for copy numbers 0, 1, 2, ... passed to get_cn(manual_scale = ...)
# for every setting of the task; recorded in the output column manual_scale ("FALSE" if not given).
#
# Output: one row per setting x sample. Columns t<h>_c<x> count genes with true dosage h
# (H copies 0-4, or "mix" for genes spanning a true breakpoint) and outcome x:
#   c0..c4  concordant call (cn_H + cn_L = 4) with x H copies
#   cdis    discordant call (cn_H + cn_L != 4), or rows of one gene that disagree
#   cnone   no call: the gene is not in HEAL's alignment, or a copy number is NA
# The denominator is always every gene of the ancestral annotation.
# Columns t<h>_s<size>_c<x> split the exchanged genes (h = 0, 1, 3, 4) by the length of the true
# constant-dosage segment containing the gene (size classes: see size_breaks below); they add up to
# the t<h>_c<x> columns.

suppressPackageStartupMessages({
  library(healr)
  library(data.table)
})

# ---------- arguments ----------
a <- commandArgs(trailingOnly = TRUE)
arg <- function(name, default = NULL) {
  i <- match(paste0("--", name), a)
  if (is.na(i)) {
    if (is.null(default)) stop("Missing argument --", name)
    return(default)
  }
  a[i + 1]
}
run_dir    <- arg("run_dir")
bin_size   <- arg("bin")
root_bed   <- arg("root_bed")
design_dir <- arg("design_dir")
settings_f <- arg("settings")
first      <- as.integer(arg("first", "1"))
last       <- as.integer(arg("last", "1000000000"))
threads    <- as.integer(arg("threads", "1"))
out_file   <- arg("out")
manual_arg <- arg("manual_scale", "FALSE")
manual_scale <- if (manual_arg == "FALSE") FALSE else as.numeric(strsplit(manual_arg, ",", fixed = TRUE)[[1]])
if (!isFALSE(manual_scale) && (anyNA(manual_scale) || length(manual_scale) < 2)) stop("Invalid --manual_scale: ", manual_arg)

if (file.exists(out_file)) {
  cat("Output exists, nothing to do:", out_file, "\n")
  quit(save = "no", status = 0)
}

as_threshold <- function(x) if (x == "FALSE") FALSE else as.numeric(x)

# ---------- inputs ----------
healr_dir <- file.path(run_dir, "results", paste0("healr_bin", bin_size))
counts <- read_heal_list(file.path(healr_dir, "healr_list"))
genespace_dir <- file.path(run_dir, "results", "genespace", "run_dir")

progs <- names(counts)
pH <- grep("^H", progs, value = TRUE)
pL <- grep("^L", progs, value = TRUE)
if (length(pH) != 1 || length(pL) != 1) stop("Expected one H and one L reference, found: ", paste(progs, collapse = ", "))

samples <- setdiff(colnames(counts[[pH]]$bins), c("chr", "start", "end", "mappability", "gc_content"))
has_unknown <- all(paste0(samples, "_unknown") %in% colnames(counts[[pH]]$bin_info))
n_bins <- sapply(counts, function(p) nrow(p$bins))

# GENESPACE anchors are the same for every setting: parse them once and let
# get_heal_aln() reuse them (it would otherwise reread the GENESPACE files each call).
anchors <- healr:::get_conserved_anchors(genespace_dir)
n_genes_genespace <- uniqueN(anchors[[paste0("id_", grep("^H", names(counts), value = TRUE))]])
utils::assignInNamespace("get_conserved_anchors", function(genespace_dir) data.table::copy(anchors), ns = "healr")

# ---------- truth per gene ----------
# Size classes of true constant-dosage segments (bp), for the exchanged genes
size_breaks <- c(0, 5e4, 1e5, 2.5e5, 5e5, 1e6, 2.5e6, Inf)
size_labels <- c("lt50k", "50k-100k", "100k-250k", "250k-500k", "500k-1M", "1M-2.5M", "gt2.5M")
genes <- fread(root_bed, header = FALSE, select = 1:4, col.names = c("chr", "start", "end", "id"))
genes <- unique(genes, by = "id")
truth_for <- function(K) {
  seg_f <- file.path(design_dir, paste0(K, "_segments.tsv"))
  seg <- fread(seg_f, select = c("chrom", "start", "end", "H_copies"))
  setnames(seg, "chrom", "chr")
  g <- copy(genes)[, `:=`(s = start, e = end - 1L)]   # closed intervals for foverlaps
  seg[, `:=`(s = start, e = end - 1L, seg_size = end - start)]
  setkey(seg, chr, s, e)
  ov <- foverlaps(g[, .(id, chr, s, e)], seg[, .(chr, s, e, H_copies, seg_size)], by.x = c("chr", "s", "e"), nomatch = NULL)
  t <- ov[, .(truth = if (uniqueN(H_copies) == 1) as.character(H_copies[1]) else "mix",
              seg_size = if (.N == 1) as.numeric(seg_size[1]) else NA_real_), by = id]
  t[, size_class := as.character(cut(seg_size, size_breaks, labels = size_labels, right = FALSE))]
  if (nrow(t) < 0.99 * nrow(genes)) stop("Only ", nrow(t), " of ", nrow(genes), " genes matched ", seg_f, ": check chromosome names.")
  t
}
sample_K <- sub("^D[0-9]+_(K[A-Za-z0-9]+)_[0-9]+x$", "\\1", samples)
if (any(sample_K == samples)) stop("Cannot read the karyotype from sample names: ", paste(samples[sample_K == samples], collapse = ", "))
truth <- lapply(setNames(unique(sample_K), unique(sample_K)), truth_for)

truth_levels <- c("0", "1", "2", "3", "4", "mix")
call_levels  <- c("c0", "c1", "c2", "c3", "c4", "cdis", "cnone")
count_cols   <- as.vector(outer(paste0("t", truth_levels), call_levels, paste, sep = "_"))
count_cols   <- count_cols[order(match(sub("_.*", "", count_cols), paste0("t", truth_levels)))]
size_cols    <- as.vector(outer(outer(paste0("t", c("0", "1", "3", "4")), paste0("s", size_labels), paste, sep = "_"),
                                call_levels, paste, sep = "_"))
size_cols    <- sort(size_cols)

score_failed <- function(tr) {   # a setting healr could not run: every gene is a no call
  tab <- tr[, .N, by = truth]
  v <- setNames(integer(length(count_cols)), count_cols)
  v[paste0("t", tab$truth, "_cnone")] <- tab$N
  tz <- tr[truth %in% c("0", "1", "3", "4"), .N, by = .(truth, size_class)]
  w <- setNames(integer(length(size_cols)), size_cols)
  if (nrow(tz) > 0) w[paste0("t", tz$truth, "_s", tz$size_class, "_cnone")] <- tz$N   # K0 has no exchanged genes
  c(as.list(v), as.list(w), n_aln_rows = 0L, n_mispaired = 0L, n_inconsistent = 0L)
}

score_sample <- function(aln_smp, tr) {
  idH <- paste0("id_", pH); idL <- paste0("id_", pL)
  d <- data.table(id = aln_smp[[idH]], id_other = aln_smp[[idL]],
                  cnH = aln_smp[[paste0("cn_", pH)]], cnL = aln_smp[[paste0("cn_", pL)]])
  n_rows <- nrow(d)
  n_mispaired <- d[id != id_other, .N]   # homoeologs share an ID in the simulation
  calls <- d[, .(n_distinct = uniqueN(.SD), cnH = cnH[1], cnL = cnL[1]), by = id, .SDcols = c("cnH", "cnL")]
  calls[, call := fifelse(is.na(cnH) | is.na(cnL), "cnone",
                  fifelse(n_distinct > 1 | cnH + cnL != 4, "cdis",
                          paste0("c", pmin(pmax(cnH, 0), 4))))]
  m <- merge(tr, calls[, .(id, call)], by = "id", all.x = TRUE)
  m[is.na(call), call := "cnone"]
  tab <- m[, .N, by = .(truth, call)]
  v <- setNames(integer(length(count_cols)), count_cols)
  v[paste0("t", tab$truth, "_", tab$call)] <- tab$N
  tz <- m[truth %in% c("0", "1", "3", "4"), .N, by = .(truth, size_class, call)]
  w <- setNames(integer(length(size_cols)), size_cols)
  if (nrow(tz) > 0) w[paste0("t", tz$truth, "_s", tz$size_class, "_", tz$call)] <- tz$N   # K0 has no exchanged genes
  c(as.list(v), as.list(w), n_aln_rows = n_rows, n_mispaired = n_mispaired,
    n_inconsistent = calls[n_distinct > 1, .N])
}

# ---------- settings ----------
settings <- fread(settings_f, colClasses = "character")
last <- min(last, nrow(settings))
settings <- settings[first:last]
if (!has_unknown && any(settings$unknown_threshold != "FALSE")) stop("Unknown-read counts missing in ", healr_dir)
settings[, filter_key := paste(mappability_threshold, gc_threshold, count_threshold, unknown_threshold)]

meta <- data.table(run = basename(normalizePath(run_dir)), bin = as.integer(bin_size),
                   H_ref = pH, L_ref = pL, n_genes = nrow(genes), n_genes_genespace = n_genes_genespace,
                   manual_scale = manual_arg)
# Temporary name keeps the extension, so fwrite still compresses a .gz output
tmp_out <- file.path(dirname(out_file), paste0(".tmp", Sys.getpid(), "_", basename(out_file)))
results <- list()
t0 <- Sys.time()

for (key in unique(settings$filter_key)) {
  st <- settings[filter_key == key]
  filt <- tryCatch({
    invisible(capture.output(
      f <- filter_bins(counts,
                       mappability_threshold = as_threshold(st$mappability_threshold[1]),
                       gc_threshold = as_threshold(st$gc_threshold[1]),
                       count_threshold = as_threshold(st$count_threshold[1]),
                       unknown_threshold = as_threshold(st$unknown_threshold[1]))
    ))
    f
  }, error = function(e) e)
  # Bins left with a count, per sample and reference, as a share of all bins
  kept <- lapply(samples, function(s) sapply(progs, function(p)
    if (inherits(filt, "error")) 0 else sum(!is.na(filt[[p]]$bins[[s]])) / n_bins[[p]]))
  names(kept) <- samples

  for (i in seq_len(nrow(st))) {
    ts <- Sys.time()
    # A setting that leaves too few bins can make healr stop: record it as all genes uncalled
    aln <- if (inherits(filt, "error")) filt else tryCatch({
      invisible(capture.output(suppressMessages({
        cn <- get_cn(filt, n_threads = threads, method = st$method[i], manual_scale = manual_scale)
        al <- get_heal_aln(cn, genespace_dir = genespace_dir, n_threads = threads)
      })))
      al
    }, error = function(e) e)
    failed <- inherits(aln, "error")
    rows <- lapply(samples, function(s) {
      tr <- truth[[sample_K[match(s, samples)]]]
      sc <- if (failed || is.null(aln[[s]])) score_failed(tr) else score_sample(aln[[s]], tr)
      c(list(setting = st$setting[i], sample = s, failed = failed,
             error = if (failed) gsub("[\t\n]", " ", conditionMessage(aln)) else "",
             bins_kept_H = kept[[s]][[pH]], bins_kept_L = kept[[s]][[pL]]), sc)
    })
    res <- cbind(meta, rbindlist(rows))
    res[, seconds := round(as.numeric(difftime(Sys.time(), ts, units = "secs")), 1)]
    results[[length(results) + 1]] <- res
    cat(sprintf("%s %s %s (%.0f s)\n", st$setting[i], st$method[i], if (failed) "FAILED" else "done", res$seconds[1]))
  }
}

fwrite(rbindlist(results), tmp_out, sep = "\t")
file.rename(tmp_out, out_file)
cat("Wrote", out_file, "in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
