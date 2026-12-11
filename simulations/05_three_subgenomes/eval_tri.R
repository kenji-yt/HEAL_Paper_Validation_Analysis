# Score healr against the simulated truth for the three-subgenome test (or any number of subgenomes).
#
# Adapted from eval_healr_grid.R. For one HEAL run and one bin size, reruns healr from the saved raw
# counts (healr_list) for a few rows of the settings table, as HEAL does but without GC correction:
#   filter_bins() -> get_cn() -> get_heal_aln()
# and compares the called copy numbers of every gene of the ancestral annotation with its true state.
#
# States are written as copies per subgenome in the order of --subgenomes, e.g. 3:1:2 (H:L:C);
# 2:2:2 is balanced. Each exchange type has its own state (e.g. 3:1:2 = one L copy replaced by H,
# 4:2:0 = both C copies replaced by H), so the state identifies the exchange type.
#
# Usage (from BMC_simulations, in the healr environment):
#   Rscript tri/eval_tri.R --run_dir heal_runs_tri/D100x150_DNA_H_d009_L_d009_C_d009 --bin 10000 \
#       --root_bed eval/root.bed --design_dir karyotypes_tri/design --settings eval/settings.tsv \
#       --rows 1,38,1382 --subgenomes H,L,C --threads 4 --out eval/results_tri/tri_bin10000
# --rows are row numbers of the settings table (1 = no filtering, 38 = default filtering, global,
# 1382 = default filtering, local). Row 1 is needed for recall: genes called without filtering are the
# genes with a synteny anchor.
#
# Outputs:
#   <out>_counts.tsv   setting, sample, truth state, size class of the true segment, call, number of genes
#                      call: a state (concordant: copies add up to 2 x number of subgenomes),
#                      "dis" (discordant, or rows of one gene that disagree), "none" (no call)
#   <out>_summary.tsv  per setting, pooled over samples: recall, accuracy, wrong calls on balanced genes,
#                      for all exchanged genes and per exchange state

suppressPackageStartupMessages({
  library(healr)
  library(data.table)
})

a <- commandArgs(trailingOnly = TRUE)
arg <- function(name, default = NULL) {
  i <- match(paste0("--", name), a)
  if (is.na(i)) { if (is.null(default)) stop("Missing argument --", name); return(default) }
  a[i + 1]
}
run_dir    <- arg("run_dir")
bin_size   <- arg("bin")
root_bed   <- arg("root_bed")
design_dir <- arg("design_dir")
settings_f <- arg("settings")
rows_use   <- as.integer(strsplit(arg("rows", "1,38,1382"), ",")[[1]])
subs       <- strsplit(arg("subgenomes", "H,L,C"), ",")[[1]]
threads    <- as.integer(arg("threads", "1"))
out        <- arg("out")
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
as_threshold <- function(x) if (x == "FALSE") FALSE else as.numeric(x)

# ---------- inputs ----------
healr_dir <- file.path(run_dir, "results", paste0("healr_bin", bin_size))
counts <- read_heal_list(file.path(healr_dir, "healr_list"))
genespace_dir <- file.path(run_dir, "results", "genespace", "run_dir")
progs <- sapply(subs, function(s) { p <- grep(paste0("^", s, "_"), names(counts), value = TRUE)
  if (length(p) != 1) stop("Expected one reference for subgenome ", s, ", found: ", paste(names(counts), collapse = ", ")); p })
total <- 2L * length(subs)
balanced <- paste(rep(2L, length(subs)), collapse = ":")
samples <- setdiff(colnames(counts[[progs[1]]]$bins), c("chr", "start", "end", "mappability", "gc_content"))
cat("References:", paste(progs, collapse = ", "), "| samples:", paste(samples, collapse = ", "), "\n")

anchors <- healr:::get_conserved_anchors(genespace_dir)
cat("Genes with a conserved anchor in all references:", uniqueN(anchors[[paste0("id_", progs[1])]]), "\n")
utils::assignInNamespace("get_conserved_anchors", function(genespace_dir) data.table::copy(anchors), ns = "healr")

# ---------- truth per gene ----------
size_breaks <- c(0, 5e4, 1e5, 2.5e5, 5e5, 1e6, 2.5e6, Inf)
size_labels <- c("lt50k", "50k-100k", "100k-250k", "250k-500k", "500k-1M", "1M-2.5M", "gt2.5M")
genes <- unique(fread(root_bed, header = FALSE, select = 1:4, col.names = c("chr", "start", "end", "id")), by = "id")
truth_for <- function(K) {
  seg <- fread(file.path(design_dir, paste0(K, "_segments.tsv")), select = c("chrom", "start", "end", "state"))
  setnames(seg, "chrom", "chr")
  g <- copy(genes)[, `:=`(s = start, e = end - 1L)]
  seg[, `:=`(s = start, e = end - 1L, seg_size = end - start)]
  setkey(seg, chr, s, e)
  ov <- foverlaps(g[, .(id, chr, s, e)], seg[, .(chr, s, e, state, seg_size)], by.x = c("chr", "s", "e"), nomatch = NULL)
  t <- ov[, .(truth = if (uniqueN(state) == 1) state[1] else "mix",
              seg_size = if (.N == 1) as.numeric(seg_size[1]) else NA_real_), by = id]
  t[, size_class := as.character(cut(seg_size, size_breaks, labels = size_labels, right = FALSE))]
  if (nrow(t) < 0.99 * nrow(genes)) stop("Only ", nrow(t), " of ", nrow(genes), " genes matched ", K, ": check chromosome names.")
  t
}
sample_K <- sub("^D[0-9x]+_(K[A-Za-z0-9]+)_[0-9]+x$", "\\1", samples)
if (any(sample_K == samples)) stop("Cannot read the karyotype from sample names: ", paste(samples, collapse = ", "))
truth <- lapply(setNames(unique(sample_K), unique(sample_K)), truth_for)

score_sample <- function(aln_smp, tr) {
  ids <- as.data.table(lapply(progs, function(p) aln_smp[[paste0("id_", p)]]))
  cns <- as.data.table(lapply(progs, function(p) aln_smp[[paste0("cn_", p)]]))
  setnames(cns, subs)
  d <- cbind(id = ids[[1]], cns)
  calls <- d[, c(list(n_distinct = uniqueN(.SD)), lapply(.SD, `[`, 1)), by = id, .SDcols = subs]
  calls[, na := Reduce(`|`, lapply(.SD, is.na)), .SDcols = subs]
  calls[, sum_cn := Reduce(`+`, .SD), .SDcols = subs]
  calls[, call := fifelse(na, "none", fifelse(n_distinct > 1 | sum_cn != total, "dis",
                                              do.call(paste, c(.SD, sep = ":")))), .SDcols = subs]
  m <- merge(tr, calls[, .(id, call)], by = "id", all.x = TRUE)
  m[is.na(call), call := "none"]
  list(table = m[, .N, by = .(truth, size_class, call)], mispaired = sum(ids[[1]] != Reduce(pmax, ids), na.rm = TRUE))
}

# ---------- settings ----------
settings <- fread(settings_f, colClasses = "character")[rows_use]
res <- list()
for (i in seq_len(nrow(settings))) {
  st <- settings[i]
  invisible(capture.output(suppressMessages({
    f  <- filter_bins(counts, mappability_threshold = as_threshold(st$mappability_threshold),
                      gc_threshold = as_threshold(st$gc_threshold), count_threshold = as_threshold(st$count_threshold),
                      unknown_threshold = as_threshold(st$unknown_threshold))
    cn <- get_cn(f, n_threads = threads, method = st$method)
    al <- get_heal_aln(cn, genespace_dir = genespace_dir, n_threads = threads)
  })))
  for (s in samples) {
    sc <- score_sample(al[[s]], truth[[sample_K[match(s, samples)]]])
    if (sc$mispaired > 0) warning(s, ": ", sc$mispaired, " alignment rows pair genes with different IDs")
    res[[length(res) + 1]] <- cbind(setting = st$setting, row = rows_use[i], method = st$method, sample = s, sc$table)
  }
  cat(sprintf("row %d (%s, %s): done\n", rows_use[i], st$setting, st$method))
}
cnt <- rbindlist(res)
fwrite(cnt, paste0(out, "_counts.tsv"), sep = "\t")

# ---------- summary ----------
# anchored genes = genes called (concordant or discordant) without filtering (row 1), per sample
if (1L %in% rows_use) {
  anch <- cnt[row == 1L & call != "none", .(anchored = sum(N)), by = .(sample, truth, size_class)]
} else {
  warning("Row 1 (no filtering) not evaluated: recall and wrong calls use all genes as denominator")
  anch <- cnt[row == rows_use[1], .(anchored = sum(N)), by = .(sample, truth, size_class)]
}
summ_one <- function(x, a) {
  ex <- x[!truth %in% c(balanced, "mix")]; ax <- a[!truth %in% c(balanced, "mix")]
  data.table(exchanged_anchored = sum(ax$anchored), exchanged_called = ex[call != "none", sum(N)],
             correct = ex[call == truth, sum(N)],
             recall = 100 * ex[call == truth, sum(N)] / sum(ax$anchored),
             accuracy = 100 * ex[call == truth, sum(N)] / ex[call != "none", sum(N)],
             balanced_anchored = a[truth == balanced, sum(anchored)],
             wrong_balanced = 100 * x[truth == balanced & !call %in% c(balanced, "none"), sum(N)] / a[truth == balanced, sum(anchored)])
}
summary <- rbindlist(lapply(unique(cnt$row), function(r) {
  x <- cnt[row == r]
  all <- cbind(state = "all exchanged", summ_one(x, anch))
  per <- rbindlist(lapply(sort(setdiff(unique(x$truth), c(balanced, "mix"))), function(tr) {
    xs <- x[truth == tr]; an <- anch[truth == tr]
    data.table(state = tr, exchanged_anchored = sum(an$anchored), exchanged_called = xs[call != "none", sum(N)],
               correct = xs[call == truth, sum(N)], recall = 100 * xs[call == truth, sum(N)] / sum(an$anchored),
               accuracy = 100 * xs[call == truth, sum(N)] / xs[call != "none", sum(N)],
               balanced_anchored = NA_integer_, wrong_balanced = NA_real_)
  }))
  cbind(row = r, setting = x$setting[1], method = x$method[1], rbind(all, per))
}))
fwrite(summary, paste0(out, "_summary.tsv"), sep = "\t")
print(summary[state == "all exchanged"], digits = 3)
cat("\nAccuracy per exchange state (", paste(subs, collapse = ":"), "):\n", sep = "")
print(dcast(summary[state != "all exchanged"], state ~ paste0("row", row), value.var = "accuracy"), digits = 3)
cat("Wrote", paste0(out, "_counts.tsv"), "and", paste0(out, "_summary.tsv"), "\n")
