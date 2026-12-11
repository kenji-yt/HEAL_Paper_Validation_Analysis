#!/usr/bin/env Rscript
# Builds the HEAL simulation benchmark page: reads the evaluation output, summarises it per run, coverage and bin
# size, and writes index.html (template with the data inlined) and results.tsv (the same numbers as a table).
# Usage (from BMC_simulations, in HEAL's healr conda environment; needs data.table only):
#   Rscript <site>/build/build_site.R <sources.tsv> <site folder>
# sources.tsv (tab separated, header kind, bin, setting, path); kinds:
#   global      filtered results, global normalisation (setting 38), one line per bin size
#   none        unfiltered results (setting 1), one line per bin size; used for the denominators (genes with a
#               synteny anchor = genes called without filtering)
#   local       filtered results, local normalisation (setting 1382), 10 kb
#   local_none  unfiltered results, local normalisation (setting 1345), 10 kb
#   manual      output of run_manual.sh (settings 38 and 1382 with a manual scale), 10 kb; setting column: 38,1382
#   misassignment  K0 10x read-origin counts (run, H and L reads assigned to H, H and L reads assigned to L); gives read misclassification
#   benchmarks     benchmarks_all.tsv from collect_benchmarks.R
#   no_manual      runs whose manual scale did not improve accuracy (path column: comma-separated run names)
#   frag           fragmented references: folder with one subfolder per contig N50 (e.g. N50_20Mb), each holding the
#                  evaluation of one run at settings 38 and 1; setting column: 38,1; the unfragmented run of the main
#                  grid with the same name is the baseline
#   tri            three subgenomes: <out>_summary.tsv from eval_tri.R (rows 1 and 38 are used)
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: build_site.R <sources.tsv> <site folder>")
src <- fread(args[1], colClasses = "character"); site <- args[2]

SIZES <- c("lt50k", "50k-100k", "100k-250k", "250k-500k", "500k-1M", "1M-2.5M", "gt2.5M")
CALLS <- c("c0", "c1", "c2", "c3", "c4", "cdis", "cnone")
EX <- c(0, 1, 3, 4); WRONG2 <- c("c0", "c1", "c3", "c4", "cdis")
LEV <- c(sub = 0, d004 = 4, d009 = 9, d020 = 20, d044 = 44)

read_set <- function(dir, bin, id) {
  files <- Sys.glob(file.path(dir, sprintf("*_bin%s_%s-%s.tsv", bin, id, id)))
  if (length(files) == 0) stop("no files for bin ", bin, " setting ", id, " in ", dir)
  d <- rbindlist(lapply(files, fread), fill = TRUE)
  if (any(d$failed)) stop(sum(d$failed), " failed rows in ", dir, " setting ", id)
  d[, cov := as.integer(sub(".*_([0-9]+)x$", "\\1", sample))]
  message(sprintf("%3d runs, %4d samples: %s (bin %s, setting %s)", length(files), nrow(d), dir, bin, id))
  d[]
}
rs <- function(x, cols) if (length(cols)) rowSums(x[, cols, with = FALSE]) else 0
# per sample: correct, called, all genes, per exchange type and size; 2:2 wrong and all
sample_counts <- function(d) {
  out <- d[, .(run, sample, cov)]
  out[, ex_ok := rs(d, sprintf("t%d_c%d", EX, EX))]
  out[, ex_called := rs(d, sprintf("t%d_%s", rep(EX, each = 6), CALLS[1:6]))]
  out[, ex_all := rs(d, sprintf("t%d_%s", rep(EX, each = 7), CALLS))]
  out[, ex_none := rs(d, sprintf("t%d_cnone", EX))]
  for (g in list(c(1, 3), c(0, 4))) {
    k <- paste(g, collapse = "")
    out[, paste0("ok", k) := rs(d, sprintf("t%d_c%d", g, g))]
    out[, paste0("called", k) := rs(d, sprintf("t%d_%s", rep(g, each = 6), CALLS[1:6]))]
  }
  for (i in seq_along(SIZES)) {
    s <- SIZES[i]
    out[, paste0("sz_ok", i) := rs(d, sprintf("t%d_s%s_c%d", EX, s, EX))]
    out[, paste0("sz_all", i) := rs(d, sprintf("t%d_s%s_%s", rep(EX, each = 7), s, CALLS))]
    out[, paste0("sz_none", i) := rs(d, sprintf("t%d_s%s_cnone", EX, s))]
    out[, paste0("sz_called", i) := get(paste0("sz_all", i)) - get(paste0("sz_none", i))]
  }
  out[, w2 := rs(d, paste0("t2_", WRONG2))]
  out[, all2 := rs(d, paste0("t2_", CALLS))]
  out[, none2 := d$t2_cnone]
  out
}
# sums per run and coverage for one setting, with the unfiltered counts of the same bin size as anchors
summarise <- function(x, none) {
  a <- none[, c("run", "sample", "ex_none", "none2", paste0("sz_none", seq_along(SIZES))), with = FALSE]
  setnames(a, c("run", "sample", "a_ex", "a2", paste0("a_sz", seq_along(SIZES))))
  y <- merge(x, a, by = c("run", "sample"))
  if (nrow(y) != nrow(x)) stop("unfiltered results missing for ", nrow(x) - nrow(y), " samples")
  y[, ex_anch := ex_all - a_ex][, anch2 := all2 - a2]
  for (i in seq_along(SIZES)) y[, paste0("sz_anch", i) := get(paste0("sz_all", i)) - get(paste0("a_sz", i))]
  y[, lapply(.SD, sum), by = .(run, cov), .SDcols = c("ex_ok", "ex_anch", "ex_called", "w2", "anch2", "ok13", "called13", "ok04", "called04",
                                                       paste0("sz_ok", seq_along(SIZES)), paste0("sz_anch", seq_along(SIZES)),
                                                       paste0("sz_called", seq_along(SIZES)))]
}
# percentages from sums, pooled within groups
ratios <- function(d, by) d[, c(list(rec = 100 * sum(ex_ok) / sum(ex_anch), acc = 100 * sum(ex_ok) / sum(ex_called),
                                     wrong = 100 * sum(w2) / sum(anch2),
                                     acc31 = 100 * sum(ok13) / sum(called13), acc40 = 100 * sum(ok04) / sum(called04)),
                                setNames(lapply(seq_along(SIZES), function(i) 100 * sum(get(paste0("sz_ok", i))) / sum(get(paste0("sz_anch", i)))),
                                         paste0("rs", seq_along(SIZES))),
                                setNames(lapply(seq_along(SIZES), function(i) 100 * sum(get(paste0("sz_ok", i))) / sum(get(paste0("sz_called", i)))),
                                         paste0("as", seq_along(SIZES)))), by = by]
SZR <- paste0("rs", seq_along(SIZES)); SZA <- paste0("as", seq_along(SIZES))
METRICS <- c("rec", "acc", "wrong", "acc31", "acc40")

# ---- main grid ----
sets <- list()
for (b in src[kind == "none", bin]) {
  none <- sample_counts(read_set(src[kind == "none" & bin == b, path], b, src[kind == "none" & bin == b, setting]))
  for (k in c("global", "none", "local", "local_none")) {
    s <- src[kind == k & bin == b]
    if (nrow(s) == 0) next
    x <- if (k == "none") none else sample_counts(read_set(s$path, b, s$setting))
    sets[[length(sets) + 1]] <- cbind(kind = k, bin = as.integer(b), summarise(x, none))
  }
}
sums <- rbindlist(sets)
sums[, `:=`(D = as.integer(sub("^D([0-9]+)_.*", "\\1", run)) / 1000, prot = sub("^D[0-9]+_([A-Z]+)_.*", "\\1", run),
           H = sub(".*_H_([^_]+)_L_.*", "\\1", run), L = sub(".*_L_([^_]+)$", "\\1", run))]
res <- ratios(sums, c("kind", "bin", "run", "cov", "D", "prot", "H", "L"))
# pooled over the conditions that work (equal references at distance 0.009 or less, D 0.04 or more)
pool <- ratios(sums[H == L & H %in% c("sub", "d004", "d009") & D >= 0.04], c("kind", "bin", "prot", "cov"))

# ---- read misclassification (K0, 10x) ----
mis <- fread(src[kind == "misassignment", path], header = FALSE, col.names = c("run", "Href_H", "Href_L", "Lref_H", "Lref_L"))
mis[, `:=`(m = 100 * (Href_L + Lref_H) / (Href_H + Href_L + Lref_H + Lref_L),
           mH = 100 * Lref_H / (Href_H + Lref_H), mL = 100 * Href_L / (Href_L + Lref_L))]   # share of each subgenome's reads sent to the other reference

# ---- manual scales ----
no_manual <- if (nrow(src[kind == "no_manual"])) strsplit(src[kind == "no_manual", path], ",", fixed = TRUE)[[1]] else character(0)
mdir <- src[kind == "manual", path]
man <- rbindlist(lapply(strsplit(src[kind == "manual", setting], ",", fixed = TRUE)[[1]], function(id) {
  d <- read_set(mdir, 10000, id)
  cbind(local = id != "38", scale = d$manual_scale, sample_counts(d))
}))
man <- man[, .(acc = 100 * sum(ex_ok) / sum(ex_called)), by = .(run, cov, scale, local)][!run %in% no_manual]

# ---- fragmented references (10x, 10 kb) ----
frag <- NULL
if (nrow(src[kind == "frag"])) {
  ids <- strsplit(src[kind == "frag", setting], ",", fixed = TRUE)[[1]]
  dirs <- Sys.glob(file.path(src[kind == "frag", path], "N50_*"))
  frag <- rbindlist(lapply(dirs, function(dd) {
    none <- sample_counts(read_set(dd, 10000, ids[2]))
    y <- summarise(sample_counts(read_set(dd, 10000, ids[1])), none)[cov == 10]
    n0 <- none[cov == 10 & grepl("_K0_", sample)]
    cbind(level = sub("^N50_", "", basename(dd)), ratios(cbind(g = 1, y), "g")[, .(run = y$run[1], rec, acc, wrong)],
          genes = n0$all2 - n0$none2)
  }))
  base <- res[kind == "global" & bin == 10000 & cov == 10 & run %in% frag$run, .(level = "unfragmented", run, rec, acc, wrong)]
  n0 <- sample_counts(read_set(src[kind == "none" & bin == "10000", path], 10000, src[kind == "none" & bin == "10000", setting]))
  n0 <- n0[cov == 10 & grepl("_K0_", sample) & run %in% frag$run]
  base[, genes := n0$all2 - n0$none2]
  frag <- rbind(base, frag)
  frag[, mb := suppressWarnings(fifelse(level == "unfragmented", Inf, as.numeric(sub("(kb|Mb)$", "", level)) * fifelse(grepl("kb$", level), 1e-3, 1)))]
  setorder(frag, -mb)
}
# ---- three subgenomes (10x, 10 kb) ----
tri <- if (nrow(src[kind == "tri"])) fread(src[kind == "tri", path])[row %in% c(1, 38)] else NULL

# ---- cost (equal references: all ran with 32 cores) ----
a <- fread(src[kind == "benchmarks", path])[level == "sample" & references == "equal" & coverage %in% c(2, 5, 10, 20)]
a[, step := fcase(rule %in% c("bwa_mem2", "bismark_alignment"), "align", rule == "read_classification", "class", default = "other")]
ps <- a[, .(cpu_h = sum(cpu_time) / 3600, rss_gb = max(max_rss) / 1024), by = .(data_type, coverage, run, sample, step)]
cost <- ps[, .(n = .N, cpu_h = median(cpu_h), rss_gb = median(rss_gb)), by = .(data_type, coverage, step)]

# ---- results.tsv ----
w <- dcast(res, run + D + prot + H + L + cov + bin ~ kind, value.var = c(METRICS, SZR, SZA))
w <- merge(w, mis[, .(run, misclassification = m, misclassification_H_reads = mH, misclassification_L_reads = mL)], by = "run", all.x = TRUE)
tab <- copy(w)
for (cl in names(tab)) if (is.numeric(tab[[cl]]) && !cl %in% c("D", "cov", "bin")) set(tab, j = cl, value = round(tab[[cl]], 2))
setnames(tab, names(tab), sub("^as([0-9])_", "accuracy_size\\1_", sub("^rs([0-9])_", "recall_size\\1_", sub("^rec_", "recall_", sub("^wrong_", "wrong_2_2_", names(tab))))))
tab[, `:=`(data_type = fifelse(prot == "WGBS", "bisulfite", "standard DNA"), prot = NULL)]
setcolorder(tab, c("run", "data_type", "D", "H", "L", "cov", "bin"))
setnames(tab, c("H", "L", "cov", "bin"), c("ref_distance_H", "ref_distance_L", "coverage", "bin_size"))
writeLines(c("# HEAL simulation benchmark, one row per run, coverage and bin size. All values in percent.",
             "# Suffixes: _global = filtered, global normalisation; _none = no filtering; _local / _local_none = local normalisation (10 kb only).",
             "# recall = correct / exchanged genes with a synteny anchor; accuracy = correct / called exchanged genes; wrong_2_2 = 2:2 genes called as exchanged or discordant / 2:2 genes with an anchor.",
             "# acc31 / acc40 = accuracy on 3:1 and 1:3 / 4:0 and 0:4 genes. recall_size1-7 / accuracy_size1-7 = recall / accuracy for exchanges <50 kb, 50-100 kb, 100-250 kb, 250-500 kb, 0.5-1 Mb, 1-2.5 Mb, >2.5 Mb.",
             "# misclassification (genome without exchanges, 10x): reads assigned to the other subgenome's reference, among all reads (misclassification) or among the reads of each subgenome (_H_reads, _L_reads)."),
           file.path(site, "results.tsv"))
fwrite(tab[order(data_type, D, ref_distance_H, ref_distance_L, coverage, bin_size)], file.path(site, "results.tsv"), sep = "\t", append = TRUE, col.names = TRUE, na = "")

# ---- compact JSON for the page ----
js <- function(x) {
  if (is.null(x) || (length(x) == 1 && is.atomic(x) && is.na(x))) return("null")
  if (is.list(x)) return(paste0("[", paste(vapply(x, js, ""), collapse = ","), "]"))
  if (is.character(x)) return(if (length(x) == 1) paste0('"', gsub('"', '\\\\"', x), '"') else js(as.list(x)))
  if (is.logical(x)) return(if (length(x) == 1) tolower(x) else js(as.list(x)))
  if (length(x) == 1) return(if (is.na(x)) "null" else format(x, scientific = FALSE, trim = TRUE))
  js(as.list(x))
}
r0 <- function(v) round(v, 0); r2 <- function(v) round(v, 2)
mvec <- function(z, k) { v <- unlist(z[kind == k, ..METRICS]); if (length(v) == 0) NULL else as.list(c(r0(v[1:2]), r2(v[3]), r0(v[4:5]))) }
svec <- function(z, k, cols = SZR) { v <- unlist(z[kind == k, cols, with = FALSE]); if (length(v) == 0) NULL else as.list(r0(v)) }
setkey(mis, run)
rows <- res[, {
  mm <- mis[.BY$run]
  list(j = js(list(fifelse(prot[1] == "WGBS", 1, 0), round(D[1] * 100), LEV[[H[1]]], LEV[[L[1]]], cov[1], bin[1] / 1000,
                   mvec(.SD, "global"), mvec(.SD, "none"), mvec(.SD, "local"), mvec(.SD, "local_none"),
                   svec(.SD, "global"), svec(.SD, "none"), svec(.SD, "local"), svec(.SD, "local_none"),
                   if (is.na(mm$m)) NULL else as.list(round(c(mm$m, mm$mH, mm$mL), 1)),
                   svec(.SD, "global", SZA), svec(.SD, "none", SZA), svec(.SD, "local", SZA), svec(.SD, "local_none", SZA))))
}, by = .(run, cov, bin), .SDcols = c("kind", "prot", "D", "H", "L", "cov", "bin", METRICS, SZR, SZA)]
manj <- man[, js(list(run, cov, r0(acc), scale, as.integer(local))), by = seq_len(nrow(man))]$V1
costj <- cost[, js(list(fifelse(data_type == "WGBS", 1, 0), coverage, step, round(cpu_h, 2), round(rss_gb, 1), n)), by = seq_len(nrow(cost))]$V1
poolj <- pool[kind %in% c("global", "none"), js(c(list(fifelse(prot == "WGBS", 1, 0), cov, bin / 1000, kind), as.list(r2(unlist(.SD))))),
               by = seq_len(nrow(pool[kind %in% c("global", "none")])), .SDcols = c(METRICS, SZR, SZA)]$V1
fragj <- if (is.null(frag)) "" else frag[, js(list(level, r2(rec), r2(acc), r2(wrong), genes)), by = seq_len(nrow(frag))]$V1
trij <- if (is.null(tri)) "" else tri[, js(list(row, state, r2(recall), r2(accuracy), if (is.na(wrong_balanced)) NULL else r2(wrong_balanced))), by = seq_len(nrow(tri))]$V1
data_json <- sprintf('{"r":[%s],\n"m":[%s],\n"cost":[%s],\n"pool":[%s],\n"frag":[%s],\n"tri":[%s]}', paste(rows$j, collapse = ",\n"), paste(manj, collapse = ","),
                     paste(costj, collapse = ","), paste(poolj, collapse = ","), paste(fragj, collapse = ","), paste(trij, collapse = ","))

tpl <- paste(readLines(file.path(site, "build", "template.html"), warn = FALSE), collapse = "\n")
parts <- strsplit(tpl, "__DATA__", fixed = TRUE)[[1]]
if (length(parts) != 2) stop("template must contain __DATA__ exactly once")
writeLines(paste0(parts[1], data_json, parts[2]), file.path(site, "index.html"))
message(sprintf("wrote %s (%d rows, %d manual, %.0f KB) and results.tsv",
                file.path(site, "index.html"), nrow(rows), nrow(man), file.size(file.path(site, "index.html")) / 1024))
