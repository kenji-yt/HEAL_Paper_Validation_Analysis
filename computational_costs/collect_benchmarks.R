#!/usr/bin/env Rscript
# Collect Snakemake benchmark files (runtime, memory, CPU time) from every HEAL run.
# Usage (from BMC_simulations, in HEAL's healr conda environment, which has data.table):
#   Rscript eval/collect_benchmarks.R heal_runs eval/benchmarks
# Reads   <runs dir>/<run>/results/benchmarks/<rule>/<file>.tsv
# Writes  <out prefix>_all.tsv          one row per benchmark record
#         <out prefix>_per_rule.tsv     per rule x data type x coverage: n, median and max runtime, memory, CPU time
#         <out prefix>_per_sample.tsv   per sample: summed runtime and CPU time and peak memory of its sample-level steps
#         <out prefix>_per_run.tsv      per run: sample-level and run-level totals and peak memory
# Notes
#   - Runtime is wall-clock seconds (column s); cpu_time is CPU seconds; max_rss is peak resident memory in MB.
#   - A step is sample-level when its file name contains a sample name (D<D>_K..._<cov>x); otherwise run-level
#     (indexing, renaming, mappability, GENESPACE, healr, ...).
#   - Steps rerun for every bin size (binning, GC, mappability, healr) keep only their last benchmark if the file
#     name does not include the bin size; the file modification time is kept so this can be checked.
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
runs_dir <- if (length(args) >= 1) args[1] else "heal_runs"
out      <- if (length(args) >= 2) args[2] else "eval/benchmarks"

files <- Sys.glob(file.path(runs_dir, "*", "results", "benchmarks", "*", "*.tsv"))
if (length(files) == 0) stop("no benchmark files under ", runs_dir)
message(length(files), " benchmark files")

read_one <- function(f) {
  d <- tryCatch(fread(f, fill = TRUE), error = function(e) NULL)
  if (is.null(d) || nrow(d) == 0) return(NULL)
  parts <- strsplit(f, "/", fixed = TRUE)[[1]]
  n <- length(parts)
  keep <- intersect(c("s", "max_rss", "max_vms", "io_in", "io_out", "mean_load", "cpu_time", "threads"), names(d))
  d <- d[, ..keep]
  d[, `:=`(run = parts[n - 4], rule = parts[n - 1], file = sub("\\.tsv$", "", parts[n]),
           mtime = format(file.mtime(f), "%Y-%m-%d %H:%M"), record = seq_len(.N))]
  d
}
all <- rbindlist(lapply(files, read_one), fill = TRUE)

# run design from the run name: D<D>_<DNA|WGBS>_H_<ref>_L_<ref>
all[, D := sub("^(D[0-9]+)_.*", "\\1", run)]
all[, data_type := sub("^D[0-9]+_([A-Z]+)_.*", "\\1", run)]
all[, H_ref := sub(".*_H_([^_]+)_L_.*", "\\1", run)]
all[, L_ref := sub(".*_L_([^_]+)$", "\\1", run)]
all[, references := fifelse(H_ref == L_ref, "equal", "unequal")]

# sample and coverage from the file name, when there is one
all[, sample := fifelse(grepl("D[0-9]+_K[A-Z0-9]+_[0-9]+x", file),
                        sub(".*(D[0-9]+_K[A-Z0-9]+_[0-9]+x).*", "\\1", file), NA_character_)]
all[, coverage := as.integer(sub(".*_([0-9]+)x$", "\\1", sample))]
all[, level := fifelse(is.na(sample), "run", "sample")]

setcolorder(all, c("run", "D", "data_type", "H_ref", "L_ref", "references", "rule", "file", "level",
                   "sample", "coverage", "record", "mtime"))
fwrite(all, paste0(out, "_all.tsv"), sep = "\t")

num <- function(x) if (is.null(x)) NA_real_ else as.numeric(x)

per_rule <- all[, .(n = .N,
                    runtime_median_s = median(num(s), na.rm = TRUE), runtime_max_s = max(num(s), na.rm = TRUE),
                    cpu_median_s = median(num(cpu_time), na.rm = TRUE), cpu_max_s = max(num(cpu_time), na.rm = TRUE),
                    rss_median_mb = median(num(max_rss), na.rm = TRUE), rss_max_mb = max(num(max_rss), na.rm = TRUE)),
                by = .(rule, level, data_type, coverage)][order(level, rule, data_type, coverage)]
fwrite(per_rule, paste0(out, "_per_rule.tsv"), sep = "\t")

per_sample <- all[level == "sample",
                  .(steps = .N, runtime_s = sum(num(s), na.rm = TRUE), cpu_s = sum(num(cpu_time), na.rm = TRUE),
                    peak_rss_mb = max(num(max_rss), na.rm = TRUE)),
                  by = .(run, D, data_type, references, sample, coverage)]
fwrite(per_sample, paste0(out, "_per_sample.tsv"), sep = "\t")

per_run <- all[, .(sample_runtime_s = sum(num(s)[level == "sample"], na.rm = TRUE),
                   sample_cpu_s     = sum(num(cpu_time)[level == "sample"], na.rm = TRUE),
                   run_runtime_s    = sum(num(s)[level == "run"], na.rm = TRUE),
                   run_cpu_s        = sum(num(cpu_time)[level == "run"], na.rm = TRUE),
                   peak_rss_mb      = max(num(max_rss), na.rm = TRUE),
                   n_samples        = uniqueN(sample[!is.na(sample)])),
               by = .(run, D, data_type, references)]
fwrite(per_run, paste0(out, "_per_run.tsv"), sep = "\t")

message("wrote ", out, "_all.tsv (", nrow(all), " records), _per_rule.tsv, _per_sample.tsv, _per_run.tsv")
