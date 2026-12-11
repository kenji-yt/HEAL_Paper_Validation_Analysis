# Shared functions for the simulation figures. Sourced by the fig_*.R scripts.
# Needs data.table and ggplot2 (both in HEAL's healr environment); svglite for editable SVG text.
suppressPackageStartupMessages({library(data.table); library(ggplot2)})

SIZES  <- c("lt50k", "50k-100k", "100k-250k", "250k-500k", "500k-1M", "1M-2.5M", "gt2.5M")
SLAB   <- c("<50 kb", "50-100 kb", "100-250 kb", "250-500 kb", "0.5-1 Mb", "1-2.5 Mb", ">2.5 Mb")
CALLS  <- c("c0", "c1", "c2", "c3", "c4", "cdis", "cnone")
WRONG2 <- c("c0", "c1", "c3", "c4", "cdis")          # wrong calls for a 2:2 gene (discordant = wrong)
PROT_LAB <- c(DNA = "Standard DNA", WGBS = "Bisulfite")
INK <- "#0b0b0b"; INK2 <- "#52514e"; GRID <- "#e4e3df"

# Read the evaluation output of one setting at one bin size.
# dir: folder with <run>_bin<bin>_<first>-<last>.tsv; id: setting number (e.g. 38 for s00038)
read_results <- function(dir, bin, id) {
  files <- Sys.glob(file.path(dir, sprintf("*_bin%d_%d-%d.tsv", bin, id, id)))
  if (length(files) == 0) stop("no files for bin ", bin, " setting ", id, " in ", dir)
  d <- rbindlist(lapply(files, fread), fill = TRUE)
  if (any(d$failed)) warning(sum(d$failed), " failed rows in ", dir)
  d[, D := as.integer(sub("^D([0-9]+)_.*", "\\1", run)) / 1000]
  d[, prot := sub("^D[0-9]+_([A-Z]+)_.*", "\\1", run)]
  d[, H := sub(".*_H_([^_]+)_L_.*", "\\1", run)]
  d[, L := sub(".*_L_([^_]+)$", "\\1", run)]
  d[, cov := as.integer(sub(".*_([0-9]+)x$", "\\1", sample))]
  d[, K0 := grepl("_K0_", sample)]
  message(length(files), " runs, ", nrow(d), " samples from ", dir, " (bin ", bin, ", setting ", id, ")")
  d[]
}

# Conditions that work: equal references at reference distance 0.009 or less, D 0.04 or more
good_conditions <- function(d) d[H == L & H %in% c("sub", "d004", "d009") & D >= 0.04]

colsum <- function(d, cols) sum(vapply(cols, function(cl) sum(d[[cl]]), numeric(1)))

# Exchange recall by exchange size: genes in exchanges (KM1-KM5), correct / all, per data type and coverage
recall_by_size <- function(d, by = c("prot", "cov")) {
  d[K0 == FALSE, {
    out <- lapply(SIZES, function(s) {
      n <- colsum(.SD, as.vector(outer(c(0, 1, 3, 4), CALLS, function(h, k) sprintf("t%d_s%s_%s", h, s, k))))
      k <- colsum(.SD, sprintf("t%d_s%s_c%d", c(0, 1, 3, 4), s, c(0, 1, 3, 4)))
      data.table(size = s, n = n, correct = k, recall = k / n)
    })
    rbindlist(out)
  }, by = by]
}

# Exchange recall over all sizes
recall_all <- function(d, by = c("prot", "cov")) {
  d[K0 == FALSE, {
    n <- colsum(.SD, as.vector(outer(c(0, 1, 3, 4), CALLS, function(h, k) sprintf("t%d_%s", h, k))))
    k <- colsum(.SD, sprintf("t%d_c%d", c(0, 1, 3, 4), c(0, 1, 3, 4)))
    .(n = n, correct = k, recall = k / n)
  }, by = by]
}

# False exchange rate: wrong calls (exchange or discordant) among ALL 2:2 genes, all karyotypes;
# plus the median, minimum and maximum number of wrong genes per genome without exchanges (K0)
false_rate <- function(d, by = c("prot", "cov")) {
  d[, {
    n <- colsum(.SD, paste0("t2_", CALLS)); w <- colsum(.SD, paste0("t2_", WRONG2))
    k0 <- .SD[K0 == TRUE, Reduce(`+`, lapply(paste0("t2_", WRONG2), function(cl) get(cl)))]
    .(n = n, wrong = w, false_rate = w / n,
      k0_wrong_median = as.numeric(median(k0)), k0_wrong_min = min(k0), k0_wrong_max = max(k0), n_runs = uniqueN(run))
  }, by = by]
}

theme_sim <- function() {
  theme_minimal(base_size = 9) +
    theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          panel.grid.major.y = element_line(colour = GRID, linewidth = 0.4),
          axis.line = element_line(colour = INK2, linewidth = 0.4), axis.ticks = element_line(colour = INK2, linewidth = 0.4),
          axis.text = element_text(colour = INK2), axis.title = element_text(colour = INK),
          strip.text = element_text(face = "bold", hjust = 0, size = 10, colour = INK),
          legend.position = "bottom", legend.title = element_blank())
}

# Write plots stacked vertically into one SVG (editable text with svglite; falls back to base svg)
save_stack <- function(plots, file, width, heights) {
  if (requireNamespace("svglite", quietly = TRUE)) {
    svglite::svglite(file, width = width, height = sum(heights), fix_text_size = FALSE)
  } else {
    warning("svglite not installed: text in the SVG will not be editable"); grDevices::svg(file, width = width, height = sum(heights))
  }
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(length(plots), 1, heights = grid::unit(heights, "in"))))
  for (i in seq_along(plots)) print(plots[[i]], vp = grid::viewport(layout.pos.row = i, layout.pos.col = 1))
  invisible(grDevices::dev.off())
  message("wrote ", file)
}
