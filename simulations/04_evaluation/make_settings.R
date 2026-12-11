# Write the grid of healr settings to evaluate, one row per setting.
# Usage: Rscript make_settings.R [out.tsv]
# FALSE in a threshold column means that filter is switched off (as in healr).
# GC correction is never applied (the simulated reads have no GC bias); replace_by_NA and
# the averaging method of get_cn() stay at their defaults (TRUE, "median").

out <- commandArgs(trailingOnly = TRUE)
out <- if (length(out)) out[1] else "settings.tsv"

grid <- expand.grid(
  mappability_threshold = c("FALSE", "0.7", "0.75", "0.8", "0.85", "0.9", "0.95", "1"),
  gc_threshold          = c("FALSE", "0.5", "1", "1.5", "2", "2.5", "3"),
  count_threshold       = c("FALSE", "1", "1.5", "2", "2.5", "3"),
  unknown_threshold     = c("FALSE", "0.25", "1", "5"),
  method                = c("global", "local"),
  stringsAsFactors = FALSE
)
grid <- cbind(setting = sprintf("s%05d", seq_len(nrow(grid))), grid)

# Mark HEAL's default (mappability 0.9, GC 2, count 2, no unknown filter, global)
grid$is_default <- with(grid, mappability_threshold == "0.9" & gc_threshold == "2" &
                          count_threshold == "2" & unknown_threshold == "FALSE" & method == "global")
stopifnot(sum(grid$is_default) == 1)

write.table(grid, out, sep = "\t", quote = FALSE, row.names = FALSE)
cat(nrow(grid), "settings written to", out, "\n")
