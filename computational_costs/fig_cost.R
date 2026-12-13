#!/usr/bin/env Rscript
# Figure: computational cost per sample against coverage, standard DNA and bisulfite.
# Top: median CPU hours per sample, split into alignment, read classification and other steps.
# Bottom: median peak memory of alignment and read classification.
# Usage (from BMC_simulations, in HEAL's healr conda environment):
#   Rscript eval/fig_cost.R <benchmarks_all.tsv from collect_benchmarks.R> <out prefix>
# e.g.
#   Rscript eval/fig_cost.R eval/benchmarks_all.tsv eval/figs/fig_cost
# Only equal-reference runs are used: they all ran with 32 cores, whereas unequal-reference runs had 16,
# and alignment memory depends on the number of threads. Coverages 2, 5, 10 and 20x.
# Writes <out prefix>.svg and <out prefix>_per_step.tsv (median CPU hours, peak memory and wall-clock time per step).
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: fig_cost.R <benchmarks_all.tsv> <out prefix>")
script_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(script_dir, "..", "simulations", "figures", "fig_common.R"))
bench <- args[1]; out <- args[2]
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)

STEPS <- c(align = "Alignment", class = "Read classification", other = "Other (trimming, sorting, quality control)")
a <- fread(bench)[level == "sample" & references == "equal" & coverage %in% c(2, 5, 10, 20)]
a[, step := fcase(rule %in% c("bwa_mem2", "bismark_alignment"), STEPS[["align"]],
                  rule == "read_classification",               STEPS[["class"]],
                  default = STEPS[["other"]])]

# per sample and step: CPU time and wall-clock time summed over the step's jobs, peak memory = maximum
ps  <- a[, .(cpu_h = sum(cpu_time) / 3600, wall_h = sum(s) / 3600, rss_gb = max(max_rss) / 1024),
         by = .(data_type, coverage, run, sample, step)]
med <- ps[, .(samples = .N, cpu_h = median(cpu_h), wall_h = median(wall_h), rss_gb = median(rss_gb)),
          by = .(data_type, coverage, step)]
tot <- ps[, .(cpu_h = sum(cpu_h)), by = .(data_type, coverage, run, sample)][, .(total_cpu_h = median(cpu_h)), by = .(data_type, coverage)]
fwrite(merge(med, tot, by = c("data_type", "coverage"))[order(data_type, coverage, step)], paste0(out, "_per_step.tsv"), sep = "\t")

med[, step  := factor(step, levels = rev(unname(STEPS)))]
med[, protf := factor(data_type, levels = names(PROT_LAB), labels = PROT_LAB)]
med[, covf  := factor(paste0(coverage, "×"), levels = paste0(c(2, 5, 10, 20), "×"))]
SCOL <- setNames(c("#2a78d6", "#eb6834", "#c9c8c3"), unname(STEPS))

th <- theme_sim() + theme(axis.line = element_blank(), panel.border = element_rect(colour = INK2, fill = NA, linewidth = 0.4),
                          panel.spacing = unit(14, "pt"), strip.text = element_text(hjust = 0.5))
p1 <- ggplot(med, aes(covf, cpu_h, fill = step)) +
  geom_col(width = 0.65, colour = "white", linewidth = 0.4) + facet_wrap(~ protf) +
  scale_fill_manual(values = SCOL, name = NULL, breaks = unname(STEPS)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Coverage", y = "CPU hours per sample (median)") + th
p2 <- ggplot(med[step != STEPS[["other"]]], aes(coverage, rss_gb, colour = step, group = step)) +
  geom_line(linewidth = 0.8) + geom_point(size = 2) + facet_wrap(~ protf) +
  scale_colour_manual(values = SCOL, name = NULL, breaks = unname(STEPS[1:2])) +
  scale_x_continuous(breaks = c(2, 5, 10, 20), labels = function(v) paste0(v, "×")) +
  scale_y_continuous(limits = c(0, NA)) +
  labs(x = "Coverage", y = "Peak memory per step (GB, median)") + th

save_stack(list(p1, p2), paste0(out, ".svg"), width = 7.6, heights = c(3.5, 3.5))
print(dcast(med, data_type + coverage ~ step, value.var = "cpu_h"), digits = 2)
print(dcast(med, data_type + coverage ~ step, value.var = "rss_gb"), digits = 2)
print(dcast(med, data_type + coverage ~ step, value.var = "wall_h"), digits = 2)
