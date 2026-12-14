# HEAL: validation analyses

Code behind the analyses in *HEAL: A Workflow Tool for Homoeologous Exchange Analysis* (BMC Genomics, second revision):
the simulation study, the analyses of real data, and the figures.

- HEAL (workflow): https://github.com/kenji-yt/HEAL, version used: **v1.1.3**
- healr (R package for analysis and curation): https://github.com/kenji-yt/healr, version used: **1.1.0**

Each HEAL run used here has its reproducibility report in `reproducibility_reports/`, which records the software
versions and settings of that run.

## Interactive results page

**https://kenji-yt.github.io/HEAL_Paper_Validation_Analysis/interactive_page/**

The simulation study covers many combinations of subgenome divergence, reference divergence, coverage, bin size,
data type, filtering, reference contiguity and number of subgenomes. The interactive page shows HEAL's performance for every one of them:
choose the conditions closest to your system to see the accuracy, recall and false exchange rate (wrong calls on
2:2 genes) to expect.
The page is a single self-contained file, `interactive_page/index.html`.

## Layout

```
interactive_page/          interactive page of all simulation results (index.html) and the script that builds it
config.sh                  paths used by all scripts: edit before running
environment/               conda environments used for the simulations
simulations/
  01_genomes/              simulated subgenomes, references, karyotypes with exchanges, methylomes
  02_reads/                standard DNA and bisulfite reads (Mason)
  03_heal_runs/            HEAL run set-up: equal/unequal references, fragmented references, --isc test
  04_evaluation/           healr settings grid, scoring against the simulated truth, manual curation
  05_three_subgenomes/     allohexaploid simulation and its evaluation
  figures/                 Figure 2, Supplementary Figures 9, 11, 14-16
real_data/
  A.kamchatica/            downloads, HEAL runs, divergence of the references, comparisons, figures,
                           Supplementary Note 4 example dataset (example_dataset/)
  A.suecica/               downloads, mappability of the references, HEAL run, analysis and figures
  wheat/                   downloads, HEAL run, analysis and figures
  references/              download and preparation of the A. suecica and wheat progenitor assemblies
computational_costs/       resource use of HEAL (Supplementary Figure 21)
reproducibility_reports/   HEAL reproducibility report of every real-data run
data/                      simulation evaluation tables; healr lists and GENESPACE outputs: Supplementary Note 4
                           example dataset (A. kamchatica), A. suecica, wheat
```

## Setup

1. Edit the paths in `config.sh`.
2. Before running any script, from the repository root:
   ```bash
   set -a; source config.sh; set +a
   ```
   `set -a` exports the paths, so the R scripts read the same values.
3. R scripts run in an environment with healr 1.1.0 (`HEALR_ENV` in `config.sh`; HEAL creates one for its healr step).
   The simulation environments are created by `environment/make_envs.sh`.

**Simulation scripts** were run from the simulation folder (`SIM_DIR`), with the pipeline scripts at its top level
and the evaluation and figure scripts in `SIM_DIR/eval/`. Several of them refer to each other by these relative
paths (for example `run_eval_grid.sh` calls `eval/eval_healr_grid.R`). To rerun them, place them there:
```bash
mkdir -p "$SIM_DIR/eval"
mkdir -p "$SIM_DIR/tri"
cp simulations/0[1-3]_*/* "$SIM_DIR/"
cp simulations/04_evaluation/* simulations/figures/* computational_costs/* "$SIM_DIR/eval/"
cp simulations/05_three_subgenomes/* "$SIM_DIR/tri/"
```
The three-subgenome scripts run from `SIM_DIR/tri/`, with the shared helpers of `01_genomes/` copied there too.
Exceptions, run from the repository root like the real-data scripts: `simulations/figures/fig_examples.R` and the
three summary scripts `simulations/04_evaluation/misclassification_vs_accuracy.R`, `local_vs_global.R` and
`isc_comparison.R`.

## Simulations (Supplementary Note 6)

Steps, in order (run from `SIM_DIR`; each script's header gives its usage):

| Step | Scripts |
|---|---|
| Root genome: split and filter the A. halleri assembly | `01_genomes/split_filter.py`, `genome_stats.py` |
| Subgenome trees and sequence evolution (AliSim, HKY, κ = 3.2) | `01_genomes/make_trees.py`, `run_alisim_grid.sh`, `check_sim.py` |
| Simulated genomes and annotations | `01_genomes/restore_repeats.py`, `concat_genomes.py`, `lift_gff.py` |
| Karyotypes with exchanges; methylomes for bisulfite reads | `01_genomes/make_karyotypes.py`, `make_methylomes.py` |
| Reads | `02_reads/make_reads.sh` (array over `simulate_sample.sh`) |
| HEAL runs; the ancestral peptide sequences are swapped into each run's GENESPACE input before GENESPACE runs, so the synteny step is the same in every run (read classification is unaffected) | `03_heal_runs/make_heal_runs.py`, `run_heal_grid.sh`, `swap_peptides.py` |
| Fragmented references (N50 20 Mb, 10 Mb, 500 kb) | `03_heal_runs/setup_fragmented_runs.sh`, `fragment_reference.py` |
| HEAL without `--isc` (soft clipping test) | `03_heal_runs/run_heal_noisc.sh`, `isc_test.sh`, `setup_arm.sh`, `run_heal_arm.sh` |
| healr settings grid and scoring | `04_evaluation/make_settings.R`, `make_eval_tasks.sh`, `run_eval_grid.sh`, `eval_healr_grid.R`, `summarize_eval.R` |
| Read misclassification | `04_evaluation/count_misclassification.sh` |
| Manual scales: chosen by eye (`manual_curation.R`), then scored | `04_evaluation/manual_scales.tsv`, `run_manual.sh` |
| Three subgenomes | `05_three_subgenomes/*` |

Random seeds: every random step uses a fixed seed, so the simulated data and the evaluation can be regenerated
exactly: AliSim (`-seed`, 1000 + task), karyotypes (`--seed 1`), methylomes (`--seed 1`), Mason (per sample and
chromosome), coverage subsampling (`seqtk sample -s`), reference fragmentation (`--seed` 1-6), and DNAcopy's
segmentation in healr (`get_cn(seed = 1)`, the default).

**Interactive page:** `interactive_page/build/build_site.R` reads the evaluation tables listed in
`interactive_page/build/sources.tsv` (paths relative to `SIM_DIR`) and writes `index.html` and `results.tsv` with
the data inlined. From `SIM_DIR`:
```bash
Rscript <repository>/interactive_page/build/build_site.R <repository>/interactive_page/build/sources.tsv <repository>/interactive_page
```

**Without rerunning the simulations:** `data/simulations/eval/` holds the evaluation tables of all simulated runs
(the healr results per run and setting, the misclassification counts, the benchmark tables and `settings.tsv`).
With `SIM_DIR=$PWD/data/simulations` in `config.sh`, the three summary scripts in `simulations/04_evaluation/` run
from these tables. The figure commands below run from `data/simulations/`, calling the scripts in place, for example:
```bash
cd data/simulations
Rscript ../../simulations/figures/fig_divergence.R eval/figs/fig_divergence eval/results_countoff/bin10000 eval/results/bin10000
Rscript ../../computational_costs/fig_cost.R eval/benchmarks_all.tsv eval/figs/fig_cost
```

## Real data (Supplementary Note 7)

All real-data scripts run from the repository root, after loading `config.sh`.

**References** of the A. suecica and wheat runs: `real_data/references/prepare_references.sh` downloads the four
progenitor assemblies from NCBI and keeps only the nuclear chromosomes, renamed `chromosome1`, `chromosome2`, ...
in both the FASTA and the GFF. Its header lists the accessions and the md5 checksums of the files used in the HEAL
runs, which the script reproduces.

**A. kamchatica** (12 synthetic allopolyploids, RS7; standard DNA and bisulfite):

| Analysis | Scripts |
|---|---|
| Reads | `real_data/A.kamchatica/download_rs7.slurm` |
| HEAL runs, chromosome-level and scaffold-level references | `real_data/A.kamchatica/heal_runs/*.slurm` |
| Divergence between assemblies (D, d) | `real_data/A.kamchatica/divergence/divergence.sh` (calls in its header) |
| Standard DNA against bisulfite; GC correction | `real_data/A.kamchatica/compare_dna_wgbs.R` |
| Scaffold-level against chromosome-level references | `sbatch real_data/A.kamchatica/compare_frag_complete_rs7.slurm` |

With the scaffold-level references, HEAL's healr step was run with `heal_runs/healr_analysis_scaffold.R`: HEAL's
own `healr_analysis.R` with the genome-wide plots (`plot_all_bins`, `plot_riparian`) commented out, as they fail with
thousands of scaffolds. In the comparison, scaffolds shorter than 5 bins (50 kb) are removed before copy numbers are
called.

**A. suecica** (NAT_X_SYN_004, 042, 044, 051 and 054 from PRJNA1103975, Nibau et al. 2024; standard DNA, 100 kb bins):

| Analysis | Scripts |
|---|---|
| Reads | `real_data/A.suecica/download_samples.sh` (from the European Nucleotide Archive; also writes the run table `runs.tsv`), then `download_sra.sh runs.tsv` (from NCBI with the SRA toolkit, for runs not available as FASTQ files) |
| HEAL run | `real_data/A.suecica/heal_runs/suecica.slurm` (report in `reproducibility_reports/A.suecica/`) |
| Mappability of the two references | `real_data/A.suecica/compare_mappability.sh` (call in its header) |
| Filtering, GC correction, copy numbers, figures | `real_data/A.suecica/A.suecica_validation.R` (reads `data/A.suecica/healr_list/`) |

**Tetraploid wheat** (synthetic AADD samples H, I and J from PRJNA608801, Zhang et al. 2020; standard DNA, 300 kb bins):

| Analysis | Scripts |
|---|---|
| Reads | `real_data/wheat/reads_download.slurm` |
| HEAL run | `real_data/wheat/heal_runs/wheat.slurm` (report in `reproducibility_reports/Wheat/`) |
| Filtering, copy numbers with a manual scale, figures | `real_data/wheat/Tetraploid_Wheat_validation.R` (reads `data/Wheat/`) |

GENESPACE's `syntenicRegion_coordinates.csv` (`data/Wheat/syntenicRegions/`) uses the reference chromosome names
(chromosome1-7); the wheat script renames them to homoeologous groups (Group 1-7) in a temporary copy, as it does
for the copy numbers and the alignment.

The A. suecica and wheat scripts write their figures to the repository root.

## Supplementary Note 4 example dataset

`data/A.kamchatica_example/` holds healr lists at 1 kb, 10 kb and 500 kb bins for one synthetic A. kamchatica
allotetraploid (LL_RS7_G1_3, standard DNA, run DRR893466), restricted to chromosome 1: the reads were those aligned
to chromosome 1 of either parental assembly (`real_data/A.kamchatica/example_dataset/make_example_reads.sh`), and
HEAL was run on them with the chromosome 1 sequences as references (`real_data/A.kamchatica/example_dataset/run_heal.slurm`;
reports in `reproducibility_reports/A.kamchatica_example/`). It is small enough to explore healr without running HEAL:

```bash
Rscript real_data/A.kamchatica/example_dataset/supp_note_4_figures.R
```

reproduces Supplementary Figures 5-8 and needs only healr 1.1.0 (no `config.sh`).

## Figures and numbers

Figure numbers follow the second revision of the manuscript.

| Manuscript | Script | Output |
|---|---|---|
| Figure 2 | `simulations/figures/fig_breaks.R` | `eval/figs/fig_breaks_left` (command below) |
| Figure 3 B (A. suecica) | `real_data/A.suecica/A.suecica_validation.R` | `figure3_B/` |
| Figure 4 A-C, Supplementary Figures 3, 18 (A. kamchatica) | `real_data/A.kamchatica/figures/make_plots.R` | `output/A.kamchatica/figures/` |
| Figure 5 A, Supplementary Figures 19 A, 20 A (wheat) | `real_data/wheat/Tetraploid_Wheat_validation.R` | `figure5_A_supp_fig_19_20_A/` |
| Supplementary Figure 4 | `real_data/A.kamchatica/figures/supp_fig_gc_correction.R` | `output/A.kamchatica/figures/supp_fig_4_gc_correction/` |
| Supplementary Figures 5-8 (Note 4) | `real_data/A.kamchatica/example_dataset/supp_note_4_figures.R` | `output/A.kamchatica_example/` |
| Supplementary Figures 9, 11 | `simulations/figures/fig_examples.R` | `output/simulations/figures/` |
| Supplementary Figure 10 (A. suecica) | `real_data/A.suecica/A.suecica_validation.R` | `supp_fig_10/` |
| Supplementary Figures 12, 13 (wheat) | `real_data/wheat/Tetraploid_Wheat_validation.R` | `supp_fig_12/`, `supp_fig_13/` |
| Supplementary Figure 14 | `simulations/figures/fig_overview.R` | `eval/figs/fig_overview_DNA` |
| Supplementary Figure 15 | `simulations/figures/fig_divergence.R` | `eval/figs/fig_divergence` |
| Supplementary Figure 16 | `simulations/figures/fig_size.R` | `eval/figs/fig_size_acc_DNA` |
| Supplementary Figure 21 | `computational_costs/collect_benchmarks.R`, `fig_cost.R` | `eval/figs/fig_cost` |
| Read misclassification against accuracy (Figure 2, Results, Note 6) | `simulations/04_evaluation/misclassification_vs_accuracy.R` | `output/simulations/misclassification_vs_accuracy.tsv` |
| Global against local normalization, unequal references (Results, Note 6) | `simulations/04_evaluation/local_vs_global.R` | `output/simulations/local_vs_global.tsv` |
| With and without --isc (Results, Note 6) | `simulations/04_evaluation/isc_comparison.R` | `output/simulations/isc_comparison.tsv` |
| Standard DNA against bisulfite (Results) | `real_data/A.kamchatica/compare_dna_wgbs.R` | `output/A.kamchatica/dna_vs_wgbs/` |
| Scaffold-level references (Results) | `real_data/A.kamchatica/compare_frag_complete_rs7.R` | `output/A.kamchatica/scaffold_vs_chromosome/summary.tsv` |
| D and d (Supplementary Note 7) | `real_data/A.kamchatica/divergence/divergence.sh` | `<prefix>.divergence.txt` |
| A. suecica mappability (Results, Supplementary Note 7) | `real_data/A.suecica/compare_mappability.sh` | `<out dir>/summary.tsv`, `difference_bootstrap.tsv` |

Supplementary Figures 1 and 2 are screenshots of HEAL and healr outputs. Supplementary Figure 17 is a GENESPACE
riparian plot from a snake-GENESPACE run with the A. thaliana and A. arenosa assemblies and the A. suecica assembly
split into its two subgenomes; that run is not part of this repository.

Commands used for the simulation figures (from `SIM_DIR`, with the scripts in `SIM_DIR/eval/`):
```bash
# Figure 2
Rscript eval/fig_breaks.R eval/figs/fig_breaks_left eval/results_countoff/bin10000 eval/results/manual \
  eval/misassignment_K0_10x.tsv D100_WGBS_H_d044_L_d044
# Supplementary Figure 16
Rscript eval/fig_size.R --accuracy DNA eval/figs/fig_size_acc_DNA 1000:eval/results/bin1000:eval/results/bin1000 \
  10000:eval/results_countoff/bin10000:eval/results/bin10000 100000:eval/results/bin100000:eval/results/bin100000
# Supplementary Figure 14 (standard DNA; the second line makes the bisulfite counterpart, not in the manuscript)
Rscript eval/fig_overview.R DNA  eval/figs/fig_overview_DNA  eval/results_countoff/bin10000 eval/results/bin10000
Rscript eval/fig_overview.R WGBS eval/figs/fig_overview_WGBS eval/results_countoff/bin10000 eval/results/bin10000
# Supplementary Figure 15
Rscript eval/fig_divergence.R eval/figs/fig_divergence eval/results_countoff/bin10000 eval/results/bin10000
# Supplementary Figure 21 (collect_benchmarks.R reads the HEAL runs; its output benchmarks_all.tsv is in data/simulations/eval/)
Rscript eval/collect_benchmarks.R heal_runs eval/benchmarks
Rscript eval/fig_cost.R eval/benchmarks_all.tsv eval/figs/fig_cost
```
In all of these, `results_countoff/bin10000` holds the filtered results (healr setting 38: mappability 0.9, GC 2,
count filter off) and `results/bin10000` the unfiltered ones (setting 1).
