#!/bin/bash
#SBATCH --job-name=frag_compare
#SBATCH --cpus-per-task=10
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --output=frag_compare_%j.log
# Submit from ~/scratch/BMC_re_analysis/akam/compare_fragmented:  sbatch compare_frag_complete_rs7.slurm
set -euo pipefail

DATA=/home/kyipto/scratch/BMC_re_analysis/akam
GEN_DIR=/home/kyipto/scratch/akam_diff_assemblies_analysis/genespace_all_assemblies_good_input/snake-GENESPACE/results/genespace/run_dir/syntenicHits
OUT_DIR=$DATA/compare_fragmented/results_rs7
HEALR_ENV=/home/kyipto/scratch/BMC_re_analysis/akam/frag/dna_HEAL/.snakemake/conda/4617a2378f5f491f47c4d0ef69d47401_

eval "$(conda shell.bash hook)"
conda activate "$HEALR_ENV"
Rscript -e 'library(healr); cat("healr", as.character(packageVersion("healr")), "\n")'
Rscript compare_frag_complete_rs7.R "$DATA" "$GEN_DIR" "$OUT_DIR" "$SLURM_CPUS_PER_TASK"
