#!/bin/bash
#SBATCH --job-name=frag_compare
#SBATCH --cpus-per-task=10
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --output=frag_compare_%j.log
# Scaffold-level against chromosome-level references for the 12 A. kamchatica RS7 samples.
# Submit from the repository root:  sbatch real_data/A.kamchatica/compare_frag_complete_rs7.slurm
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
set -a; source config.sh; set +a

eval "$(conda shell.bash hook)"
conda activate "$HEALR_ENV"
Rscript -e 'library(healr); cat("healr", as.character(packageVersion("healr")), "\n")'
Rscript real_data/A.kamchatica/compare_frag_complete_rs7.R "$AKAM_DIR" "$GENESPACE_ALL" \
  "$OUT_DIR/A.kamchatica/scaffold_vs_chromosome" "$SLURM_CPUS_PER_TASK"
