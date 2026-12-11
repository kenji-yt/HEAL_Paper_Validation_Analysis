#!/bin/bash
#SBATCH --job-name=heal_manual
#SBATCH --output=eval/logs/manual_%A_%a.out
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=12:00:00
# Score the manually curated healr settings: one array task per row of the table.
# Table columns: row, run, setting (row of eval/settings.tsv: filtering and method), manual_scale (comma-separated).
# Submit from BMC_simulations:
#   sbatch --array=1-11 eval/run_manual.sh eval/manual_scales.tsv
# Output: eval/results/manual/<run>_bin10000_<setting>-<setting>.tsv (one row per sample, as the other evaluations,
# with the extra column manual_scale).
set -euo pipefail
TABLE=$1
BASE=$(pwd)
BIN=10000

read -r row run setting scale < <(awk -F'\t' -v i="$SLURM_ARRAY_TASK_ID" 'NR > 1 && $1 == i' "$TABLE")
[ -n "${run:-}" ] || { echo "no row $SLURM_ARRAY_TASK_ID in $TABLE"; exit 1; }
echo "row $row: $run, setting $setting, manual scale $scale"

eval "$(conda shell.bash hook)"
conda activate "$BASE/heal_runs/conda_envs/$(cat "$BASE/eval/healr_env")"

mkdir -p "$BASE/eval/results/manual"
Rscript "$BASE/eval/eval_healr_grid.R" \
  --run_dir "$BASE/heal_runs/$run" --bin "$BIN" \
  --root_bed "$BASE/eval/root.bed" --design_dir "$BASE/karyotypes/design" \
  --settings "$BASE/eval/settings.tsv" --first "$setting" --last "$setting" \
  --threads "$SLURM_CPUS_PER_TASK" --manual_scale "$scale" \
  --out "$BASE/eval/results/manual/${run}_bin${BIN}_${setting}-${setting}.tsv"
