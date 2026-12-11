#!/bin/bash
#SBATCH --job-name=heal_eval
#SBATCH --output=eval/logs/eval_%A_%a.out
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=24:00:00
# One task of the healr settings evaluation (see make_eval_tasks.sh). Run from BMC_simulations:
#   sbatch --array=0-999%200 run_eval_grid.sh eval/tasks_bin10000.tsv 0
# The second argument is an offset added to the array index, for task lists longer than the
# cluster's maximum array size (submit 0-999 with offset 0, then 0-999 with offset 1000, ...).
# A task whose output exists is skipped, so failed or timed-out tasks can simply be resubmitted.
set -euo pipefail
TASKS=$1; OFFSET=${2:-0}
BASE=$PWD
ID=$((SLURM_ARRAY_TASK_ID + OFFSET))
read -r task run bin first last < <(awk -F'\t' -v i="$ID" 'NR > 1 && $1 == i' "$TASKS")
[ -n "${run:-}" ] || { echo "no task $ID in $TASKS"; exit 0; }

# The R environment HEAL itself used for healr (same healr version)
eval "$(conda shell.bash hook)"
conda activate "$BASE/heal_runs/conda_envs/$(cat "$BASE/eval/healr_env")"

out="$BASE/eval/results/bin$bin/${run}_bin${bin}_${first}-${last}.tsv"
mkdir -p "$(dirname "$out")"
echo "task $ID: $run, bin $bin, settings $first-$last ($(date))"
Rscript "$BASE/eval/eval_healr_grid.R" \
    --run_dir "$BASE/heal_runs/$run" --bin "$bin" \
    --root_bed "$BASE/eval/root.bed" --design_dir "$BASE/karyotypes/design" \
    --settings "$BASE/eval/settings.tsv" --first "$first" --last "$last" \
    --threads "$SLURM_CPUS_PER_TASK" --out "$out"
