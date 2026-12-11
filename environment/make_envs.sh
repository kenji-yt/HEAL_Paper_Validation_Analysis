#!/bin/bash
#SBATCH --job-name=heal_envs
#SBATCH --output=heal_runs/logs/heal_envs_%j.out
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=12:00:00
set -euo pipefail
BASE=$(pwd)
eval "$(conda shell.bash hook)"
conda activate snakemake_v9_env
export GITHUB_TOKEN=$(cat ~/.github_token)
for RUN in D020_DNA_H_sub_L_sub D020_WGBS_H_sub_L_sub; do
    PROT=$(echo "$RUN" | cut -d_ -f2)
    cd "$BASE/heal_runs/$RUN"
    smk="snakemake -s $BASE/heal_runs/HEAL/workflow/Snakefile --use-conda --conda-prefix $BASE/heal_runs/conda_envs --cores 2"
    $smk --unlock --config INPUT_DIR="$PWD/$PROT"
    $smk --conda-create-envs-only --config INPUT_DIR="$PWD/$PROT"
done
echo "all environments created"
