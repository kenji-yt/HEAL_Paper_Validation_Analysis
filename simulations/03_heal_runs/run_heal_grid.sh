#!/bin/bash
#SBATCH --job-name=heal_grid
#SBATCH --output=heal_runs/logs/heal_%A_%a.out
# One HEAL run per array task; the task index is the row "index" of heal_runs/runs.tsv.
# Submit from BMC_simulations, with resources suited to the run type, e.g.
#   sbatch --array=0-53%8   --cpus-per-task=32 --mem=192G --time=7-00:00:00 run_heal_grid.sh
#   sbatch --array=54-137%20 --cpus-per-task=16 --mem=64G  --time=2-00:00:00 run_heal_grid.sh
#
# Per run:
#   1. HEAL at 10 kb bins, with the ancestral peptides swapped in before GENESPACE;
#   2. HEAL again at every other bin size (alignments and classification are reused);
#      each bin size's healr results are kept in results/healr_bin<size>/;
#   3. cleanup of trimmed reads, alignments and indexes; classified BAMs are kept.
# A task can simply be resubmitted after a failure or time-out: finished bin sizes are skipped.
set -euo pipefail

BASE=$(pwd)
HEAL_SNAKEFILE=$BASE/heal_runs/HEAL/workflow/Snakefile     # HEAL checked out at v1.1.2
CONDA_ENVS=$BASE/heal_runs/conda_envs                       # shared conda environments
PEPTIDES=$BASE/root_peptides.fa
SWAP=$BASE/swap_peptides.py
DEFAULT_BIN=10000
OTHER_BINS=(1000 5000 25000 50000 100000)

eval "$(conda shell.bash hook)"
conda activate snakemake_v9_env
export GITHUB_TOKEN=$(cat ~/.github_token)

row=$(awk -F'\t' -v i="$SLURM_ARRAY_TASK_ID" '$1 == i' heal_runs/runs.tsv)
[ -n "$row" ] || { echo "no run with index $SLURM_ARRAY_TASK_ID"; exit 1; }
RUN=$(echo "$row" | cut -f2); PROT=$(echo "$row" | cut -f5)
echo "task $SLURM_ARRAY_TASK_ID: $RUN ($(date))"
cd "heal_runs/$RUN"
[ -f results/GRID_DONE ] && { echo "already finished"; exit 0; }

# all inputs present? (links point to reads/ and genomes/)
broken=$(find "$PROT" -xtype l | wc -l)
[ "$broken" -eq 0 ] || { echo "ERROR: $broken input links point to missing files"; exit 1; }

MEM_MB=${SLURM_MEM_PER_NODE:-64000}
smk() {   # smk <bin size> [extra snakemake options]
    local bin=$1; shift
    snakemake -s "$HEAL_SNAKEFILE" --use-conda --conda-prefix "$CONDA_ENVS" \
        --cores "$SLURM_CPUS_PER_TASK" --resources mem_mb="$MEM_MB" --scheduler greedy \
        --rerun-incomplete --retries 2 --config INPUT_DIR="$PWD/$PROT" BIN_SIZE="$bin" "$@"
}
save_bin() {   # keep this bin size's results next to results/healr (relative links stay valid)
    mv results/healr "results/healr_bin$1"
    mv results/HEAL_reproducibility_report.txt "results/healr_bin$1/"
}

smk $DEFAULT_BIN --unlock

# 1. default bin size, with the peptide swap before GENESPACE
if [ ! -d "results/healr_bin$DEFAULT_BIN" ]; then
    smk $DEFAULT_BIN --until genespace_parse_genespace_input
    python "$SWAP" "$PEPTIDES" results/genespace/run_dir
    smk $DEFAULT_BIN
    save_bin $DEFAULT_BIN
fi

# 2. other bin sizes
for b in "${OTHER_BINS[@]}"; do
    [ -d "results/healr_bin$b" ] && continue
    rm -rf results/healr results/HEAL_reproducibility_report.txt
    smk "$b"
    save_bin "$b"
done

# 3. cleanup (only once every bin size is saved)
for b in $DEFAULT_BIN "${OTHER_BINS[@]}"; do
    [ -f "results/healr_bin$b/HEAL_reproducibility_report.txt" ] || { echo "ERROR: bin size $b incomplete"; exit 1; }
done
du -sh results > results/size_before_cleanup.txt
rm -f  results/fastp/*/*.fastq.gz
rm -rf results/bwa results/renamed_assemblies results/genmap
rm -f  results/bismark/*/*.bam
rm -f  results/eagle_rc/*/*.sorted.ref.bam
rm -rf results/eagle_rc/*/*.sort_tmp*
du -sh results > results/size_after_cleanup.txt
date > results/GRID_DONE
echo "finished $RUN ($(date)); $(cat results/size_before_cleanup.txt) -> $(cat results/size_after_cleanup.txt)"
