#!/bin/bash
#SBATCH --job-name=heal_arm
#SBATCH --output=heal_runs/logs/heal_arm_%A_%a.out
# Copy of run_heal_noisc.sh for the soft-clipping comparison: runs one HEAL run of an arm set up by setup_arm.sh.
# Differences from run_heal_noisc.sh:
#   - the arm folder and the subset of run folders are arguments: runs live in <arm dir>/<subset>/
#     (runs table <arm dir>/<subset>/runs.tsv, same indices as heal_runs/runs.tsv), and HEAL is <arm dir>/HEAL;
#   - bin sizes 10 kb (with the peptide swap), then 1 and 100 kb.
# Submit from BMC_simulations, e.g.
#   sbatch --array=0,1,2%27 --cpus-per-task=32 --mem=192G --time=2-00:00:00 run_heal_arm.sh heal_runs_e2e cov10
#
# Per run:
#   1. HEAL at 10 kb bins, with the ancestral peptides swapped in before GENESPACE; then 1 and 100 kb;
#   2. cleanup of trimmed reads, alignments and indexes; classified BAMs are kept.
# A task can simply be resubmitted after a failure or time-out.
set -euo pipefail

BASE=$(pwd)
ARM=$1; SUBSET=$2
RUNS_DIR=$BASE/$ARM/$SUBSET
HEAL_SNAKEFILE=$BASE/$ARM/HEAL/workflow/Snakefile          # HEAL v1.1.2, EAGLE-RC module pointing to the arm's local copy
CONDA_ENVS=$BASE/heal_runs/conda_envs                       # shared conda environments (same as the original runs)
PEPTIDES=$BASE/root_peptides.fa
SWAP=$BASE/swap_peptides.py
DEFAULT_BIN=10000
OTHER_BINS=(1000 100000)

eval "$(conda shell.bash hook)"
conda activate snakemake_v9_env
export GITHUB_TOKEN=$(cat ~/.github_token)

row=$(awk -F'\t' -v i="$SLURM_ARRAY_TASK_ID" '$1 == i' "$RUNS_DIR/runs.tsv")
[ -n "$row" ] || { echo "no run with index $SLURM_ARRAY_TASK_ID"; exit 1; }
RUN=$(echo "$row" | cut -f2); PROT=$(echo "$row" | cut -f5)
echo "task $SLURM_ARRAY_TASK_ID: $ARM/$SUBSET/$RUN ($(date))"
cd "$RUNS_DIR/$RUN"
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
