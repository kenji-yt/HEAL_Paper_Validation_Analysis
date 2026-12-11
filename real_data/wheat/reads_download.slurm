#!/usr/bin/bash -l
#SBATCH --job-name=sra_download
#SBATCH --array=0-2
#SBATCH --cpus-per-task=12
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --error=./log/%x_%A_%a.err.log
#SBATCH --output=./log/%x_%A_%a.out.log
set -a; source "${SLURM_SUBMIT_DIR:-.}/config.sh"; set +a   # paths; run from the repository root

mkdir -p log
conda activate sra-tools

accs=(SRR11210511 SRR11210477 SRR11210476)
acc=${accs[$SLURM_ARRAY_TASK_ID]}

outdir=$WHEAT_DIR/data/reads
mkdir -p "$outdir"

prefetch --max-size 100G "$acc" -O "$outdir"
fasterq-dump "$outdir/$acc" --split-files -e "$SLURM_CPUS_PER_TASK" -t "$TMPDIR" -O "$outdir"
pigz -p "$SLURM_CPUS_PER_TASK" "$outdir/${acc}"_*.fastq
