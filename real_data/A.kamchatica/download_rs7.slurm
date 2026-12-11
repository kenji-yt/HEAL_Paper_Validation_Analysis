#!/usr/bin/bash -l
#SBATCH --job-name=sra_rs7
#SBATCH --array=1-24%6
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=08:00:00
#SBATCH --error=./log/%x_%A_%a.err.log
#SBATCH --output=./log/%x_%A_%a.out.log

mkdir -p log
conda activate sra-tools

acc=$(sed -n "${SLURM_ARRAY_TASK_ID}p" accessions.txt)
outdir=~/scratch/BMC_re_analysis/akam/rs7/data/reads
mkdir -p "$outdir"

prefetch --max-size 100G "$acc" -O "$outdir"
fasterq-dump "$outdir/$acc" --split-files -e "$SLURM_CPUS_PER_TASK" -t "$TMPDIR" -O "$outdir"
pigz -p "$SLURM_CPUS_PER_TASK" "$outdir/${acc}"_*.fastq
