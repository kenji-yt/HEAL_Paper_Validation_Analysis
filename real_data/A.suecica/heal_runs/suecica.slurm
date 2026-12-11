#!/usr/bin/bash -l
#SBATCH --job-name=akam_dna
#SBATCH --cpus-per-task=10
#SBATCH --mem=20G
#SBATCH --time=3-00:00:00
#SBATCH --error=./log/%x_%j.err.log
#SBATCH --output=./log/%x_%j.out.log

snakemake --use-conda --config INPUT_DIR=../data/DNA BIN_SIZE=10000 -c10 \
  --resources mem_mb=20000 \
  --set-resources eagle_rc_qualimap:mem_mb=10000 \
  --set-threads genespace_run_genespace=10 eagle_rc_bwa_mem2=10 eagle_rc_sort_ref_bams=10 eagle_rc_qualimap=10 \
  --keep-going --rerun-incomplete
