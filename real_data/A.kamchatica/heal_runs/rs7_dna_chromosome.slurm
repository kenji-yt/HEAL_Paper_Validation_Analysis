#!/usr/bin/bash -l
#SBATCH --job-name=akam_dna
#SBATCH --cpus-per-task=64
#SBATCH --mem=500G
#SBATCH --time=3-00:00:00
#SBATCH --error=./log/%x_%j.err.log
#SBATCH --output=./log/%x_%j.out.log

snakemake --use-conda --config INPUT_DIR=../DNA BIN_SIZE=10000 -c64 \
  --resources mem_mb=450000 \
  --set-resources eagle_rc_qualimap:mem_mb=100000 \
  --set-threads genespace_run_genespace=16 eagle_rc_bwa_mem2=48 eagle_rc_sort_ref_bams=16 eagle_rc_qualimap=16 \
  --keep-going --rerun-incomplete
