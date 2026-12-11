#!/usr/bin/bash -l
#SBATCH --job-name=akam_wgbs
#SBATCH --cpus-per-task=64
#SBATCH --mem=460G
#SBATCH --time=3-00:00:00
#SBATCH --error=./log/%x_%j.err.log
#SBATCH --output=./log/%x_%j.out.log

snakemake --use-conda --config INPUT_DIR=../WGBS BIN_SIZE=10000 -c64 \
  --resources mem_mb=440000 \
  --set-resources eagle_rc_qualimap:mem_mb=100000 \
  eagle_rc_read_classification:mem_mb=60000 \
  --set-threads genespace_run_genespace=16 eagle_rc_sort_ref_bams=16 eagle_rc_qualimap=16 \
  --keep-going --rerun-incomplete
