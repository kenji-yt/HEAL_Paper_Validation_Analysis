#!/usr/bin/bash -l
#SBATCH --job-name=suecica_dna
#SBATCH --cpus-per-task=10
#SBATCH --mem=20G
#SBATCH --time=3-00:00:00
#SBATCH --error=./log/%x_%j.err.log
#SBATCH --output=./log/%x_%j.out.log
#
# HEAL run for A. suecica (standard DNA). Run from a clone of HEAL, with the reads (download_samples.sh,
# download_sra.sh) in ../data/DNA; create ./log first.
# The analysis was first run with BIN_SIZE=50000; it was then rerun with BIN_SIZE=100000, which redoes only
# the steps that depend on the bin size. The 100 kb output is in data/A.suecica/healr_list/, with its report in
# reproducibility_reports/A.suecica/.

snakemake --use-conda --config INPUT_DIR=../data/DNA BIN_SIZE=100000 -c10 \
  --resources mem_mb=20000 \
  --set-resources eagle_rc_qualimap:mem_mb=10000 \
  --set-threads genespace_run_genespace=10 eagle_rc_bwa_mem2=10 eagle_rc_sort_ref_bams=10 eagle_rc_qualimap=10 \
  --keep-going --rerun-incomplete
