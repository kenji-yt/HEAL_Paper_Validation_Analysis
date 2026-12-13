#!/usr/bin/bash -l
#SBATCH --job-name=test_example_dataset_dna
#SBATCH --cpus-per-task=16
#SBATCH --mem=50G
#SBATCH --time=05:00:00
#SBATCH --error=./log/%x_%j.err.log
#SBATCH --output=./log/%x_%j.out.log

# Bin size was changed for the other runs (10kb, 500kb)
snakemake --use-conda --config INPUT_DIR=../DNA BIN_SIZE=1000 -c16 --resources mem_mb=50000 --set-resources eagle_rc_qualimap:mem_mb=50000 
