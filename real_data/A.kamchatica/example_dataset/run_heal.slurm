#!/usr/bin/bash -l
#SBATCH --job-name=test_example_dataset_dna
#SBATCH --cpus-per-task=16
#SBATCH --mem=50G
#SBATCH --time=05:00:00
#SBATCH --error=./log/%x_%j.err.log
#SBATCH --output=./log/%x_%j.out.log

# Bin size was changed for the other runs (10kb, 500kb)
# Example dataset, step 2: HEAL on the chromosome 1 reads, with chromosome 1 of each chromosome-level assembly as
# reference. INPUT_DIR (../DNA) holds polyploids/test_sample/ (the reads from make_example_reads.sh) and
# progenitors/A.halleri/ and progenitors/A.lyrata/ (chr1.fa and chr1.gff3).
# Run three times, identical except for BIN_SIZE: 1000, 10000 and 500000 (data/A.kamchatica_example/1kb, 10kb, 500kb).
snakemake --use-conda --config INPUT_DIR=../DNA BIN_SIZE=1000 -c16 --resources mem_mb=50000 --set-resources eagle_rc_qualimap:mem_mb=50000 
