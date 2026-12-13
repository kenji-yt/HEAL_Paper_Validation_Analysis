#!/usr/bin/bash -l
#SBATCH --job-name=extract_dna
#SBATCH --cpus-per-task=4
#SBATCH --mem=20G
#SBATCH --time=05:00:00
#SBATCH --error=./log/%x_%j.err.log
#SBATCH --output=./log/%x_%j.out.log

# Example dataset, step 1: reads of one plant (LL_RS7_G1_3, standard DNA, run DRR893466, our sample_2) that HEAL
# classified to chromosome 1 of either parental assembly. Takes the names of all primary chr1 alignments in the
# classified BAM files (.ref and .unk) of a HEAL run of the full sample against the full chromosome-level
# assemblies (get_align_DNA/HEAL), and extracts those read pairs from the original FASTQ files.
# Output: DNA/polyploids/test_sample/chr1_R1.fastq.gz and chr1_R2.fastq.gz. Needs samtools and seqkit.
find ~/scratch/get_example_dataset/DNA_subset/get_align_DNA/HEAL/results/eagle_rc/test_sample \( -name "*.unk.bam" -o -name "*.ref.bam" \) -print0 \
| while IFS= read -r -d '' b; do samtools view -F 0x900 -@4 "$b"; done \
| awk -v c="chr1" '$3==c {print $1}' \
| sort -u > chr1_DNA_names.txt

# subset the ORIGINAL reads by that name set
seqkit grep -f chr1_DNA_names.txt /home/kyipto/scratch/akam_diff_assemblies_analysis/data/reads/sample_2/DRR893466_1.fastq.gz  -o ../DNA/polyploids/test_sample/chr1_R1.fastq.gz
seqkit grep -f chr1_DNA_names.txt /home/kyipto/scratch/akam_diff_assemblies_analysis/data/reads/sample_2/DRR893466_2.fastq.gz  -o ../DNA/polyploids/test_sample/chr1_R2.fastq.gz
