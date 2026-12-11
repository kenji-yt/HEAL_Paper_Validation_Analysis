#!/bin/bash
#SBATCH --job-name=reads_tri
#SBATCH --array=0-1
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=24:00:00
#SBATCH --output=logs/reads_tri_%A_%a.out
# Three-subgenome test: simulate the reads of each karyotype (one task per karyotype).
# Adapted from make_reads.sh: six chromosome copies (H1 H2 L1 L2 C1 C2), standard DNA only,
# one coverage simulated directly (no subsampling).
#
# Coverage: PER_COPY x per chromosome copy, the same per-copy coverage as a tetraploid sample at
# 10x in the main benchmark (10 / 4 = 2.5x), so bins hold the same number of reads per copy.
# The sample is therefore named "10x", although it has 1.5 times the sequence of a tetraploid 10x sample.
#
# Mason: Illumina 150 bp paired-end, fragments 350 +/- 50 bp, as in make_reads.sh.
#
# Output: reads_tri/<D>/DNA/<D>_<K>_10x_R1.fastq.gz, _R2.fastq.gz
#         reads_tri/<D>/DNA/<D>_<K>_read_origin.tsv.gz   (origin of every read)
# Run from BMC_simulations:  mkdir -p logs && sbatch tri/make_reads_tri.sh
set -euo pipefail
eval "$(conda shell.bash hook)"
conda activate heal_sim

D=D100x150
KS=(K1 K2)
COPIES=(H1 H2 L1 L2 C1 C2)
PER_COPY=2.5
COV_NAME=10
READ_LEN=150; FRAG_MEAN=350; FRAG_SD=50
THREADS=${SLURM_CPUS_PER_TASK:-8}

i=${SLURM_ARRAY_TASK_ID}
K=${KS[$i]}
OUT=reads_tri/$D/DNA
TMP=$OUT/tmp_${K}
mkdir -p "$OUT" "$TMP"
NAME=${D}_${K}
echo "task $i: $D $K DNA, ${PER_COPY}x per copy"

c=0
for cp in "${COPIES[@]}"; do
    c=$((c + 1))
    FA=karyotypes_tri/$D/$K/$cp.fa
    [ -f "$FA.fai" ] || samtools faidx "$FA"
    LEN=$(awk '{s += $2} END {print s}' "$FA.fai")
    N=$(awk -v c="$PER_COPY" -v l="$LEN" -v r="$READ_LEN" 'BEGIN {printf "%d", c * l / (2 * r) + 0.5}')
    echo "$cp: $N read pairs"
    mason_simulator -ir "$FA" -n "$N" --seed $(( 5000 + 1000 * i + c )) --num-threads "$THREADS" \
        --illumina-read-length $READ_LEN --fragment-mean-size $FRAG_MEAN --fragment-size-std-dev $FRAG_SD \
        --read-name-prefix "$cp." --embed-read-info \
        -o "$TMP/${cp}_R1.fastq" -or "$TMP/${cp}_R2.fastq" > "$TMP/${cp}.mason.log" 2>&1
done

# Merge copies; cut headers to the bare read name and keep the origin in a table.
for r in R1 R2; do
    files=(); for cp in "${COPIES[@]}"; do files+=("$TMP/${cp}_$r.fastq"); done
    cat "${files[@]}" \
        | awk -v truth="$TMP/truth_$r.tsv" '
            NR % 4 == 1 {
                name = substr($1, 2); seqi = pos = strand = cigar = "NA"
                for (j = 2; j <= NF; j++) {
                    split($j, kv, "=")
                    if (kv[1] == "SEQUENCE") seqi = kv[2]
                    else if (kv[1] == "BEGIN_POS") pos = kv[2]
                    else if (kv[1] == "STRAND") strand = kv[2]
                    else if (kv[1] == "CIGAR") cigar = kv[2]
                }
                split(name, nm, ".")
                print name "\t" nm[1] "\t" seqi "\t" pos "\t" strand "\t" cigar > truth
                print "@" name; next
            }
            { print }' \
        | gzip -1 > "$OUT/${NAME}_${COV_NAME}x_${r}.fastq.gz"
done
{ printf "read\tcopy\tchrom_index\tstart\tstrand\tcigar\n"; cat "$TMP"/truth_R1.tsv "$TMP"/truth_R2.tsv; } \
    | gzip -1 > "$OUT/${NAME}_read_origin.tsv.gz"

n1=$(zcat "$OUT/${NAME}_${COV_NAME}x_R1.fastq.gz" | awk 'END {print NR / 4}')
n2=$(zcat "$OUT/${NAME}_${COV_NAME}x_R2.fastq.gz" | awk 'END {print NR / 4}')
[ "$n1" == "$n2" ] || { echo "ERROR: R1 has $n1 reads, R2 has $n2"; exit 1; }
rm -r "$TMP"
echo "done: $n1 read pairs"
