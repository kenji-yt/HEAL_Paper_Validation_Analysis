#!/bin/bash
#SBATCH --job-name=reads
#SBATCH --array=0-71
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=24:00:00
#SBATCH --output=logs/reads_%A_%a.out
# Simulate the reads of every sample: one task per D level x karyotype x protocol
# (6 x 6 x 2 = 72). Each task simulates 40x once, then subsamples it to 20, 10, 5 and 2x.
# The same seed is used for every subsample, so lower coverages are nested in higher ones.
#
# Mason: Illumina 150 bp paired-end, fragments 350 +/- 50 bp; a quarter of the coverage per
# chromosome copy (H1 H2 L1 L2). WGBS: directional, 99% conversion, methylation from
# karyotypes/<D>/<K>/<copy>.meth.fa.
#
# Output: reads/<D>/<PROT>/<D>_<K>_<cov>x_R1.fastq.gz, _R2.fastq.gz
#         reads/<D>/<PROT>/<D>_<K>_read_origin.tsv.gz   (origin of every 40x read)
# Run from BMC_simulations:  mkdir -p logs && sbatch make_reads.sh
set -euo pipefail
eval "$(conda shell.bash hook)"
conda activate heal_sim

DS=(D020 D040 D060 D100 D150 D200)
KS=(K0 KM1 KM2 KM3 KM4 KM5)
PROTS=(DNA WGBS)
COVS=(20 10 5 2)                       # subsamples of the 40x simulation
MAX=40
READ_LEN=150; FRAG_MEAN=350; FRAG_SD=50
THREADS=${SLURM_CPUS_PER_TASK:-8}

i=${SLURM_ARRAY_TASK_ID}
D=${DS[$(( i / 12 ))]}
K=${KS[$(( (i / 2) % 6 ))]}
PROT=${PROTS[$(( i % 2 ))]}
OUT=reads/$D/$PROT
TMP=$OUT/tmp_${K}
mkdir -p "$OUT" "$TMP"
NAME=${D}_${K}
echo "task $i: $D $K $PROT"

c=0
for cp in H1 H2 L1 L2; do
    c=$((c + 1))
    FA=karyotypes/$D/$K/$cp.fa
    [ -f "$FA.fai" ] || samtools faidx "$FA"
    LEN=$(awk '{s += $2} END {print s}' "$FA.fai")
    N=$(awk -v c="$MAX" -v l="$LEN" -v r="$READ_LEN" 'BEGIN {printf "%d", (c / 4) * l / (2 * r) + 0.5}')
    BS=()
    [ "$PROT" == "WGBS" ] && BS=(--enable-bs-seq --bs-seq-protocol directional --bs-seq-conversion-rate 0.99
                                 --meth-fasta-in "karyotypes/$D/$K/$cp.meth.fa")
    echo "$cp: $N read pairs"
    mason_simulator -ir "$FA" -n "$N" --seed $(( 1000 * i + c )) --num-threads "$THREADS" \
        --illumina-read-length $READ_LEN --fragment-mean-size $FRAG_MEAN --fragment-size-std-dev $FRAG_SD \
        --read-name-prefix "$cp." --embed-read-info "${BS[@]}" \
        -o "$TMP/${cp}_R1.fastq" -or "$TMP/${cp}_R2.fastq" > "$TMP/${cp}.mason.log" 2>&1
done

# Merge copies; cut headers to the bare read name and keep the origin in a table.
for r in R1 R2; do
    cat "$TMP"/H1_$r.fastq "$TMP"/H2_$r.fastq "$TMP"/L1_$r.fastq "$TMP"/L2_$r.fastq \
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
        | gzip -1 > "$OUT/${NAME}_${MAX}x_${r}.fastq.gz"
done
{ printf "read\tcopy\tchrom_index\tstart\tstrand\tcigar\n"; cat "$TMP"/truth_R1.tsv "$TMP"/truth_R2.tsv; } \
    | gzip -1 > "$OUT/${NAME}_read_origin.tsv.gz"

n1=$(zcat "$OUT/${NAME}_${MAX}x_R1.fastq.gz" | awk 'END {print NR / 4}')
n2=$(zcat "$OUT/${NAME}_${MAX}x_R2.fastq.gz" | awk 'END {print NR / 4}')
[ "$n1" == "$n2" ] || { echo "ERROR: R1 has $n1 reads, R2 has $n2"; exit 1; }

# Nested subsamples: same seed for R1 and R2 keeps pairs together.
SEED=$(( 7 + i ))
for cov in "${COVS[@]}"; do
    frac=$(awk -v c="$cov" -v m="$MAX" 'BEGIN {printf "%.6f", c / m}')
    for r in R1 R2; do
        seqtk sample -s "$SEED" "$OUT/${NAME}_${MAX}x_${r}.fastq.gz" "$frac" | gzip -1 > "$OUT/${NAME}_${cov}x_${r}.fastq.gz"
    done
    a=$(zcat "$OUT/${NAME}_${cov}x_R1.fastq.gz" | awk 'NR % 4 == 1 {sub(/\/1$/, ""); print}' | md5sum)
    b=$(zcat "$OUT/${NAME}_${cov}x_R2.fastq.gz" | awk 'NR % 4 == 1 {sub(/\/2$/, ""); print}' | md5sum)
    [ "$a" == "$b" ] || { echo "ERROR: ${cov}x R1 and R2 are not paired"; exit 1; }
    echo "${cov}x: $(zcat "$OUT/${NAME}_${cov}x_R1.fastq.gz" | awk 'END {print NR / 4}') read pairs"
done
rm -r "$TMP"
echo "done: $n1 read pairs at ${MAX}x"
