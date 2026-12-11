#!/bin/bash
# Simulate reads for one polyploid sample and set up its HEAL input folder.
#
# Usage: bash simulate_sample.sh <D> <karyotype> <DNA|WGBS> <coverage> <ref_level> [threads]
#   e.g. bash simulate_sample.sh D060 KM1 DNA 20 d009 8
#   ref_level: d004 d009 d020 d044, or sub (the subgenome itself as reference)
#
# Reads: Mason, Illumina 150 bp paired-end, fragments 350 +/- 50 bp. Each of the four
# chromosome copies (H1 H2 L1 L2) gets a quarter of the coverage. Read names start with
# the copy (e.g. "L1.12345/1"); Mason's origin information for every read is written to
# heal_runs/<run>/<sample>_read_origin.tsv.gz (outside the HEAL input folder).
# WGBS: directional protocol, 99% conversion of unmethylated C, methylation levels from
# karyotypes/<D>/<K>/<copy>.meth.fa.
#
# Output: heal_runs/<D>_<K>_<DNA|WGBS>_<cov>x_<ref>/<DNA|WGBS>/
#           polyploids/<sample>/<sample>_R1.fastq.gz, _R2.fastq.gz
#           progenitors/H_<ref>/, progenitors/L_<ref>/   (links to genome FASTA and GFF)
set -euo pipefail

D=$1; K=$2; PROT=$3; COV=$4; REF=$5; THREADS=${6:-8}
BASE=$(pwd)
READ_LEN=150; FRAG_MEAN=350; FRAG_SD=50

case $PROT in DNA|WGBS) ;; *) echo "protocol must be DNA or WGBS"; exit 1;; esac
if [ "$REF" == "sub" ]; then HREF=H_sub; LREF=L_sub; else HREF=H_$REF; LREF=L_$REF; fi
for f in genomes/$D/$HREF.fa genomes/$D/$LREF.fa genomes/$D/$HREF.gff genomes/$D/$LREF.gff; do
    [ -f "$f" ] || { echo "missing $f (does this reference level exist at $D?)"; exit 1; }
done

RUN=heal_runs/${D}_${K}_${PROT}_${COV}x_${REF}
SAMPLE=${D}_${K}_${COV}x
POLY=$RUN/$PROT/polyploids/$SAMPLE
TMP=$RUN/tmp_reads
mkdir -p "$POLY" "$TMP" "$RUN/$PROT/progenitors/$HREF" "$RUN/$PROT/progenitors/$LREF"

# --- simulate each copy ---
SEED_BASE=$(echo "$D$K$PROT$COV" | cksum | cut -d' ' -f1)
i=0
for cp in H1 H2 L1 L2; do
    i=$((i + 1))
    FA=karyotypes/$D/$K/$cp.fa
    [ -f "$FA.fai" ] || samtools faidx "$FA"
    LEN=$(awk '{s += $2} END {print s}' "$FA.fai")
    N=$(awk -v c="$COV" -v l="$LEN" -v r="$READ_LEN" 'BEGIN {printf "%d", (c / 4) * l / (2 * r) + 0.5}')
    BS=()
    if [ "$PROT" == "WGBS" ]; then
        BS=(--enable-bs-seq --bs-seq-protocol directional --bs-seq-conversion-rate 0.99
            --meth-fasta-in "karyotypes/$D/$K/$cp.meth.fa")
    fi
    echo "$cp: $N read pairs from $LEN bp"
    mason_simulator -ir "$FA" -n "$N" --seed $((SEED_BASE % 1000000 + i)) \
        --num-threads "$THREADS" \
        --illumina-read-length $READ_LEN \
        --fragment-mean-size $FRAG_MEAN --fragment-size-std-dev $FRAG_SD \
        --read-name-prefix "$cp." --embed-read-info \
        "${BS[@]}" \
        -o "$TMP/${cp}_R1.fastq" -or "$TMP/${cp}_R2.fastq" > "$TMP/${cp}.mason.log" 2>&1
done

# --- merge the copies (same order in R1 and R2, so pairs stay matched) ---
# Read headers are cut to the bare name (e.g. "L1.123/1"): aligners such as Bismark
# reject names followed by extra text. Mason's origin information goes to a truth table:
#   read, copy, chromosome index, start position in the copy, strand, CIGAR
TRUTH=$RUN/${SAMPLE}_read_origin.tsv.gz
for r in R1 R2; do
    cat "$TMP"/H1_$r.fastq "$TMP"/H2_$r.fastq "$TMP"/L1_$r.fastq "$TMP"/L2_$r.fastq \
        | awk -v truth="$TMP/truth_$r.tsv" '
            NR % 4 == 1 {
                name = substr($1, 2); seqi = pos = strand = cigar = "NA"
                for (i = 2; i <= NF; i++) {
                    split($i, kv, "=")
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
        | gzip -1 > "$POLY/${SAMPLE}_${r}.fastq.gz"
done
{ printf "read\tcopy\tchrom_index\tstart\tstrand\tcigar\n"; cat "$TMP"/truth_R1.tsv "$TMP"/truth_R2.tsv; } | gzip -1 > "$TRUTH"
n1=$(zcat "$POLY/${SAMPLE}_R1.fastq.gz" | awk 'END {print NR / 4}')
n2=$(zcat "$POLY/${SAMPLE}_R2.fastq.gz" | awk 'END {print NR / 4}')
[ "$n1" == "$n2" ] || { echo "ERROR: R1 has $n1 reads, R2 has $n2"; exit 1; }
rm -r "$TMP"

# --- progenitors: links to the simulated reference genomes and their annotation ---
for g in $HREF $LREF; do
    ln -sf "$BASE/genomes/$D/$g.fa"  "$RUN/$PROT/progenitors/$g/$g.fa"
    ln -sf "$BASE/genomes/$D/$g.gff" "$RUN/$PROT/progenitors/$g/$g.gff"
done
echo "done: $n1 read pairs in $POLY; read origins in $TRUTH; HEAL input: $RUN/$PROT"
