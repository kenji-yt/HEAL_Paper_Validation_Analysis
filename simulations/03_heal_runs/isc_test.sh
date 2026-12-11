#!/bin/bash
#SBATCH --job-name=isc_test
#SBATCH --output=eval/isc_test/logs/isc_test_%j.out
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00
set -a; source "${SLURM_SUBMIT_DIR:-.}/config.sh"; set +a   # paths; run from the repository root
# Test whether ignoring soft-clipped bases (--isc) in EAGLE-RC causes read misassignment.
# Usage (from $SIM_DIR):
#   sbatch eval/isc_test/isc_test.sh <label> <R1.fastq.gz> <R2.fastq.gz> <H reference fasta> <L reference fasta>
# Arms, on the same random subsample of read pairs:
#   current     bwa-mem2 default (local)          eagle-rc --isc
#   no_isc      bwa-mem2 default (local)          eagle-rc without --isc
#   end_to_end  bwa-mem2 -L 10000,10000           eagle-rc --isc
#   strict_isc    bwa-mem2 -L 10000,10000 -d 10000  eagle-rc --isc
#   strict_noisc  bwa-mem2 -L 10000,10000 -d 10000  eagle-rc without --isc
# (-d raises the z-dropoff, so that extension is not stopped early and reads are not clipped anyway.
#  If alignment is truly end to end, strict_isc and strict_noisc give the same result.)
# Also writes clipping.tsv: share of primary alignments with soft-clipped bases, per alignment mode and reference.
set -eo pipefail

label=$1; r1=$2; r2=$3; refH=$4; refL=$5
BASE=$SIM_DIR
N=1000000          # read pairs to sample
SEED=42
THREADS=$SLURM_CPUS_PER_TASK
EAGLE=$BASE/heal_runs/D150_DNA_H_d020_L_d020/results/eagle_rc/eagle_installation/eagle-rc
BWA=$(ls $BASE/heal_runs/conda_envs/*/bin/bwa-mem2 | head -n 1)
out=$BASE/eval/isc_test/$label

eval "$(conda shell.bash hook)"
conda activate heal_sim

mkdir -p $out/refs
echo "label $label"; echo "reads $r1 $r2"; echo "references $refH $refL"
echo "bwa-mem2 $BWA"; echo "eagle-rc $EAGLE"

# 1. Copy references here, so that index files are written here and not in the run folders
for ref in H L; do
  f=$refH; [ $ref = L ] && f=$refL
  case $f in *.gz) zcat $f ;; *) cat $f ;; esac > $out/refs/$ref.fa
done

# 2. Random subsample of N read pairs (records kept paired, same seed for reproducibility)
total=$(( $(zcat $r1 | wc -l) / 4 ))
p=$(awk -v n=$N -v t=$total 'BEGIN {print (n < t ? n / t : 1)}')
paste <(zcat $r1 | paste - - - -) <(zcat $r2 | paste - - - -) \
  | awk -F'\t' -v p=$p -v s=$SEED 'BEGIN {srand(s)} rand() < p' > $out/sub_pairs.tsv
cut -f 1-4 $out/sub_pairs.tsv | tr '\t' '\n' > $out/sub_R1.fq
cut -f 5-8 $out/sub_pairs.tsv | tr '\t' '\n' > $out/sub_R2.fq
n_pairs=$(wc -l < $out/sub_pairs.tsv)
rm $out/sub_pairs.tsv
echo "sampled $n_pairs of $total pairs"

# 3. Index references
for ref in H L; do
  $BWA index -p $out/refs/$ref $out/refs/$ref.fa > $out/refs/index_$ref.log 2>&1
done

# 4. Align: local (bwa-mem2 default, as in the workflow) and end to end
for ref in H L; do
  $BWA mem -t $THREADS $out/refs/$ref $out/sub_R1.fq $out/sub_R2.fq 2> $out/bwa_local_$ref.log \
    | samtools view -b -o $out/local_$ref.bam -
  $BWA mem -t $THREADS -L 10000,10000 $out/refs/$ref $out/sub_R1.fq $out/sub_R2.fq 2> $out/bwa_e2e_$ref.log \
    | samtools view -b -o $out/e2e_$ref.bam -
  $BWA mem -t $THREADS -L 10000,10000 -d 10000 $out/refs/$ref $out/sub_R1.fq $out/sub_R2.fq 2> $out/bwa_strict_$ref.log \
    | samtools view -b -o $out/strict_$ref.bam -
done

# Share of primary, mapped alignments with soft clipping (S in the CIGAR)
printf "label\talignment\treference\tmapped\tclipped\tclipped_pct\n" > $out/clipping.tsv
for aln in local e2e strict; do for ref in H L; do
  samtools view -F 0x904 $out/${aln}_$ref.bam | awk -v l=$label -v a=$aln -v r=$ref \
    '{n++; if ($6 ~ /S/) c++} END {printf "%s\t%s\t%s\t%d\t%d\t%.2f\n", l, a, r, n, c, 100 * c / n}' >> $out/clipping.tsv
done; done
cat $out/clipping.tsv

# 5. Classify (reference 1 = H, reference 2 = L, as in the workflow)
run_eagle() {
  arm=$1; aln=$2; opts=$3
  $EAGLE --ngi $opts --paired --listonly \
    --ref1=$out/refs/H.fa --bam1=$out/${aln}_H.bam \
    --ref2=$out/refs/L.fa --bam2=$out/${aln}_L.bam \
    > $out/$arm.list 2> $out/$arm.log
}
run_eagle current    local "--isc"
run_eagle no_isc     local ""
run_eagle end_to_end e2e   "--isc"
run_eagle strict_isc   strict "--isc"
run_eagle strict_noisc strict ""

# 6. Count by read origin (first letter of the read name) and class
#    REF = assigned to H, ALT = assigned to L, UNK = unknown, MUL = multiple
#    Pairs absent from the list did not align to either reference.
printf "label\tarm\tpairs\tH_REF\tL_REF\tH_ALT\tL_ALT\tUNK\tMUL\tunaligned\tmisassigned_pct\tL_in_H_pct\tH_in_L_pct\tunknown_pct\tunaligned_pct\n" > $out/summary.tsv
for arm in current no_isc end_to_end strict_isc strict_noisc; do
  awk -F'\t' -v label=$label -v arm=$arm -v n=$n_pairs '
    {o = substr($1, 1, 1); c[o "_" $2]++; m++}
    END {
      hr = c["H_REF"] + 0; lr = c["L_REF"] + 0; ha = c["H_ALT"] + 0; la = c["L_ALT"] + 0
      unk = c["H_UNK"] + c["L_UNK"]; mul = c["H_MUL"] + c["L_MUL"]; un = n - m
      printf "%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%.2f\t%.2f\t%.2f\t%.2f\t%.2f\n", label, arm, n,
        hr, lr, ha, la, unk, mul, un,
        100 * (lr + ha) / (hr + lr + ha + la), 100 * lr / (hr + lr), 100 * ha / (ha + la),
        100 * unk / n, 100 * un / n
    }' $out/$arm.list >> $out/summary.tsv
done
cat $out/summary.tsv

# 7. Remove the large index files and subsampled reads (alignments and lists are kept)
rm -f $out/refs/*.0123 $out/refs/*.bwt.2bit.64 $out/refs/*.amb $out/refs/*.ann $out/refs/*.pac
rm -f $out/sub_R1.fq $out/sub_R2.fq
