#!/bin/bash
#SBATCH --job-name=alisim
#SBATCH --array=0-7
#SBATCH --time=03:00:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/alisim_%A_%a.out
# Three-subgenome test: one task per chromosome x tree (8 chromosomes x 1 nested tree = 8 tasks).
# Run from simulate_divergence_tri/ (a copy of run_alisim_grid.sh; only the tree folder and the tip pattern differ).
# Set the array range to (number of chromosomes x number of trees) - 1.

TREES=../make_trees_tri                   # folder with trees.tsv and tree_D*.nwk
ROOTS=../split_and_filter_root_genome     # folder with base_freqs.tsv and chrN.fa
KAPPA=3.2                                 # transition/transversion ratio 1.5
INDEL=0.1,0.1                             # insertion,deletion rate relative to substitutions

eval "$(conda shell.bash hook)"
conda activate heal_sim

mapfile -t chroms < <(tail -n +2 "$ROOTS/base_freqs.tsv" | cut -f1)
mapfile -t trees  < <(tail -n +2 "$TREES/trees.tsv"      | cut -f2)
i=${SLURM_ARRAY_TASK_ID}
chrom=${chroms[$(( i % ${#chroms[@]} ))]}
tree=${trees[$(( i / ${#chroms[@]} ))]}
F=$(awk -v c="$chrom" '$1==c {print $5}' "$ROOTS/base_freqs.tsv")
Dtag=$(basename "$tree" .nwk); Dtag=${Dtag#tree_}       # e.g. D200

mkdir -p "$Dtag" logs
out="$Dtag/$chrom"
cp "$TREES/$tree" "$out.nwk"              # own copy, so parallel jobs don't share a log file
echo "task $i: $chrom $Dtag seed $((1000 + i)) F=$F"

iqtree3 --alisim "$out" -t "$out.nwk" \
  -m "HKY{$KAPPA}+F{$F}" \
  --root-seq "$ROOTS/$chrom.fa,$chrom" \
  --indel "$INDEL" -seed $((1000 + i)) --out-format fasta --write-all

# Fail only if tips or the root are missing from the output
# (--write-all also writes internal nodes, so count tips by name)
expected=$(grep -oE '[A-Z]_(sub|d[0-9]+)' "$out.nwk" | sort -u | wc -l)
n=$( [ -f "$out.fa" ] && grep -cE '^>[A-Z]_(sub|d[0-9]+)[[:space:]]*$' "$out.fa" || echo 0 )
[ "$n" -eq "$expected" ] || { echo "incomplete: $n of $expected tips"; exit 1; }
grep -qE '^>root[[:space:]]*$' "$out.fa" || { echo "root sequence missing"; exit 1; }
echo "ok: $n tips + root"
