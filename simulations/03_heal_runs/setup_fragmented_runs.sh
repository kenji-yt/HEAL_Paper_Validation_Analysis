#!/bin/bash
# Fragmented-reference runs (Supplementary Note 6): the two references of run D100_DNA_H_d009_L_d009 are broken into
# contigs with N50 20 Mb, 10 Mb and 500 kb (fragment_reference.py), and the run's 10X samples are reused unchanged.
# Run from the simulation folder (the one holding heal_runs/ and eval/). Reproduces the commands used for the paper.
# Afterwards: run HEAL on runs 200-202 as for the other runs (run_heal_grid.sh), then evaluate the 10 kb results at
# settings 38 and 1 with ../04_evaluation/run_eval_grid.sh and eval/tasks_frag.tsv:
#   sbatch --array=0-5 run_eval_grid.sh eval/tasks_frag.tsv 0
set -euo pipefail

src=heal_runs/D100_DNA_H_d009_L_d009/DNA
seed=0   # one seed per reference: 1-6 in the order below

# 1. fragment the references
for lvl in 20Mb:20000000 10Mb:10000000 500kb:500000; do
  name=${lvl%%:*}; n50=${lvl##*:}
  for ref in H_d009 L_d009; do
    seed=$((seed + 1))
    python fragment_reference.py --fasta $src/subgenomes/$ref/$ref.fa --gff $src/subgenomes/$ref/$ref.gff \
      --n50 $n50 --seed $seed --out_prefix frag/$name/$ref
  done
done

# 2. one HEAL input folder per level: the original samples, the fragmented references
for name in 20Mb 10Mb 500kb; do
  d=heal_runs_frag/N50_$name/D100_DNA_H_d009_L_d009/DNA
  mkdir -p $d/polyploids
  cp -a $src/polyploids/D100_*_10x $d/polyploids/
  for ref in H_d009 L_d009; do
    mkdir -p $d/subgenomes/$ref
    cp frag/$name/$ref.fa frag/$name/$ref.gff $d/subgenomes/$ref/
  done
done
echo "broken links (expect 0): $(find heal_runs_frag -xtype l | wc -l)"

# 3. register them as runs 200-202
for i in 0 1 2; do
  name=$(echo 20Mb 10Mb 500kb | cut -d' ' -f$((i + 1)))
  printf "%d\t../heal_runs_frag/N50_%s/D100_DNA_H_d009_L_d009\tfrag\tD100\tDNA\tH_d009\tL_d009\t6\n" $((200 + i)) $name >> heal_runs/runs.tsv
done

# 4. evaluation tasks: 10 kb bins, settings 38 and 1
# (for the paper these were written as two files, tasks_frag.tsv for 20 Mb and 10 Mb and tasks_frag500.tsv for 500 kb)
{ echo -e "task\trun\tbin\tfirst\tlast"; i=0
  for n in 20Mb 10Mb 500kb; do for s in 38 1; do
    echo -e "$i\t../heal_runs_frag/N50_$n/D100_DNA_H_d009_L_d009\t10000\t$s\t$s"; i=$((i + 1))
  done; done; } > eval/tasks_frag.tsv
