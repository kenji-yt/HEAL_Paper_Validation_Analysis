#!/bin/bash
# Split the evaluation into SLURM tasks: one task = one HEAL run x one bin size x one block of settings.
# Usage: bash make_eval_tasks.sh <settings.tsv> <settings per task> <bin sizes, comma-separated> [tasks.tsv] [runs file]
# Example: bash make_eval_tasks.sh eval/settings.tsv 300 10000 eval/tasks_tuning.tsv eval/tuning_runs.txt
# The optional runs file lists the runs to include, one name per line (default: all runs).
# Run from BMC_simulations. Only runs with results/GRID_DONE are included.
set -euo pipefail
SETTINGS=$1; CHUNK=$2; BINS=$3; OUT=${4:-eval/tasks.tsv}; RUNS_FILE=${5:-}
mkdir -p "$(dirname "$OUT")"
N=$(( $(wc -l < "$SETTINGS") - 1 ))
echo -e "task\trun\tbin\tfirst\tlast" > "$OUT"
t=0
if [ -n "$RUNS_FILE" ]; then RUNS=$(grep -v '^\s*$' "$RUNS_FILE"); else RUNS=$(awk -F'\t' 'NR > 1 {print $2}' heal_runs/runs.tsv); fi
for run in $RUNS; do
    [ -f "heal_runs/$run/results/GRID_DONE" ] || { echo "skipping $run (not done)"; continue; }
    for bin in ${BINS//,/ }; do
        for ((first = 1; first <= N; first += CHUNK)); do
            last=$(( first + CHUNK - 1 < N ? first + CHUNK - 1 : N ))
            echo -e "$t\t$run\t$bin\t$first\t$last" >> "$OUT"
            t=$((t + 1))
        done
    done
done
echo "$t tasks written to $OUT ($N settings, $CHUNK per task, bins $BINS)"
