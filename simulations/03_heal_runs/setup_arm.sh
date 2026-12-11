#!/bin/bash
# Set up one arm of the soft-clipping comparison: a local copy of HEAL whose EAGLE-RC module is a local,
# edited copy of snake-EAGLE-RC v1.1.2, plus run folders linking to the existing reads and references.
# Run from BMC_simulations (no SLURM needed, takes seconds).
#
# Usage:
#   bash setup_arm.sh <arm dir> <isc: yes|no> <bwa-mem2 extra options, or none> <subset> <coverages> <run indices>
# Examples:
#   # arm B: default alignment, no --isc (HEAL copy already exists in heal_runs_noisc), 10x samples of the
#   # 18 standard DNA equal-reference runs not yet rerun
#   bash setup_arm.sh heal_runs_noisc no none cov10 10 0,1,2,6,7,8,14,15,16,24,25,26,34,35,36,44,45,46
#   # arm C: end-to-end alignment, --isc kept (as in HEAL), 10x samples of all 27 standard DNA equal-reference runs
#   bash setup_arm.sh heal_runs_e2e yes "-L 10000,10000 -d 10000" cov10 10 0,1,2,6,7,8,9,14,15,16,17,18,24,25,26,27,28,34,35,36,37,38,44,45,46,47,48
#
# Creates (if missing) <arm dir>/HEAL and <arm dir>/snake-EAGLE-RC, copied from heal_runs_noisc/ (the copies made
# for the earlier reruns without --isc), then:
#   --isc       re-added to both eagle-rc calls if <isc> = yes (left out if no)
#   bwa-mem2    the given options passed through the wrapper's params.extra (unchanged if none)
# and <arm dir>/<subset>/<run>/DNA/{polyploids,subgenomes}/ with links to the same files as heal_runs/<run>,
# keeping only samples at the given coverages (comma-separated, e.g. 10 or 2,5,20), and <arm dir>/<subset>/runs.tsv.
# An existing HEAL copy is never modified: check its settings with the grep lines printed at the end.
set -euo pipefail
ARM=$1; ISC=$2; BWA_EXTRA=$3; SUBSET=$4; COVS=$5; IDX=$6
TEMPLATE=heal_runs_noisc
[ -f heal_runs/runs.tsv ] || { echo "Run from BMC_simulations"; exit 1; }

# ---- 1. HEAL and snake-EAGLE-RC copies ----
if [ ! -d "$ARM/HEAL" ]; then
    [ -d "$TEMPLATE/HEAL" ] && [ -d "$TEMPLATE/snake-EAGLE-RC" ] || { echo "ERROR: $TEMPLATE/HEAL or $TEMPLATE/snake-EAGLE-RC missing"; exit 1; }
    mkdir -p "$ARM"
    cp -r "$TEMPLATE/HEAL" "$TEMPLATE/snake-EAGLE-RC" "$ARM/"
    rm -rf "$ARM/HEAL/.snakemake" "$ARM/snake-EAGLE-RC/.snakemake"
    # point the HEAL copy to this arm's snake-EAGLE-RC
    n=$(grep -c "$TEMPLATE/snake-EAGLE-RC" "$ARM/HEAL/workflow/Snakefile" || true)
    [ "$n" -ge 1 ] || { echo "ERROR: $TEMPLATE/snake-EAGLE-RC not found in $ARM/HEAL/workflow/Snakefile; module lines:"; grep -n "EAGLE" "$ARM/HEAL/workflow/Snakefile" | head; exit 1; }
    sed -i "s#$TEMPLATE/snake-EAGLE-RC#$ARM/snake-EAGLE-RC#g" "$ARM/HEAL/workflow/Snakefile"
    # --isc
    f="$ARM/snake-EAGLE-RC/workflow/rules/input_functions.smk"
    if [ "$ISC" = yes ]; then
        sed -i 's#/eagle-rc --ngi \(--listonly\)\?#/eagle-rc --ngi --isc \1#' "$f"
        sed -i 's#--isc  #--isc #' "$f"
    fi
    n_isc=$(grep -c "eagle-rc --ngi --isc" "$f" || true)
    if [ "$ISC" = yes ] && [ "$n_isc" -ne 2 ]; then echo "ERROR: expected 2 eagle-rc calls with --isc, found $n_isc"; exit 1; fi
    if [ "$ISC" = no ] && [ "$n_isc" -ne 0 ]; then echo "ERROR: expected no --isc, found $n_isc"; exit 1; fi
    # bwa-mem2 options, through the wrapper's params.extra
    if [ "$BWA_EXTRA" != none ]; then
        python3 - "$ARM/snake-EAGLE-RC/workflow/rules/alignment.smk" "$BWA_EXTRA" <<'EOF'
import sys
p, extra = sys.argv[1], sys.argv[2]
s = open(p).read()
start = s.index("rule bwa_mem2:")
end = s.index("rule bwa_mem2_index:")
block = s[start:end]
if "params:" in block:
    sys.exit("ERROR: bwa_mem2 already has params; edit by hand")
old = "    threads: workflow.cores\n    wrapper:"
if block.count(old) != 1:
    sys.exit("ERROR: unexpected bwa_mem2 rule layout")
block = block.replace(old, f'    params:\n        extra="{extra}",\n' + old)
open(p, "w").write(s[:start] + block + s[end:])
print("bwa_mem2 extra:", extra)
EOF
    fi
    echo "Created $ARM/HEAL and $ARM/snake-EAGLE-RC"
else
    echo "$ARM/HEAL exists, left unchanged"
fi

# ---- 2. run folders ----
OUT="$ARM/$SUBSET"
mkdir -p "$OUT"
[ -f "$OUT/runs.tsv" ] || head -1 heal_runs/runs.tsv > "$OUT/runs.tsv"
cov_re=$(echo "$COVS" | sed 's/,/x$|_/g; s/^/_/; s/$/x$/')   # e.g. _10x$ or _2x$|_5x$|_20x$
for i in ${IDX//,/ }; do
    row=$(awk -F'\t' -v i="$i" 'NR > 1 && $1 == i' heal_runs/runs.tsv)
    [ -n "$row" ] || { echo "ERROR: no run $i in heal_runs/runs.tsv"; exit 1; }
    run=$(echo "$row" | cut -f2); prot=$(echo "$row" | cut -f5)
    src="heal_runs/$run/$prot"; dst="$OUT/$run/$prot"
    if [ -d "$dst" ]; then echo "$run: exists, skipped"; continue; fi
    mkdir -p "$dst/polyploids" "$dst/subgenomes"
    for ref in "$src"/subgenomes/*/; do
        r=$(basename "$ref"); mkdir -p "$dst/subgenomes/$r"
        for f in "$ref"*; do t=$(readlink -e "$f") || { echo "ERROR: $f points to a missing file"; exit 1; }
            ln -s "$t" "$dst/subgenomes/$r/$(basename "$f")"; done
    done
    n=0
    for smp in "$src"/polyploids/*/; do
        s=$(basename "$smp")
        echo "$s" | grep -Eq "$cov_re" || continue
        mkdir -p "$dst/polyploids/$s"
        for f in "$smp"*; do t=$(readlink -e "$f") || { echo "ERROR: $f points to a missing file"; exit 1; }
            ln -s "$t" "$dst/polyploids/$s/$(basename "$f")"; done
        n=$((n + 1))
    done
    broken=$(find "$dst" -xtype l | wc -l)
    [ "$broken" -eq 0 ] || { echo "ERROR: $run: $broken broken links"; exit 1; }
    echo "$row" | awk -F'\t' -v OFS='\t' -v n="$n" '{$8 = n; print}' >> "$OUT/runs.tsv"
    echo "$run: $n samples"
done

echo
echo "Check the HEAL copy before submitting:"
echo "  grep -n 'snake-EAGLE-RC' $ARM/HEAL/workflow/Snakefile | head -3"
echo "  grep -n 'eagle-rc --ngi' $ARM/snake-EAGLE-RC/workflow/rules/input_functions.smk"
echo "  sed -n '/rule bwa_mem2:/,/wrapper/p' $ARM/snake-EAGLE-RC/workflow/rules/alignment.smk"
