#!/usr/bin/env python3
"""Define every HEAL run of the benchmark and build its input folder.

Equal-reference runs: for each D level and protocol, one run per reference distance
(both references at the same distance), with all samples (6 karyotypes x 5 coverages).
Unequal-reference runs: one reference at d009, the other at each other distance, in both
directions, with the 10x samples only.

Writes heal_runs/runs.tsv (one row per run; row i = SLURM array index i) and, per run,
heal_runs/<run>/<PROT>/polyploids/<sample>/<sample>_R1/R2.fastq.gz   (links to reads/)
heal_runs/<run>/<PROT>/subgenomes/<H ref>/ and <L ref>/               (links to genomes/)

Run from BMC_simulations:  python make_heal_runs.py
"""
import os, sys

BASE = os.getcwd()
DS = {"D020": 0.02, "D040": 0.04, "D060": 0.06, "D100": 0.10, "D150": 0.15, "D200": 0.20}
LEVELS = {"sub": 0.0, "d004": 0.004, "d009": 0.009, "d020": 0.02, "d044": 0.044}
KARYOTYPES = ["K0", "KM1", "KM2", "KM3", "KM4", "KM5"]
COVERAGES = [20, 10, 5, 2]
UNEQUAL_COV = [10]
FIXED = "d009"
PROTS = ["DNA", "WGBS"]

def link(src, dst):
    if not os.path.exists(src):
        return False
    if os.path.islink(dst) or os.path.exists(dst):
        os.remove(dst)
    os.symlink(src, dst)
    return True

runs = []
for kind in ("equal", "unequal"):
    for D, dval in DS.items():
        levels = [l for l, v in LEVELS.items() if v < dval]
        if kind == "equal":
            pairs = [(l, l) for l in levels]
            covs = COVERAGES
        else:
            others = [l for l in levels if l != FIXED]
            pairs = [(FIXED, o) for o in others] + [(o, FIXED) for o in others]
            covs = UNEQUAL_COV
        for prot in PROTS:
            for hl, ll in pairs:
                runs.append((kind, D, prot, hl, ll, covs))

missing = 0
os.makedirs("heal_runs", exist_ok=True)
with open("heal_runs/runs.tsv", "w") as out:
    out.write("index\trun\ttype\tD\tprotocol\tH_reference\tL_reference\tn_samples\n")
    for i, (kind, D, prot, hl, ll, covs) in enumerate(runs):
        href, lref = f"H_{hl}", f"L_{ll}"
        run = f"{D}_{prot}_{href}_{lref}"
        inp = os.path.join(BASE, "heal_runs", run, prot)
        # references
        for ref in (href, lref):
            d = os.path.join(inp, "subgenomes", ref)
            os.makedirs(d, exist_ok=True)
            for ext in ("fa", "gff"):
                if not link(os.path.join(BASE, "genomes", D, f"{ref}.{ext}"), os.path.join(d, f"{ref}.{ext}")):
                    print(f"missing genomes/{D}/{ref}.{ext}", file=sys.stderr); missing += 1
        # samples
        n = 0
        for K in KARYOTYPES:
            for cov in covs:
                s = f"{D}_{K}_{cov}x"
                d = os.path.join(inp, "polyploids", s)
                os.makedirs(d, exist_ok=True)
                for r in ("R1", "R2"):
                    if not link(os.path.join(BASE, "reads", D, prot, f"{s}_{r}.fastq.gz"), os.path.join(d, f"{s}_{r}.fastq.gz")):
                        missing += 1
                n += 1
        out.write(f"{i}\t{run}\t{kind}\t{D}\t{prot}\t{href}\t{lref}\t{n}\n")

eq = sum(r[0] == "equal" for r in runs)
print(f"{len(runs)} runs: {eq} equal-reference (array indices 0-{eq-1}), "
      f"{len(runs)-eq} unequal-reference ({eq}-{len(runs)-1}); "
      f"{missing} input files not found yet", file=sys.stderr)
