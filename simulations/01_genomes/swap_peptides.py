#!/usr/bin/env python3
"""Replace the peptides snake-GENESPACE translated from simulated genomes with the
ancestral (root) peptides, before GENESPACE runs.

Run HEAL until the GENESPACE input is parsed, run this, then let HEAL continue:
  snakemake ... --until genespace_parse_genespace_input
  python swap_peptides.py <root_peptide.fa> <HEAL_dir>/results/genespace/run_dir
  snakemake ...                                  # continues with GENESPACE and the rest

For every <run_dir>/bed/<progenitor>.bed, writes <run_dir>/peptide/<progenitor>.fa
containing the root peptide of each gene listed in that BED (same gene names, so BED
and peptide still match). The translated file is moved to <run_dir>/../peptide_translated/
(outside the GENESPACE folder, so GENESPACE never sees it).
Genes in the BED with no root peptide are reported; that should be zero.
"""
import sys, os, glob

root_fa, run_dir = sys.argv[1], sys.argv[2]

root = {}
name = None
for line in open(root_fa):
    line = line.rstrip("\n")
    if line.startswith(">"):
        name = line[1:].split()[0]; root[name] = []
    elif name:
        root[name].append(line)
root = {k: "".join(v) for k, v in root.items()}
print(f"root peptides: {len(root)}")

beds = sorted(glob.glob(os.path.join(run_dir, "bed", "*.bed")))
if not beds:
    sys.exit(f"ERROR: no BED files in {run_dir}/bed")
keep_dir = os.path.join(os.path.dirname(os.path.normpath(run_dir)), "peptide_translated")
os.makedirs(keep_dir, exist_ok=True)
for bed in beds:
    prog = os.path.basename(bed)[:-4]
    genes = [l.split("\t")[3].strip() for l in open(bed) if l.strip()]
    pep = os.path.join(run_dir, "peptide", f"{prog}.fa")
    kept = os.path.join(keep_dir, f"{prog}.fa")
    if os.path.exists(pep) and not os.path.exists(kept):
        os.rename(pep, kept)                 # keep the translated version once, outside run_dir
    missing = 0
    with open(pep, "w") as out:
        for g in genes:
            s = root.get(g)
            if s is None:
                missing += 1; continue
            out.write(f">{g}\n")
            for i in range(0, len(s), 60):
                out.write(s[i:i + 60] + "\n")
    print(f"{prog}: {len(genes) - missing} peptides written, {missing} genes without a root peptide")
