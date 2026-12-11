#!/usr/bin/env python3
"""Lift a GFF from the original assembly into every simulated genome.

Two steps:
 1. original assembly -> N-filtered root coordinates, using removed_N.bed
    (genes overlapping a removed gap are dropped);
 2. root -> each simulated genome, through the root row of the AliSim alignments.

A feature start moves to the first surviving base at or after it, an end to the last
surviving base at or before it, so bases inserted inside a feature are included.
A feature whose bases were all deleted in a genome is dropped from that genome
(counted in the summary). Gene IDs are unchanged in every genome, so a gene and its
homoeolog share the same ID. CDS phase is copied unchanged.

Only features on sequences present in the alignments (chr1..chr8) are kept.

Outputs:
  <out_dir>/root_filtered.gff        the annotation in N-filtered root coordinates
  <out_dir>/D*/<tip>.gff             one GFF per simulated genome
  <out_dir>/lift_summary.tsv         features kept / dropped per genome

Usage:
  python lift_gff.py --gff hal.gff --nbed removed_N.bed --sim-dir simulate_divergence \
                     --out-dir genomes [--D D020 D040 ...]
"""
import argparse, glob, os, re, sys
from collections import defaultdict
import numpy as np

TIP = re.compile(r"^[A-Z]_(sub|d\d+)$")

p = argparse.ArgumentParser()
p.add_argument("--gff", required=True)
p.add_argument("--nbed", required=True)
p.add_argument("--sim-dir", required=True)
p.add_argument("--out-dir", required=True)
p.add_argument("--D", nargs="*", help="D folders to process (default: all)")
a = p.parse_args()

# ---------- which chromosomes exist in the simulation ----------
d_dirs = sorted(glob.glob(os.path.join(a.sim_dir, "D*")))
if a.D:
    d_dirs = [d for d in d_dirs if os.path.basename(d) in a.D]
def chrom_key(c):
    m = re.search(r"(\d+)$", c)
    return (int(m.group(1)) if m else 0, c)
chroms = sorted({os.path.basename(f).split(".")[0]
                 for f in glob.glob(os.path.join(d_dirs[0], "chr*.fa"))
                 if not f.endswith(".unaligned.fa")}, key=chrom_key)

# ---------- read GFF (chromosomes only) ----------
rows = []                                   # [seqid, src, type, start, end, score, strand, phase, attr]
for line in open(a.gff):
    if line.startswith("#") or not line.strip():
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) != 9 or f[0] not in chroms:
        continue
    f[3], f[4] = int(f[3]), int(f[4])
    rows.append(f)

def attr(s, key):
    m = re.search(rf"(?:^|;){key}=([^;]+)", s)
    return m.group(1) if m else None

parent_of = {}
for f in rows:
    i = attr(f[8], "ID")
    if i:
        parent_of[i] = attr(f[8], "Parent")
def top(f):                                  # top-level ancestor (the gene) of a feature
    i = attr(f[8], "ID") or attr(f[8], "Parent")
    seen = 0
    while parent_of.get(i) and seen < 10:
        i = parent_of[i].split(",")[0]; seen += 1
    return i
gene_of = [top(f) for f in rows]

# ---------- step 1: original -> N-filtered ----------
gaps = defaultdict(list)                     # 0-based half-open, original coordinates
for line in open(a.nbed):
    c, s, e = line.split()[:3]
    gaps[c].append((int(s), int(e)))
drop_genes = set()
for f, g in zip(rows, gene_of):
    for s0, e0 in gaps.get(f[0], []):
        if f[3] - 1 < e0 and f[4] > s0:     # feature overlaps a removed gap
            drop_genes.add(g)
def shift(c, pos):                           # bases removed before 1-based position pos
    return sum(e0 - s0 for s0, e0 in gaps.get(c, []) if e0 <= pos - 1)
keep = [g not in drop_genes for g in gene_of]
root_rows = []
for f, k in zip(rows, keep):
    if k:
        r = list(f)
        r[3], r[4] = f[3] - shift(f[0], f[3]), f[4] - shift(f[0], f[4])
        root_rows.append(r)
print(f"GFF: {len(rows)} features on {len(chroms)} chromosomes; "
      f"{len(drop_genes)} genes dropped for overlapping removed N stretches", file=sys.stderr)

os.makedirs(a.out_dir, exist_ok=True)
def write_gff(path, rs):
    with open(path, "w") as out:
        out.write("##gff-version 3\n")
        for r in sorted(rs, key=lambda r: chrom_key(r[0])):   # stable: keeps feature order within a chromosome
            out.write("\t".join(map(str, r)) + "\n")
write_gff(os.path.join(a.out_dir, "root_filtered.gff"), root_rows)

by_chrom = defaultdict(list)
for idx, r in enumerate(root_rows):
    by_chrom[r[0]].append(idx)

# ---------- step 2: root -> every tip, per D ----------
def read_rows(path, wanted):
    """Return {name: bytes} for sequences whose (stripped) name passes `wanted`."""
    out, name, chunks = {}, None, []
    with open(path, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if name is not None:
                    out[name] = b"".join(chunks)
                n = line[1:].split()[0].decode()
                name, chunks = (n, []) if wanted(n) else (None, [])
            elif name is not None:
                chunks.append(line.strip().upper())
    if name is not None:
        out[name] = b"".join(chunks)
    return out

summary = open(os.path.join(a.out_dir, "lift_summary.tsv"), "w")
summary.write("D\tgenome\tfeatures_in\tfeatures_lifted\tfeatures_dropped_deleted\n")
GAP = ord("-")
for d_dir in d_dirs:
    D = os.path.basename(d_dir)
    lifted = defaultdict(list)               # tip -> rows
    for c in chroms:
        seqs = read_rows(os.path.join(d_dir, f"{c}.fa"), lambda n: n == "root" or TIP.match(n))
        root = np.frombuffer(seqs.pop("root"), dtype=np.uint8)
        root_cols = np.flatnonzero(root != GAP)          # column of each root base (0-based)
        idxs = by_chrom.get(c, [])
        if not idxs:
            continue
        if root_cols.size < max(root_rows[i][4] for i in idxs):
            sys.exit(f"ERROR: {D}/{c}: root row shorter than the annotation")
        s_col = root_cols[np.array([root_rows[i][3] for i in idxs]) - 1]
        e_col = root_cols[np.array([root_rows[i][4] for i in idxs]) - 1]
        for tip, seq in seqs.items():
            t = np.frombuffer(seq, dtype=np.uint8)
            if t.size != root.size:
                sys.exit(f"ERROR: {D}/{c}: {tip} and root rows differ in length")
            is_base = t != GAP
            cum = np.cumsum(is_base, dtype=np.int64)     # bases up to and including each column
            ts = cum[s_col] + (~is_base[s_col])          # first surviving base at/after start
            te = cum[e_col]                              # last surviving base at/before end
            for i, s, e in zip(idxs, ts, te):
                if s <= e:
                    r = list(root_rows[i]); r[3], r[4] = int(s), int(e)
                    lifted[tip].append(r)
                else:
                    lifted[tip].append(None)             # all bases deleted in this genome
        del seqs
    os.makedirs(os.path.join(a.out_dir, D), exist_ok=True)
    for tip in sorted(lifted):
        rs = [r for r in lifted[tip] if r is not None]
        write_gff(os.path.join(a.out_dir, D, f"{tip}.gff"), rs)
        summary.write(f"{D}\t{tip}\t{len(lifted[tip])}\t{len(rs)}\t{len(lifted[tip]) - len(rs)}\n")
    summary.flush()
    print(f"{D}: lifted into {len(lifted)} genomes", file=sys.stderr)
summary.close()
