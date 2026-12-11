#!/usr/bin/env python3
"""Restore the ancestor's repeats in every simulated genome.

Repeats: every ancestral position covered by a k-mer (default 150, HEAL's read length)
that occurs more than once in the ancestral genome, from a GenMap bedgraph computed on
the ancestral genome with HEAL's settings (-K 150 -E 0; value < 1 = k-mer not unique).

In every AliSim alignment (all rows: tips, internal nodes, root):
  - at repeat positions, every genome gets the ancestral base (substitutions and
    deletions there are undone);
  - insertion columns lying strictly inside a repeat interval are removed.
So repeat copies are as similar to each other as in the real genome, and identical in
all simulated genomes. The ancestral row is unchanged, so anything defined in ancestral
coordinates (exchange design, annotation, methylome) stays valid.

Writes <out-dir>/D*/chrN.fa (alignment, all rows) and chrN.unaligned.fa (tips, no gaps),
the same layout as AliSim's output, plus <out-dir>/repeat_mask_summary.tsv.

Usage:
  python restore_repeats.py --sim-dir simulate_divergence --bedgraph root.genmap.bedgraph \
      --out-dir simulate_divergence_repeats [--kmer 150] [--D D020 ...]
"""
import argparse, glob, os, re, sys
from collections import defaultdict
import numpy as np

p = argparse.ArgumentParser()
p.add_argument("--sim-dir", required=True)
p.add_argument("--bedgraph", required=True)
p.add_argument("--out-dir", required=True)
p.add_argument("--kmer", type=int, default=150)
p.add_argument("--D", nargs="*")
a = p.parse_args()

TIP = re.compile(r"^[A-Z]_(sub|d\d+)$")
GAP = ord("-")

# ---- repeat intervals in ancestral coordinates: k-mer starts with value < 1 cover [s, s+k) ----
starts = defaultdict(list)
for line in open(a.bedgraph):
    f = line.split()
    if len(f) < 4 or f[0].startswith(("track", "#")):
        continue
    if float(f[3]) < 1.0:
        starts[f[0]].append((int(f[1]), int(f[2])))

def read_aln(path):
    names, seqs, chunks, name = [], [], [], None
    with open(path, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if name is not None:
                    names.append(name); seqs.append(b"".join(chunks))
                name, chunks = line[1:].split()[0].decode(), []
            else:
                chunks.append(line.strip().upper())
    if name is not None:
        names.append(name); seqs.append(b"".join(chunks))
    return names, seqs

def write_fa(fh, name, seq_bytes):
    fh.write(f">{name}\n".encode())
    for i in range(0, len(seq_bytes), 80):
        fh.write(seq_bytes[i:i + 80] + b"\n")

d_dirs = sorted(glob.glob(os.path.join(a.sim_dir, "D*")))
if a.D:
    d_dirs = [d for d in d_dirs if os.path.basename(d) in a.D]
os.makedirs(a.out_dir, exist_ok=True)
summary = []
for d_dir in d_dirs:
    D = os.path.basename(d_dir)
    od = os.path.join(a.out_dir, D)
    os.makedirs(od, exist_ok=True)
    chrom_files = sorted(f for f in glob.glob(os.path.join(d_dir, "chr*.fa")) if not f.endswith(".unaligned.fa"))
    for fn in chrom_files:
        c = os.path.basename(fn)[:-3]
        names, seqs = read_aln(fn)
        rows = [np.frombuffer(s, np.uint8).copy() for s in seqs]
        root = rows[names.index("root")]
        root_is = root != GAP
        root_cols = np.flatnonzero(root_is)
        n_root = root_cols.size
        # repeat mask over ancestral positions
        mask = np.zeros(n_root + 1, np.int32)
        for s, e in starts.get(c, []):
            lo, hi = s, min(e - 1 + a.kmer, n_root)
            if lo < hi:
                mask[lo] += 1; mask[hi] -= 1
        rep = np.cumsum(mask)[:n_root] > 0
        # columns: repeat root columns, and insertion columns strictly inside a repeat interval
        root_idx = np.cumsum(root_is) - 1                    # last root position at or before column
        prev_rep = np.zeros(root.size, bool)
        next_rep = np.zeros(root.size, bool)
        ok_prev = root_idx >= 0
        prev_rep[ok_prev] = rep[root_idx[ok_prev]]
        nxt = root_idx + 1
        ok_next = nxt < n_root
        next_rep[ok_next] = rep[nxt[ok_next]]
        rep_cols = np.zeros(root.size, bool)
        rep_cols[root_cols[rep]] = True
        ins_inside = ~root_is & prev_rep & next_rep
        for r in rows:
            r[rep_cols] = root[rep_cols]
            r[ins_inside] = GAP
        keep = np.zeros(root.size, bool)                    # drop columns now empty in every row
        for r in rows:
            keep |= r != GAP
        with open(os.path.join(od, f"{c}.fa.tmp"), "wb") as fa, \
             open(os.path.join(od, f"{c}.unaligned.fa.tmp"), "wb") as un:
            for n, r in zip(names, rows):
                r = r[keep]
                write_fa(fa, n, r.tobytes())
                if TIP.match(n):
                    write_fa(un, n, r[r != GAP].tobytes())
        os.replace(os.path.join(od, f"{c}.fa.tmp"), os.path.join(od, f"{c}.fa"))
        os.replace(os.path.join(od, f"{c}.unaligned.fa.tmp"), os.path.join(od, f"{c}.unaligned.fa"))
        summary.append((D, c, n_root, int(rep.sum()), int(ins_inside.sum())))
        print(f"{D} {c}: {rep.sum()/n_root:.1%} of ancestral positions are repeat; "
              f"{ins_inside.sum()} insertion columns inside repeats removed", file=sys.stderr)
with open(os.path.join(a.out_dir, f"repeat_mask_summary{'_' + '_'.join(a.D) if a.D else ''}.tsv"), "w") as f:
    f.write("D\tchrom\tancestral_length\trepeat_positions\tinsertion_columns_removed\n")
    for row in summary:
        f.write("\t".join(map(str, row)) + "\n")
