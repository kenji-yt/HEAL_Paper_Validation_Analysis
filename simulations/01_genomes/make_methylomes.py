#!/usr/bin/env python3
"""Build Mason methylation-level files for every karyotype copy.

Step 1 (once): pool Bismark genome-wide cytosine reports (CX_report) of the progenitor:
  per cytosine, level = sum(methylated) / sum(methylated + unmethylated) over all reports;
  only cytosines with at least --min-cov pooled reads get a level. Positions move to the
  N-filtered ancestral coordinates (removed_N.bed). Saved to <meth-dir>/root_levels.npz.

Step 2 (per D): carry levels into H_sub and L_sub through the AliSim alignment.
  A cytosine in H_sub/L_sub keeps the ancestral level only if the ancestor had a cytosine
  at that alignment column, in the SAME context (CG/CHG/CHH), with a level. Otherwise
  (new cytosine, changed context, low coverage) a level is drawn from the ancestral
  distribution for its context. Then each karyotype copy's track is spliced from the
  H_sub and L_sub tracks with exactly the same pieces as its sequence.

Output per copy: karyotypes/<D>/<K>/<copy>.meth.fa with records <chrom>/TOP (cytosines on
the forward strand) and <chrom>/BOT (cytosines on the reverse strand = G on forward),
encoded as Mason expects (level in steps of 0.0125, '!' = 0 / not a cytosine, '>' skipped).

Usage:
  python make_methylomes.py --cx rep1.CX_report.txt.gz rep2... rep3... \
     --nbed split_and_filter_root_genome/removed_N.bed \
     --lengths split_and_filter_root_genome/base_freqs.tsv \
     --sim-dir simulate_divergence --kary-dir karyotypes --meth-dir methylome [--D D020]
  (--pool-only: only step 1)
"""
import argparse, glob, gzip, os, re, sys
from collections import defaultdict
import numpy as np

p = argparse.ArgumentParser()
p.add_argument("--cx", nargs="+", required=True)
p.add_argument("--nbed", required=True)
p.add_argument("--lengths", required=True)
p.add_argument("--sim-dir", required=True)
p.add_argument("--kary-dir", required=True)
p.add_argument("--meth-dir", required=True)
p.add_argument("--min-cov", type=int, default=5)
p.add_argument("--seed", type=int, default=1)
p.add_argument("--D", nargs="*")
p.add_argument("--pool-only", action="store_true")
a = p.parse_args()

MISSING = 255                    # no level (not covered enough / not a cytosine)
COPIES = ["H1", "H2", "L1", "L2"]
GAP = ord("-")
C_, G_ = ord("C"), ord("G")

def ckey(c):
    m = re.search(r"(\d+)$", c)
    return (int(m.group(1)) if m else 0, c)

len_orig, len_filt = {}, {}
for line in open(a.lengths):
    f = line.split()
    if f[0] != "chrom":
        len_orig[f[0]], len_filt[f[0]] = int(f[1]), int(f[2])
chroms = sorted(len_orig, key=ckey)

def quantise(x):                 # level in [0,1] -> 0..80 (Mason resolution 0.0125)
    return np.rint(np.clip(x, 0, 1) / 0.0125).astype(np.uint8)

# ---------------- step 1: pool the reports ----------------
os.makedirs(a.meth_dir, exist_ok=True)
pooled = os.path.join(a.meth_dir, "root_levels.npz")
if not os.path.exists(pooled):
    meth = {c: {s: np.zeros(len_orig[c], np.int32) for s in "+-"} for c in chroms}
    tot = {c: {s: np.zeros(len_orig[c], np.int32) for s in "+-"} for c in chroms}
    for fn in a.cx:
        n = 0
        with gzip.open(fn, "rt") as fh:
            for line in fh:
                f = line.split("\t", 5)
                c = f[0]
                if c not in meth:
                    continue
                m, u = int(f[3]), int(f[4])
                if m or u:
                    i = int(f[1]) - 1
                    meth[c][f[2]][i] += m
                    tot[c][f[2]][i] += m + u
                n += 1
        print(f"read {n} cytosines from {os.path.basename(fn)}", file=sys.stderr)
    gaps = defaultdict(list)
    for line in open(a.nbed):
        c, s, e = line.split()[:3]
        gaps[c].append((int(s), int(e)))
    arrays, stats = {}, []
    for c in chroms:
        keep = np.ones(len_orig[c], bool)
        for s, e in gaps.get(c, []):
            keep[s:e] = False
        for s, tag in (("+", "top"), ("-", "bot")):
            lv = np.full(len_orig[c], MISSING, np.uint8)
            ok = tot[c][s] >= a.min_cov
            lv[ok] = quantise(meth[c][s][ok] / tot[c][s][ok])
            lv = lv[keep]
            if lv.size != len_filt[c]:
                sys.exit(f"ERROR: {c}: {lv.size} positions after removing gaps, expected {len_filt[c]}")
            arrays[f"{tag}_{c}"] = lv
            stats.append((c, s, int(ok.sum())))
    np.savez_compressed(pooled, **arrays)
    for c, s, k in stats:
        print(f"{c} {s}: {k} cytosines with >= {a.min_cov} pooled reads", file=sys.stderr)
    del meth, tot
root_lv = np.load(pooled)
if a.pool_only:
    sys.exit(0)

# ---------------- helpers ----------------
def contexts(seq):
    """Context codes for each position: forward-strand C (TOP) and G (BOT).
    0 = not a cytosine on that strand, 1 = CG, 2 = CHG, 3 = CHH."""
    n = seq.size
    nxt1 = np.full(n, 0, np.uint8); nxt1[:-1] = seq[1:]
    nxt2 = np.full(n, 0, np.uint8); nxt2[:-2] = seq[2:]
    prv1 = np.full(n, 0, np.uint8); prv1[1:] = seq[:-1]
    prv2 = np.full(n, 0, np.uint8); prv2[2:] = seq[:-2]
    top = np.zeros(n, np.uint8)
    isC = seq == C_
    top[isC] = 3
    top[isC & (nxt2 == G_)] = 2
    top[isC & (nxt1 == G_)] = 1                 # CG overrides
    bot = np.zeros(n, np.uint8)
    isG = seq == G_
    bot[isG] = 3
    bot[isG & (prv2 == C_)] = 2
    bot[isG & (prv1 == C_)] = 1
    return top, bot

def read_rows(path, wanted):
    out, name, chunks = {}, None, []
    with open(path, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if name is not None:
                    out[name] = b"".join(chunks)
                n = line[1:].split()[0].decode()
                name, chunks = (n, []) if n in wanted else (None, [])
            elif name is not None:
                chunks.append(line.strip().upper())
    if name is not None:
        out[name] = b"".join(chunks)
    return out

# ancestral level distribution per context (for sampling)
hist = {k: np.zeros(81) for k in (1, 2, 3)}
D_dirs = sorted(glob.glob(os.path.join(a.sim_dir, "D*")))
first = D_dirs[0]
for c in chroms:
    r = np.frombuffer(read_rows(os.path.join(first, f"{c}.fa"), {"root"})["root"], np.uint8)
    r = r[r != GAP]
    t_ctx, b_ctx = contexts(r)
    for ctx, lv in ((t_ctx, root_lv[f"top_{c}"]), (b_ctx, root_lv[f"bot_{c}"])):
        for k in (1, 2, 3):
            v = lv[(ctx == k) & (lv != MISSING)]
            hist[k] += np.bincount(v, minlength=81)[:81]
prob = {k: hist[k] / hist[k].sum() for k in hist}
for k, nm in ((1, "CG"), (2, "CHG"), (3, "CHH")):
    mean = (np.arange(81) * 0.0125 * prob[k]).sum()
    print(f"ancestral {nm}: {int(hist[k].sum())} cytosines with a level, mean {mean:.3f}", file=sys.stderr)

# Mason character encoding: 0..80 -> '!'.. skipping '>'
ENC = np.array([q + 33 if q + 33 < ord(">") else q + 34 for q in range(81)], np.uint8)

if a.D:
    D_dirs = [d for d in D_dirs if os.path.basename(d) in a.D]
designs = {}
for fn in sorted(glob.glob(os.path.join(a.kary_dir, "design", "*_events.tsv"))):
    K = os.path.basename(fn)[:-len("_events.tsv")]
    designs[K] = [l.rstrip("\n").split("\t") for l in open(fn)][1:]

# ---------------- step 2: per D ----------------
for d_dir in D_dirs:
    D = os.path.basename(d_dir)
    rng = np.random.default_rng([a.seed, int(re.sub(r"\D", "", D) or 0)])
    handles = {}
    for K in designs:
        for cp in COPIES:
            path = os.path.join(a.kary_dir, D, K, f"{cp}.meth.fa")
            handles[(K, cp)] = open(path + ".tmp", "wb")
    inherited = drawn = 0
    for c in chroms:
        rows = read_rows(os.path.join(d_dir, f"{c}.fa"), {"root", "H_sub", "L_sub"})
        root = np.frombuffer(rows["root"], np.uint8)
        root_is = root != GAP
        root_seq = root[root_is]
        r_top_ctx, r_bot_ctx = contexts(root_seq)
        root_pos_of_col = np.cumsum(root_is) - 1           # valid where root_is
        root_cols = np.flatnonzero(root_is)
        track, cum = {}, {}
        for sg in ("H", "L"):
            t = np.frombuffer(rows[f"{sg}_sub"], np.uint8)
            t_is = t != GAP
            seq = t[t_is]
            cols = np.flatnonzero(t_is)
            has_root = root_is[cols]
            rp = np.where(has_root, root_pos_of_col[cols], 0)
            t_top_ctx, t_bot_ctx = contexts(seq)
            out = {}
            for tag, t_ctx, r_ctx in (("top", t_top_ctx, r_top_ctx), ("bot", t_bot_ctx, r_bot_ctx)):
                lv = np.full(seq.size, MISSING, np.uint8)
                anc = root_lv[f"{tag}_{c}"][rp]
                inherit = (t_ctx > 0) & has_root & (r_ctx[rp] == t_ctx) & (anc != MISSING)
                lv[inherit] = anc[inherit]
                inherited += int(inherit.sum())
                for k in (1, 2, 3):
                    need = (t_ctx == k) & ~inherit
                    nk = int(need.sum())
                    if nk:
                        lv[need] = rng.choice(81, size=nk, p=prob[k]).astype(np.uint8)
                        drawn += nk
                lv[t_ctx == 0] = 0                           # not a cytosine on this strand
                out[tag] = lv
            track[sg] = out
            cum[sg] = np.concatenate(([0], np.cumsum(t_is, dtype=np.int64)))
        def off(sg, b):
            col = root_cols[b] if b < root_cols.size else root.size
            return int(cum[sg][col])
        for K, evs in designs.items():
            for cp in COPIES:
                own = cp[0]
                ivs = sorted((int(e[2]), int(e[3]), e[6]) for e in evs if e[1] == c and e[5] == cp)
                for tag, rec in (("top", "TOP"), ("bot", "BOT")):
                    parts, pos = [], 0
                    for s, e, donor in ivs:
                        if s > pos:
                            parts.append(track[own][tag][off(own, pos):off(own, s)])
                        parts.append(track[donor][tag][off(donor, s):off(donor, e)])
                        pos = e
                    parts.append(track[own][tag][off(own, pos):])
                    enc = ENC[np.concatenate(parts)]
                    h = handles[(K, cp)]
                    h.write(f">{c}/{rec}\n".encode())
                    for i in range(0, enc.size, 80):
                        h.write(enc[i:i + 80].tobytes() + b"\n")
        del rows, track
        print(f"{D} {c} done", file=sys.stderr)
    for (K, cp), h in handles.items():
        h.close()
        path = os.path.join(a.kary_dir, D, K, f"{cp}.meth.fa")
        os.replace(path + ".tmp", path)
    print(f"{D}: methylation files written; {inherited} cytosines kept the ancestral level, "
          f"{drawn} drawn from the context distribution", file=sys.stderr)
