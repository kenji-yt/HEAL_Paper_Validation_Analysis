#!/usr/bin/env python3
"""Place homoeologous exchanges and build the polyploid karyotypes.

Model
-----
A sample has four copies of every chromosome: H1, H2 (from H_sub) and L1, L2 (from L_sub);
copies within a subgenome are identical. An exchange event replaces an interval of ONE copy
with the homoeologous interval of the other subgenome. The true dosage at a position is the
number of copies carrying H sequence there (4 = 4:0 ... 0 = 0:4; 2 = balanced 2:2).

Karyotypes
----------
  K0        no exchanges (false-positive control)
  K1..Kn    standard: non-overlapping exchanges, each with one state:
            3:1 = one L copy carries H    4:0 = both L copies carry H
            1:3 = one H copy carries L    0:4 = both H copies carry L
  KM1..KMn  mixed: clusters of overlapping events on different copies, in rotation:
            4:0 nested in 3:1, 0:4 nested in 1:3, cancelled 2:2 inside 3:1/1:3, and random
            2-3 event combinations. The events file's "state" column gives the cluster type.

Coordinates
-----------
Exchanges are placed once, in ancestral (root) coordinates, so every karyotype is identical
across D levels. For each D they are translated into H_sub and L_sub through the AliSim
alignment: a breakpoint sits at the same alignment column in both subgenomes, so the
junction is exactly homoeologous.

Outputs (in --out-dir)
---------------------
  design/<K>_events.tsv    one row per copy-level event (root coordinates, 0-based half-open)
  design/<K>_segments.tsv  intervals of constant true dosage (root coordinates)
  design/<K>_bins.tsv      per-bin true dosage (root coordinates; mean H copies, and the
                           state if the whole bin has one state)
  <D>/<K>/{H1,H2,L1,L2}.fa the four chromosome sets of each sample, headers chr1..chrN
  <D>/<K>/events_subgenome_coords.tsv   events translated into H_sub and L_sub coordinates

Usage
-----
  python make_karyotypes.py --sim-dir simulate_divergence \
      --lengths split_and_filter_root_genome/base_freqs.tsv --out-dir karyotypes
  (add --design-only to write only the design, or --D D020 to build one D level;
   only mixed karyotypes: --n-standard 0 --n-mixed 5)
"""
import argparse, glob, math, os, random, re, sys
from collections import defaultdict
import numpy as np

p = argparse.ArgumentParser()
p.add_argument("--sim-dir", required=True)
p.add_argument("--lengths", required=True, help="base_freqs.tsv (uses chrom and len_filtered)")
p.add_argument("--out-dir", required=True)
p.add_argument("--n-standard", type=int, default=5)
p.add_argument("--n-events", type=int, default=30, help="exchanges per standard karyotype")
p.add_argument("--n-mixed", type=int, default=1, help="number of mixed karyotypes")
p.add_argument("--n-clusters", type=int, default=12, help="overlap clusters per mixed karyotype")
p.add_argument("--min-size", type=float, default=1e4)
p.add_argument("--max-size", type=float, default=5e6)
p.add_argument("--terminal-frac", type=float, default=0.25)
p.add_argument("--spacing", type=float, default=1e5, help="minimum gap between exchanges/clusters")
p.add_argument("--bin", type=int, default=10000)
p.add_argument("--seed", type=int, default=1)
p.add_argument("--D", nargs="*", help="D folders to build (default: all)")
p.add_argument("--design-only", action="store_true")
a = p.parse_args()

COPIES = ["H1", "H2", "L1", "L2"]
STATE_COPIES = {"3:1": ["L1"], "4:0": ["L1", "L2"], "1:3": ["H1"], "0:4": ["H1", "H2"]}

# ---------------- chromosome lengths (root = N-filtered chromosomes) ----------------
lengths = {}
for line in open(a.lengths):
    f = line.split()
    if f[0] == "chrom":
        continue
    lengths[f[0]] = int(f[2])
def ckey(c):
    m = re.search(r"(\d+)$", c)
    return (int(m.group(1)) if m else 0, c)
chroms = sorted(lengths, key=ckey)
total = sum(lengths.values())

# ---------------- design ----------------
def draw_size(rng):
    return int(round(math.exp(rng.uniform(math.log(a.min_size), math.log(a.max_size)))))

def draw_interval(rng, size):
    c = rng.choices(chroms, weights=[lengths[x] for x in chroms])[0]
    L = lengths[c]
    size = min(size, L // 2)
    if rng.random() < a.terminal_frac:
        s = 0 if rng.random() < 0.5 else L - size
    else:
        s = rng.randrange(1, L - size)       # strictly interior: never touches an end
    return c, s, s + size

def free(placed, c, s, e):
    return all(not (s < pe + a.spacing and e > ps - a.spacing) for pc, ps, pe in placed if pc == c)

def standard(rng):
    events, placed = [], []
    states = [list(STATE_COPIES)[i % 4] for i in range(a.n_events)]   # equal shares
    rng.shuffle(states)
    for k, st in enumerate(states):
        for _ in range(10000):
            c, s, e = draw_interval(rng, draw_size(rng))
            if free(placed, c, s, e):
                break
        else:
            sys.exit("ERROR: could not place all exchanges; lower --n-events or --max-size")
        placed.append((c, s, e))
        donor = "H" if st in ("3:1", "4:0") else "L"
        for cp in STATE_COPIES[st]:
            events.append(dict(event=f"E{k+1:02d}", chrom=c, start=s, end=e, copy=cp, donor=donor,
                               state=st, terminal=int(s == 0 or e == lengths[c])))
    return events

def mixed(rng):
    """Clusters of overlapping events on different copies. A whole cluster (all its events)
    is kept clear of every other cluster, so no copy ever carries two overlapping events."""
    events, placed = [], []
    for k in range(a.n_clusters):
        # Cluster types in rotation, so every combination is represented:
        #   L-double: H on L1 over the base, H on L2 over part of it -> 4:0 within 3:1
        #   H-double: L on H1, L on H2                               -> 0:4 within 1:3
        #   cancel:   H on an L copy, L on an H copy                 -> 2:2 within 3:1 / 1:3
        #   random:   2-3 events on randomly chosen copies
        kind = ["L-double", "H-double", "cancel", "random"][k % 4]
        for _ in range(10000):
            if kind == "L-double":
                used = rng.sample(["L1", "L2"], 2)
            elif kind == "H-double":
                used = rng.sample(["H1", "H2"], 2)
            elif kind == "cancel":
                used = [rng.choice(["L1", "L2"]), rng.choice(["H1", "H2"])]
                rng.shuffle(used)
            else:
                used = rng.sample(COPIES, rng.choice([2, 3]))
            size = int(round(math.exp(rng.uniform(math.log(max(a.min_size, 1e5)), math.log(a.max_size)))))
            c, s, e = draw_interval(rng, size)
            ivs = []
            for j, cp in enumerate(used):
                if j == 0:
                    es, ee = s, e
                else:                              # overlap the base: nested or offset
                    L = e - s
                    sub = max(int(a.min_size), int(L * rng.uniform(0.2, 0.8)))
                    if rng.random() < 0.5:
                        es = rng.randrange(s, e - sub + 1); ee = es + sub          # nested
                    else:
                        es = rng.randrange(s + L // 4, s + 3 * L // 4)            # extends past the end
                        ee = min(es + sub + L // 2, lengths[c])
                ivs.append((cp, es, ee))
            span_s, span_e = min(x[1] for x in ivs), max(x[2] for x in ivs)
            if free(placed, c, span_s, span_e):
                break
        else:
            sys.exit("ERROR: could not place all clusters; lower --n-clusters or --max-size")
        placed.append((c, span_s, span_e))
        for j, (cp, es, ee) in enumerate(ivs):
            donor = "L" if cp.startswith("H") else "H"
            events.append(dict(event=f"C{k+1:02d}{'abc'[j]}", chrom=c, start=es, end=ee, copy=cp,
                               donor=donor, state=kind, terminal=int(es == 0 or ee == lengths[c])))
    return events

def segments(events):
    """Intervals of constant copy composition, with H dosage."""
    out = []
    by_c = defaultdict(list)
    for ev in events:
        by_c[ev["chrom"]].append(ev)
    for c in chroms:
        evs = by_c.get(c, [])
        pts = sorted({0, lengths[c]} | {ev["start"] for ev in evs} | {ev["end"] for ev in evs})
        for s, e in zip(pts[:-1], pts[1:]):
            comp = {cp: cp[0] for cp in COPIES}
            for ev in evs:
                if ev["start"] <= s and ev["end"] >= e:
                    comp[ev["copy"]] = ev["donor"]
            h = sum(v == "H" for v in comp.values())
            if out and out[-1][0] == c and out[-1][3] == h and out[-1][4] == comp:
                out[-1][2] = e                 # merge with previous identical interval
            else:
                out.append([c, s, e, h, comp])
    return out

def check_no_copy_overlap(name, events):
    by = defaultdict(list)
    for ev in events:
        by[(ev["chrom"], ev["copy"])].append((ev["start"], ev["end"]))
    for key, ivs in by.items():
        ivs.sort()
        for (s1, e1), (s2, e2) in zip(ivs, ivs[1:]):
            if s2 < e1:
                sys.exit(f"ERROR: {name}: overlapping events on {key}")

class atomic:
    """Write to a private temp file, then rename into place (safe for parallel runs)."""
    def __init__(self, path): self.path, self.tmp = path, f"{path}.tmp{os.getpid()}"
    def __enter__(self): self.f = open(self.tmp, "w"); return self.f
    def __exit__(self, *exc): self.f.close(); os.replace(self.tmp, self.path)

def write_design(name, events):
    check_no_copy_overlap(name, events)
    d = os.path.join(a.out_dir, "design")
    os.makedirs(d, exist_ok=True)
    with atomic(os.path.join(d, f"{name}_events.tsv")) as f:
        f.write("event\tchrom\tstart\tend\tsize\tcopy\tdonor\tstate\tterminal\n")
        for ev in sorted(events, key=lambda x: (ckey(x["chrom"]), x["start"], x["copy"])):
            f.write(f"{ev['event']}\t{ev['chrom']}\t{ev['start']}\t{ev['end']}\t{ev['end']-ev['start']}\t"
                    f"{ev['copy']}\t{ev['donor']}\t{ev['state']}\t{ev['terminal']}\n")
    segs = segments(events)
    with atomic(os.path.join(d, f"{name}_segments.tsv")) as f:
        f.write("chrom\tstart\tend\tsize\tH_copies\tstate\tH1\tH2\tL1\tL2\n")
        for c, s, e, h, comp in segs:
            f.write(f"{c}\t{s}\t{e}\t{e-s}\t{h}\t{h}:{4-h}\t" + "\t".join(comp[x] for x in COPIES) + "\n")
    with atomic(os.path.join(d, f"{name}_bins.tsv")) as f:
        f.write("chrom\tstart\tend\tmean_H_copies\tstate\n")
        by_c = defaultdict(list)
        for sg in segs:
            by_c[sg[0]].append(sg)
        for c in chroms:
            sg = by_c[c]; i = 0
            for bs in range(0, lengths[c], a.bin):
                be = min(bs + a.bin, lengths[c])
                while sg[i][2] <= bs:
                    i += 1
                j, acc, hs = i, 0.0, set()
                while j < len(sg) and sg[j][1] < be:
                    ov = min(be, sg[j][2]) - max(bs, sg[j][1])
                    acc += ov * sg[j][3]; hs.add(sg[j][3]); j += 1
                h = list(hs)
                state = f"{h[0]}:{4-h[0]}" if len(h) == 1 else "NA"
                f.write(f"{c}\t{bs}\t{be}\t{acc/(be-bs):.4f}\t{state}\n")
    return segs

rng = random.Random(a.seed)
designs = {"K0": []}
for i in range(a.n_standard):
    designs[f"K{i+1}"] = standard(random.Random(rng.random()))
for i in range(a.n_mixed):
    designs[f"KM{i+1}"] = mixed(random.Random(rng.random()))
for name, evs in designs.items():
    segs = write_design(name, evs)
    exch = sum(s[2] - s[1] for s in segs if s[3] != 2)
    print(f"{name}: {len({e['event'] for e in evs})} exchanges, {len(evs)} copy-level events, "
          f"{exch/1e6:.1f} Mb ({100*exch/total:.1f}%) not 2:2", file=sys.stderr)
if a.design_only:
    sys.exit(0)

# ---------------- build sequences per D ----------------
TIP_ROWS = {"root", "H_sub", "L_sub"}
def read_rows(path):
    out, name, chunks = {}, None, []
    with open(path, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if name is not None:
                    out[name] = b"".join(chunks)
                n = line[1:].split()[0].decode()
                name, chunks = (n, []) if n in TIP_ROWS else (None, [])
            elif name is not None:
                chunks.append(line.strip().upper())
    if name is not None:
        out[name] = b"".join(chunks)
    return out

GAP = ord("-")
d_dirs = sorted(glob.glob(os.path.join(a.sim_dir, "D*")))
if a.D:
    d_dirs = [d for d in d_dirs if os.path.basename(d) in a.D]
for d_dir in d_dirs:
    D = os.path.basename(d_dir)
    handles = {}
    for name in designs:
        od = os.path.join(a.out_dir, D, name)
        os.makedirs(od, exist_ok=True)
        for cp in COPIES:
            handles[(name, cp)] = open(os.path.join(od, f"{cp}.fa.tmp"), "w")
    coord_rows = defaultdict(list)
    for c in chroms:
        rows = read_rows(os.path.join(d_dir, f"{c}.fa"))
        root = np.frombuffer(rows["root"], dtype=np.uint8)
        root_cols = np.flatnonzero(root != GAP)
        if root_cols.size != lengths[c]:
            sys.exit(f"ERROR: {D}/{c}: root row has {root_cols.size} bases, expected {lengths[c]}")
        seq, cum = {}, {}
        for sg in ("H", "L"):
            t = np.frombuffer(rows[f"{sg}_sub"], dtype=np.uint8)
            is_base = t != GAP
            seq[sg] = t[is_base].tobytes().decode()
            cum[sg] = np.concatenate(([0], np.cumsum(is_base, dtype=np.int64)))  # bases before column i
        def off(sg, b):                      # subgenome offset of root boundary b (0..len)
            col = root_cols[b] if b < root_cols.size else root.size
            return int(cum[sg][col])
        for name, evs in designs.items():
            for cp in COPIES:
                own = cp[0]
                ivs = sorted((ev["start"], ev["end"], ev["donor"]) for ev in evs
                             if ev["chrom"] == c and ev["copy"] == cp)
                parts, pos = [], 0
                for s, e, donor in ivs:
                    if s > pos:
                        parts.append(seq[own][off(own, pos):off(own, s)])
                    parts.append(seq[donor][off(donor, s):off(donor, e)])
                    pos = e
                parts.append(seq[own][off(own, pos):])
                s_all = "".join(parts)
                h = handles[(name, cp)]
                h.write(f">{c}\n")
                for i in range(0, len(s_all), 80):
                    h.write(s_all[i:i + 80] + "\n")
            for ev in evs:
                if ev["chrom"] == c:
                    coord_rows[name].append(f"{ev['event']}\t{c}\t{ev['copy']}\t{ev['donor']}\t"
                                            f"{off('H', ev['start'])}\t{off('H', ev['end'])}\t"
                                            f"{off('L', ev['start'])}\t{off('L', ev['end'])}\n")
        del rows, seq, cum
        print(f"{D} {c} done", file=sys.stderr)
    for (name, cp), h in handles.items():
        h.close()
        path = os.path.join(a.out_dir, D, name, f"{cp}.fa")
        os.replace(path + ".tmp", path)
    for name in designs:
        with atomic(os.path.join(a.out_dir, D, name, "events_subgenome_coords.tsv")) as f:
            f.write("event\tchrom\tcopy\tdonor\tH_start\tH_end\tL_start\tL_end\n")
            f.writelines(coord_rows[name])
    print(f"{D}: {len(designs)} karyotypes written", file=sys.stderr)
