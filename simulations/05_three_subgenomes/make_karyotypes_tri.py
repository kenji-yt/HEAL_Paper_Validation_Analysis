#!/usr/bin/env python3
"""Place homoeologous exchanges and build the karyotypes of the three-subgenome test.

Adapted from make_karyotypes.py (two subgenomes) to any number of subgenomes; standard
karyotypes only (non-overlapping exchanges, no mixed clusters).

Model
-----
A sample has two copies of every chromosome per subgenome: H1 H2, L1 L2, C1 C2 (from H_sub,
L_sub, C_sub); copies within a subgenome are identical. An exchange event replaces an interval
of one or both copies of a recipient subgenome with the homoeologous interval of a donor
subgenome. With subgenomes H, L, C there are 6 donor-recipient pairs x (one or both copies)
= 12 exchange types, e.g. "L1<-H" (3:1:2) or "C1,C2<-L" (2:4:0). The true dosage at a position
is the number of copies carrying each subgenome's sequence, written H:L:C (2:2:2 = balanced).

Karyotypes K1..Kn each get --n-events exchanges, the 12 types in equal shares (in rotation,
shuffled), placed without overlap and at least --spacing apart, with sizes log-uniform between
--min-size and --max-size and a share --terminal-frac at chromosome ends (as in make_karyotypes.py).

Coordinates
-----------
Exchanges are placed in ancestral (root) coordinates and translated into each subgenome through
the AliSim alignment: a breakpoint sits at the same alignment column in every subgenome, so the
junction is exactly homoeologous.

Outputs (in --out-dir)
---------------------
  design/<K>_events.tsv    one row per copy-level event (root coordinates, 0-based half-open)
  design/<K>_segments.tsv  intervals of constant dosage: <S>_copies per subgenome, state H:L:C,
                           and the origin of every copy
  design/<K>_bins.tsv      per-bin mean copies per subgenome, and the state if the whole bin has one
  <D>/<K>/<copy>.fa        the chromosome sets of each sample (H1.fa ... C2.fa), headers chr1..chrN
  <D>/<K>/events_subgenome_coords.tsv   events translated into each subgenome's coordinates

Usage
-----
  python make_karyotypes_tri.py --sim-dir simulate_divergence_repeats_tri \
      --lengths split_and_filter_root_genome/base_freqs.tsv --out-dir karyotypes_tri
  (--design-only writes only the design)
"""
import argparse, glob, math, os, random, re, sys
from collections import defaultdict
import numpy as np

p = argparse.ArgumentParser()
p.add_argument("--sim-dir", required=True)
p.add_argument("--lengths", required=True, help="base_freqs.tsv (uses chrom and len_filtered)")
p.add_argument("--out-dir", required=True)
p.add_argument("--subgenomes", nargs="+", default=["H", "L", "C"])
p.add_argument("--n-karyotypes", type=int, default=2)
p.add_argument("--n-events", type=int, default=36, help="exchanges per karyotype (a multiple of the number of types)")
p.add_argument("--min-size", type=float, default=1e4)
p.add_argument("--max-size", type=float, default=5e6)
p.add_argument("--terminal-frac", type=float, default=0.25)
p.add_argument("--spacing", type=float, default=1e5, help="minimum gap between exchanges")
p.add_argument("--bin", type=int, default=10000)
p.add_argument("--seed", type=int, default=1)
p.add_argument("--D", nargs="*", help="D folders to build (default: all)")
p.add_argument("--design-only", action="store_true")
a = p.parse_args()

SUBS = a.subgenomes
COPIES = [f"{s}{i}" for s in SUBS for i in (1, 2)]
# exchange types: (recipient copies, donor)
TYPES = []
for r in SUBS:
    for dnr in SUBS:
        if dnr != r:
            TYPES.append(((f"{r}1",), dnr))
            TYPES.append(((f"{r}1", f"{r}2"), dnr))
def type_name(t):
    return f"{','.join(t[0])}<-{t[1]}"
if a.n_events % len(TYPES):
    print(f"note: {a.n_events} exchanges are not a multiple of the {len(TYPES)} types; shares will differ by one", file=sys.stderr)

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

def state_of(comp):
    return ":".join(str(sum(v == s for v in comp.values())) for s in SUBS)

def standard(rng):
    events, placed = [], []
    types = [TYPES[i % len(TYPES)] for i in range(a.n_events)]   # equal shares
    rng.shuffle(types)
    for k, t in enumerate(types):
        for _ in range(10000):
            c, s, e = draw_interval(rng, draw_size(rng))
            if free(placed, c, s, e):
                break
        else:
            sys.exit("ERROR: could not place all exchanges; lower --n-events or --max-size")
        placed.append((c, s, e))
        comp = {cp: cp[0] for cp in COPIES}
        for cp in t[0]:
            comp[cp] = t[1]
        for cp in t[0]:
            events.append(dict(event=f"E{k+1:02d}", chrom=c, start=s, end=e, copy=cp, donor=t[1],
                               state=state_of(comp), type=type_name(t),
                               terminal=int(s == 0 or e == lengths[c])))
    return events

def segments(events):
    """Intervals of constant copy composition, with copies per subgenome."""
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
            n = {sg: sum(v == sg for v in comp.values()) for sg in SUBS}
            if out and out[-1][0] == c and out[-1][4] == comp:
                out[-1][2] = e                 # merge with previous identical interval
            else:
                out.append([c, s, e, n, comp])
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
        f.write("event\tchrom\tstart\tend\tsize\tcopy\tdonor\ttype\tstate\tterminal\n")
        for ev in sorted(events, key=lambda x: (ckey(x["chrom"]), x["start"], x["copy"])):
            f.write(f"{ev['event']}\t{ev['chrom']}\t{ev['start']}\t{ev['end']}\t{ev['end']-ev['start']}\t"
                    f"{ev['copy']}\t{ev['donor']}\t{ev['type']}\t{ev['state']}\t{ev['terminal']}\n")
    segs = segments(events)
    with atomic(os.path.join(d, f"{name}_segments.tsv")) as f:
        f.write("chrom\tstart\tend\tsize\t" + "\t".join(f"{s}_copies" for s in SUBS) + "\tstate\t" + "\t".join(COPIES) + "\n")
        for c, s, e, n, comp in segs:
            f.write(f"{c}\t{s}\t{e}\t{e-s}\t" + "\t".join(str(n[x]) for x in SUBS) + "\t" +
                    ":".join(str(n[x]) for x in SUBS) + "\t" + "\t".join(comp[x] for x in COPIES) + "\n")
    with atomic(os.path.join(d, f"{name}_bins.tsv")) as f:
        f.write("chrom\tstart\tend\t" + "\t".join(f"mean_{s}_copies" for s in SUBS) + "\tstate\n")
        by_c = defaultdict(list)
        for sg in segs:
            by_c[sg[0]].append(sg)
        for c in chroms:
            sg = by_c[c]; i = 0
            for bs in range(0, lengths[c], a.bin):
                be = min(bs + a.bin, lengths[c])
                while sg[i][2] <= bs:
                    i += 1
                j, acc, states = i, defaultdict(float), set()
                while j < len(sg) and sg[j][1] < be:
                    ov = min(be, sg[j][2]) - max(bs, sg[j][1])
                    for x in SUBS:
                        acc[x] += ov * sg[j][3][x]
                    states.add(":".join(str(sg[j][3][x]) for x in SUBS)); j += 1
                state = next(iter(states)) if len(states) == 1 else "NA"
                f.write(f"{c}\t{bs}\t{be}\t" + "\t".join(f"{acc[x]/(be-bs):.4f}" for x in SUBS) + f"\t{state}\n")
    return segs

rng = random.Random(a.seed)
designs = {f"K{i+1}": standard(random.Random(rng.random())) for i in range(a.n_karyotypes)}
for name, evs in designs.items():
    segs = write_design(name, evs)
    exch = sum(s[2] - s[1] for s in segs if any(v != 2 for v in s[3].values()))
    by_type = defaultdict(int)
    for ev in evs:
        by_type[ev["type"]] += 1 if ev["copy"].endswith("1") else 0
    print(f"{name}: {len({e['event'] for e in evs})} exchanges, {len(evs)} copy-level events, "
          f"{exch/1e6:.1f} Mb ({100*exch/total:.1f}%) not 2:2:2; per type: " +
          ", ".join(f"{k} {v}" for k, v in sorted(by_type.items())), file=sys.stderr)
if a.design_only:
    sys.exit(0)

# ---------------- build sequences per D ----------------
TIP_ROWS = {"root"} | {f"{s}_sub" for s in SUBS}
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
        missing = TIP_ROWS - set(rows)
        if missing:
            sys.exit(f"ERROR: {D}/{c}: rows {sorted(missing)} missing from the alignment")
        root = np.frombuffer(rows["root"], dtype=np.uint8)
        root_cols = np.flatnonzero(root != GAP)
        if root_cols.size != lengths[c]:
            sys.exit(f"ERROR: {D}/{c}: root row has {root_cols.size} bases, expected {lengths[c]}")
        seq, cum = {}, {}
        for sg in SUBS:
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
                    coord_rows[name].append(f"{ev['event']}\t{c}\t{ev['copy']}\t{ev['donor']}\t" +
                                            "\t".join(f"{off(sg, ev['start'])}\t{off(sg, ev['end'])}" for sg in SUBS) + "\n")
        del rows, seq, cum
        print(f"{D} {c} done", file=sys.stderr)
    for (name, cp), h in handles.items():
        h.close()
        path = os.path.join(a.out_dir, D, name, f"{cp}.fa")
        os.replace(path + ".tmp", path)
    for name in designs:
        with atomic(os.path.join(a.out_dir, D, name, "events_subgenome_coords.tsv")) as f:
            f.write("event\tchrom\tcopy\tdonor\t" + "\t".join(f"{sg}_start\t{sg}_end" for sg in SUBS) + "\n")
            f.writelines(coord_rows[name])
    print(f"{D}: {len(designs)} karyotypes written", file=sys.stderr)
