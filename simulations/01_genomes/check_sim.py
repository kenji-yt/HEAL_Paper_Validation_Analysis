#!/usr/bin/env python3
"""Check an AliSim run against its design.

Usage: python check_sim.py <alignment.fa> <D> [<D_outer> <outer lineage>]
  e.g. python check_sim.py chr4_D200.fa 0.20
       python check_sim.py chr4.fa 0.10 0.15 C     (nested tree: H-L at 0.10, C at 0.15 from both)

For every pair of tips: realised proportion of differing sites (p, over columns
where both have a base), transition/transversion ratio, indel events per kb,
and the designed distance (expected substitutions per site).
Also prints GC per tip. p falls below the design at high values because of
repeated substitutions at the same site.
"""
import sys, itertools, re
from itertools import groupby

aln_file, D = sys.argv[1], float(sys.argv[2])
D_outer = float(sys.argv[3]) if len(sys.argv) > 4 else None
OUTER = sys.argv[4] if len(sys.argv) > 4 else None

seqs, name = {}, None
with open(aln_file) as f:
    for line in f:
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]; seqs[name] = []
        else:
            seqs[name].append(line.upper())
seqs = {k: "".join(v) for k, v in seqs.items()}
tips = sorted(k for k in seqs if re.match(r"^[A-Z]_(sub|d\d+)$", k))  # tips only, not internal nodes
print("sequences in file:", list(seqs))

def level(t):                      # H_sub -> 0 ; H_d009 -> 0.009
    return 0.0 if t.endswith("_sub") else int(t.split("_d")[1]) / 1000

def design(a, b):
    if a[0] != b[0]:
        if OUTER is not None and OUTER in (a[0], b[0]):
            return D_outer         # outer lineage against an inner one
        return D                   # different lineages
    return max(level(a), level(b)) # same lineage

print("\ntip\tlength\tGC")
for t in tips:
    u = seqs[t].replace("-", "")
    print(f"{t}\t{len(u)}\t{(u.count('G') + u.count('C')) / len(u):.4f}")

TS = {("A","G"),("G","A"),("C","T"),("T","C")}
print("\ntip_a\ttip_b\tdesign\tp\tts/tv\tindel_events_per_kb")
for a, b in itertools.combinations(tips, 2):
    both = mism = ts = 0
    state = []
    for x, y in zip(seqs[a], seqs[b]):
        if x != "-" and y != "-":
            both += 1
            if x != y:
                mism += 1; ts += (x, y) in TS
            state.append(0)
        elif x == "-" and y == "-":
            continue
        else:
            state.append(1 if x == "-" else 2)
    events = sum(1 for k, _ in groupby(state) if k != 0)
    tv = mism - ts
    print(f"{a}\t{b}\t{design(a, b):.3f}\t{mism / both:.5f}\t"
          f"{ts / tv if tv else float('nan'):.2f}\t{1000 * events / both:.3f}")
