import sys, re, gzip
from collections import Counter

op = gzip.open if sys.argv[1].endswith(".gz") else open
name, seq = None, []

def report(name, s):
    s_up = s.upper()
    c = Counter(s_up)
    acgt = sum(c[b] for b in "ACGT")
    freqs = "/".join(f"{c[b]/acgt:.4f}" for b in "ACGT")
    nruns = [len(m) for m in re.findall(r"N+", s_up)]
    other = {k: v for k, v in c.items() if k not in "ACGTN"}
    lower = sum(ch.islower() for ch in s)
    print(f"{name}\tlen={len(s)}\tF={freqs}\tN={c['N']}\tNruns={len(nruns)}"
          f"\tmaxNrun={max(nruns, default=0)}\tlowercase={lower}\tother={other}")

with op(sys.argv[1], "rt") as f:
    for line in f:
        line = line.rstrip()
        if line.startswith(">"):
            if name: report(name, "".join(seq))
            name, seq = line[1:].split()[0], []
        else:
            seq.append(line)
    if name: report(name, "".join(seq))
