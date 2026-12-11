#!/usr/bin/env python3
"""Write one AliSim tree per subgenome divergence D.

Each lineage (H, L) carries its subgenome tip plus one reference tip per
reference divergence d < D. A reference at level d attaches d/2 below the
subgenome, with a branch of d/2, so:
  sub-ref (same lineage) = d
  any H tip - any L tip   = D   (all tips are D/2 from the root)
Branch lengths are expected substitutions per site.
Internal nodes are named (H_n004 = junction where H_d004 attaches; root).
"""
import argparse

p = argparse.ArgumentParser()
p.add_argument("--D", type=float, nargs="+", default=[0.02, 0.04, 0.06, 0.10, 0.15, 0.20])
p.add_argument("--d", type=float, nargs="+", default=[0.004, 0.009, 0.02, 0.044])
p.add_argument("--outdir", default=".")
a = p.parse_args()

def tag(x):                       # 0.004 -> "004", 0.15 -> "150" (thousandths)
    return f"{round(x * 1000):03d}"

def lineage(prefix, levels):
    """Ladder: subgenome at the top, each reference attached d/2 further down."""
    node, depth = f"{prefix}_sub", 0.0
    for i, d in enumerate(levels):
        x = d / 2
        stem = x if i == 0 else x - depth           # branch from the previous junction down to this one
        node = f"({node}:{stem:.6f},{prefix}_d{tag(d)}:{x:.6f}){prefix}_n{tag(d)}"
        depth = x
    return node, depth

with open(f"{a.outdir}/trees.tsv", "w") as tsv:
    tsv.write("D\ttree_file\treference_levels\n")
    for D in a.D:
        levels = sorted(d for d in a.d if d < D)
        h, dh = lineage("H", levels)
        l, dl = lineage("L", levels)
        if not levels:                               # no references: tips are the subgenomes themselves
            h, l = "H_sub", "L_sub"
        nwk = f"({h}:{D / 2 - dh:.6f},{l}:{D / 2 - dl:.6f})root;"
        fn = f"tree_D{tag(D)}.nwk"
        with open(f"{a.outdir}/{fn}", "w") as f:
            f.write(nwk + "\n")
        tsv.write(f"{D}\t{fn}\t{','.join(str(d) for d in levels)}\n")
