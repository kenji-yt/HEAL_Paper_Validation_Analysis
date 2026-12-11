#!/usr/bin/env python3
"""Write the AliSim tree for the three-subgenome test: a nested tree.

H and L diverge by D_inner; C diverges from both by D_outer (D_outer > D_inner):
  ((H_lineage, L_lineage)HL, C_lineage)root
The tree is ultrametric: every subgenome is D_outer/2 from the root, so
  H-L = D_inner,  H-C = L-C = D_outer.
Each lineage carries its subgenome tip plus one reference tip per reference divergence d,
attached exactly as in make_trees.py (a reference at level d sits d/2 below its subgenome,
on a branch of d/2, so subgenome-reference = d).
Branch lengths are expected substitutions per site.

Writes <outdir>/trees.tsv and <outdir>/tree_<tag>.nwk, tag = D<inner>x<outer> in thousandths
(e.g. D100x150), so downstream scripts that look for D* folders find it.

Usage: python make_trees_tri.py --D_inner 0.10 --D_outer 0.15 --d 0.009 --outdir make_trees_tri
"""
import argparse, os

p = argparse.ArgumentParser()
p.add_argument("--D_inner", type=float, default=0.10, help="divergence between H and L")
p.add_argument("--D_outer", type=float, default=0.15, help="divergence between C and each of H and L")
p.add_argument("--d", type=float, nargs="+", default=[0.009])
p.add_argument("--outdir", default=".")
a = p.parse_args()
if a.D_outer <= a.D_inner:
    raise SystemExit("D_outer must be larger than D_inner")

def tag(x):                       # 0.004 -> "004", 0.15 -> "150" (thousandths)
    return f"{round(x * 1000):03d}"

def lineage(prefix, levels):
    """Ladder: subgenome at the top, each reference attached d/2 further down (as in make_trees.py)."""
    node, depth = f"{prefix}_sub", 0.0
    for i, d in enumerate(levels):
        x = d / 2
        stem = x if i == 0 else x - depth
        node = f"({node}:{stem:.6f},{prefix}_d{tag(d)}:{x:.6f}){prefix}_n{tag(d)}"
        depth = x
    return node, depth

levels = sorted(d for d in a.d if d < a.D_inner)
h, dh = lineage("H", levels)
l, dl = lineage("L", levels)
c, dc = lineage("C", levels)
# depths below the root: subgenomes at T = D_outer/2; the H-L split at T - D_inner/2
T = a.D_outer / 2
hl = f"({h}:{a.D_inner / 2 - dh:.6f},{l}:{a.D_inner / 2 - dl:.6f})HL"
nwk = f"({hl}:{T - a.D_inner / 2:.6f},{c}:{T - dc:.6f})root;"

os.makedirs(a.outdir, exist_ok=True)
fn = f"tree_D{tag(a.D_inner)}x{tag(a.D_outer)}.nwk"
with open(os.path.join(a.outdir, fn), "w") as f:
    f.write(nwk + "\n")
with open(os.path.join(a.outdir, "trees.tsv"), "w") as tsv:
    tsv.write("D\ttree_file\treference_levels\n")
    tsv.write(f"{a.D_inner}x{a.D_outer}\t{fn}\t{','.join(str(d) for d in levels)}\n")
print(nwk)
