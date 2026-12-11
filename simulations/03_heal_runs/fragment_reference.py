#!/usr/bin/env python3
"""Break a chromosome-level assembly into contigs at random positions, to a target contig N50.

Breakpoints are placed uniformly at random along each chromosome (a Poisson process), so contig
lengths are approximately exponential. The breakpoint rate is searched so that the contig N50 of the
whole assembly comes closest to the target; the search is deterministic for a given seed.
Contigs shorter than --min_contig are avoided by dropping breakpoints closer than that to the previous
one or to the chromosome end. No sequence is removed: every base of the input is in exactly one contig.

The GFF3 annotation is rewritten to contig coordinates. A gene whose span crosses a breakpoint is dropped
together with all its child features (mRNA, exon, CDS, ...), as a gene cut by an assembly break would be.

Usage:
  python fragment_reference.py --fasta H_d009.fa --gff H_d009.gff --n50 10000000 --seed 1 --out_prefix out/H_d009
Writes:
  <out_prefix>.fa             fragmented assembly (contigs named <chromosome>_ctg<0001...>, in original order)
  <out_prefix>.gff            annotation in contig coordinates
  <out_prefix>_contigs.tsv    contig, chromosome, start, end (1-based, inclusive, original coordinates), length
  <out_prefix>_summary.tsv    target and achieved N50, number of contigs, genes kept and dropped
"""
import argparse
import os
import random


def read_fasta(path):
    seqs, order, name, chunks = {}, [], None, []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks)
                name = line[1:].split()[0]
                order.append(name)
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        seqs[name] = "".join(chunks)
    return seqs, order


def n50(lengths):
    total, acc = sum(lengths), 0
    for length in sorted(lengths, reverse=True):
        acc += length
        if acc >= total / 2:
            return length
    return 0


def place_breaks(chrom_lengths, rate, seed, min_contig):
    """Breakpoints per chromosome: positions p (1-based) where a new contig starts at p + 1."""
    rng = random.Random(seed)
    breaks = {}
    for chrom, length in chrom_lengths:
        pos, last, bps = 0.0, 0, []
        while True:
            pos += rng.expovariate(rate)
            p = int(pos)
            if p >= length - min_contig:
                break
            if p - last >= min_contig:
                bps.append(p)
                last = p
        breaks[chrom] = bps
    return breaks


def contig_lengths(chrom_lengths, breaks):
    out = []
    for chrom, length in chrom_lengths:
        edges = [0] + breaks[chrom] + [length]
        out += [b - a for a, b in zip(edges[:-1], edges[1:])]
    return out


def search_rate(chrom_lengths, target, seed, min_contig, n_grid=400):
    """Log-spaced grid of breakpoint rates; keep the one whose achieved N50 is closest to the target."""
    total = sum(length for _, length in chrom_lengths)
    lo, hi = 0.1 / total, 50.0 / target          # from almost no breaks to contigs far below the target
    best = None
    for i in range(n_grid):
        rate = lo * (hi / lo) ** (i / (n_grid - 1))
        br = place_breaks(chrom_lengths, rate, seed, min_contig)
        got = n50(contig_lengths(chrom_lengths, br))
        err = abs(got - target) / target
        if best is None or err < best[0]:
            best = (err, rate, br, got)
    return best


def parse_attrs(field):
    attrs = {}
    for item in field.strip().split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            attrs[k] = v
    return attrs


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--gff", required=True)
    ap.add_argument("--n50", type=int, required=True, help="target contig N50 in bp")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--min_contig", type=int, default=1000, help="minimum contig length in bp (default 1000)")
    ap.add_argument("--out_prefix", required=True)
    a = ap.parse_args()

    seqs, order = read_fasta(a.fasta)
    chrom_lengths = [(c, len(seqs[c])) for c in order]
    err, rate, breaks, got = search_rate(chrom_lengths, a.n50, a.seed, a.min_contig)

    # contigs: (name, chrom, start, end), 1-based inclusive in original coordinates
    contigs, lookup = [], {}
    for chrom, length in chrom_lengths:
        edges = [0] + breaks[chrom] + [length]
        lookup[chrom] = []
        for i, (s, e) in enumerate(zip(edges[:-1], edges[1:]), start=1):
            name = f"{chrom}_ctg{i:04d}"
            contigs.append((name, chrom, s + 1, e))
            lookup[chrom].append((s + 1, e, name))

    os.makedirs(os.path.dirname(os.path.abspath(a.out_prefix)), exist_ok=True)
    with open(a.out_prefix + ".fa", "w") as out:
        for name, chrom, s, e in contigs:
            seq = seqs[chrom][s - 1:e]
            out.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                out.write(seq[i:i + 80] + "\n")
    with open(a.out_prefix + "_contigs.tsv", "w") as out:
        out.write("contig\tchromosome\tstart\tend\tlength\n")
        for name, chrom, s, e in contigs:
            out.write(f"{name}\t{chrom}\t{s}\t{e}\t{e - s + 1}\n")

    def find_contig(chrom, pos):
        for s, e, name in lookup[chrom]:
            if s <= pos <= e:
                return s, e, name
        raise ValueError(f"position {chrom}:{pos} outside the assembly")

    # first pass: gene spans, and which features belong to which gene
    lines = open(a.gff).read().splitlines()
    gene_span, parent_of = {}, {}
    for line in lines:
        if not line or line.startswith("#"):
            continue
        f = line.split("\t")
        attrs = parse_attrs(f[8])
        fid, parent = attrs.get("ID"), attrs.get("Parent")
        if f[2] == "gene" and fid:
            gene_span[fid] = (f[0], int(f[3]), int(f[4]))
        if fid and parent:
            parent_of[fid] = parent.split(",")[0]

    def top_gene(attrs):
        x = attrs.get("ID") or attrs.get("Parent", "").split(",")[0]
        seen = set()
        while x in parent_of and x not in gene_span and x not in seen:
            seen.add(x)
            x = parent_of[x]
        if x not in gene_span and attrs.get("Parent"):
            x = attrs["Parent"].split(",")[0]
            while x in parent_of and x not in gene_span:
                x = parent_of[x]
        return x if x in gene_span else None

    gene_contig, dropped = {}, set()
    for gid, (chrom, s, e) in gene_span.items():
        cs, ce, name = find_contig(chrom, s)
        if e > ce:
            dropped.add(gid)
        else:
            gene_contig[gid] = (name, cs)

    n_lines_out, n_orphan = 0, 0
    with open(a.out_prefix + ".gff", "w") as out:
        for line in lines:
            if line.startswith("##sequence-region"):
                continue
            if not line or line.startswith("#"):
                out.write(line + "\n")
                continue
            f = line.split("\t")
            gid = top_gene(parse_attrs(f[8]))
            if gid is None:
                # feature outside any gene: keep it if it lies within one contig
                cs, ce, name = find_contig(f[0], int(f[3]))
                if int(f[4]) > ce:
                    n_orphan += 1
                    continue
            elif gid in dropped:
                continue
            else:
                name, cs = gene_contig[gid]
            f[0] = name
            f[3] = str(int(f[3]) - cs + 1)
            f[4] = str(int(f[4]) - cs + 1)
            out.write("\t".join(f) + "\n")
            n_lines_out += 1

    lengths = [e - s + 1 for _, _, s, e in contigs]
    with open(a.out_prefix + "_summary.tsv", "w") as out:
        out.write("target_n50\tachieved_n50\tcontigs\tshortest\tlongest\ttotal_bp\tgenes_in\tgenes_kept\tgenes_dropped\tseed\tbreak_rate_per_bp\n")
        out.write(f"{a.n50}\t{n50(lengths)}\t{len(contigs)}\t{min(lengths)}\t{max(lengths)}\t{sum(lengths)}\t"
                  f"{len(gene_span)}\t{len(gene_span) - len(dropped)}\t{len(dropped)}\t{a.seed}\t{rate:.3e}\n")
    print(f"{os.path.basename(a.out_prefix)}: target N50 {a.n50:,}, achieved {n50(lengths):,} "
          f"({len(contigs)} contigs, {min(lengths):,}-{max(lengths):,} bp); "
          f"genes kept {len(gene_span) - len(dropped):,} of {len(gene_span):,} ({len(dropped):,} cut by breaks)"
          + (f"; {n_orphan} non-gene features cut and dropped" if n_orphan else ""))


if __name__ == "__main__":
    main()
