#!/usr/bin/env python3
"""Split a genome FASTA into one file per chromosome, removing N stretches.

Outputs (in the current directory):
  <chrom>.fa       one chromosome per file, header ">chrom", N removed, uppercase
  base_freqs.tsv   per chromosome: original length, filtered length, A/C/G/T frequencies
                   (slash-separated, ready for AliSim's +F{...})
  removed_N.bed    positions of the removed N stretches (original coordinates, 0-based)
Usage: python split_filter.py genome.fa[.gz]
"""
import sys, re, gzip

genome = sys.argv[1]
op = gzip.open if genome.endswith(".gz") else open

def process(name, seq, bed, freqs):
    seq = seq.upper()
    for m in re.finditer(r"N+", seq):
        bed.write(f"{name}\t{m.start()}\t{m.end()}\n")
    clean = seq.replace("N", "")
    with open(f"{name}.fa", "w") as out:
        out.write(f">{name}\n")
        for i in range(0, len(clean), 80):
            out.write(clean[i:i + 80] + "\n")
    n = {b: clean.count(b) for b in "ACGT"}
    tot = sum(n.values())
    other = len(clean) - tot
    f = "/".join(f"{n[b] / tot:.6f}" for b in "ACGT")
    freqs.write(f"{name}\t{len(seq)}\t{len(clean)}\t{other}\t{f}\n")

with op(genome, "rt") as fh, open("removed_N.bed", "w") as bed, open("base_freqs.tsv", "w") as freqs:
    freqs.write("chrom\tlen_original\tlen_filtered\tnon_ACGT_left\tF_ACGT\n")
    name, chunks = None, []
    for line in fh:
        line = line.strip()
        if line.startswith(">"):
            if name:
                process(name, "".join(chunks), bed, freqs)
            name, chunks = line[1:].split()[0], []
        else:
            chunks.append(line)
    if name:
        process(name, "".join(chunks), bed, freqs)
