#!/usr/bin/env python3
"""Join each simulated genome's chromosomes into one FASTA.

Reads   <sim_dir>/D*/chr*.unaligned.fa   (one file per chromosome, one sequence per tip)
Writes  <out_dir>/D*/<tip>.fa            (one file per tip, headers >chr1 ... >chr8)
        <out_dir>/genome_lengths.tsv     (D, tip, chromosome, length) for checking

Gap characters are removed, so each genome is a plain, ungapped sequence.
The aligned files (chr*.fa) are not touched: keep them, they map coordinates
between genomes for the ground truth.

Usage: python concat_genomes.py <sim_dir> <out_dir>
  e.g. python concat_genomes.py simulate_divergence genomes
"""
import sys, os, re, glob
TIP = re.compile(r"^[A-Z]_(sub|d\d+)$")

sim_dir, out_dir = sys.argv[1], sys.argv[2]

def chrom_key(path):
    m = re.search(r"chr(\d+)", os.path.basename(path))
    return int(m.group(1)) if m else path

def read_fasta(path):
    name, chunks = None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    yield name, "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line)
    if name:
        yield name, "".join(chunks)

os.makedirs(out_dir, exist_ok=True)
with open(os.path.join(out_dir, "genome_lengths.tsv"), "w") as lengths:
    lengths.write("D\ttip\tchrom\tlength\n")
    for d_dir in sorted(glob.glob(os.path.join(sim_dir, "D*"))):
        D = os.path.basename(d_dir)
        files = sorted(glob.glob(os.path.join(d_dir, "chr*.unaligned.fa")), key=chrom_key)
        if not files:
            continue
        os.makedirs(os.path.join(out_dir, D), exist_ok=True)
        tips_seen = None
        for i, fa in enumerate(files):
            chrom = os.path.basename(fa).split(".")[0]
            tips = []
            for tip, seq in read_fasta(fa):
                if not TIP.match(tip):
                    continue                          # skip internal nodes and the root
                seq = seq.replace("-", "").upper()
                mode = "w" if i == 0 else "a"
                with open(os.path.join(out_dir, D, f"{tip}.fa"), mode) as out:
                    out.write(f">{chrom}\n")
                    for j in range(0, len(seq), 80):
                        out.write(seq[j:j + 80] + "\n")
                lengths.write(f"{D}\t{tip}\t{chrom}\t{len(seq)}\n")
                tips.append(tip)
            if tips_seen is None:
                tips_seen = set(tips)
            elif set(tips) != tips_seen:
                sys.exit(f"ERROR: {fa} has tips {sorted(tips)}, expected {sorted(tips_seen)}")
        print(f"{D}: {len(tips_seen)} genomes x {len(files)} chromosomes")
