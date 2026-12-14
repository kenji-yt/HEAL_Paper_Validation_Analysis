#!/bin/bash
#SBATCH --job-name=references
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#SBATCH --output=references_%j.out
#
# Downloads the progenitor assemblies used for A. suecica and tetraploid wheat from NCBI and keeps only the nuclear
# chromosomes, renamed chromosome1, chromosome2, ... in both the FASTA and the GFF (organelles and unplaced
# scaffolds are dropped). These are the commands that produced the references of the HEAL runs, collected here.
#
#   species     accession          assembly   chromosomes  output
#   A.thaliana  GCF_000001735.4    TAIR10.1   1-5          At_filtered.fna, .gff
#   A.arenosa   GCA_905216605.1    AARE701a   1-8          Aare_filtered.fna, .gff
#   T.urartu    GCF_003073215.2    Tu2.1      1-7          Tu_filtered.fna, .gff
#   A.tauschii  GCF_002575655.3    Aet v6.0   1-7          Aet_filtered.fna, .gff
#
# Usage (needs NCBI's datasets command line tool and unzip, e.g. conda install -c conda-forge ncbi-datasets-cli unzip):
#   sbatch prepare_references.sh <out dir> [species ...]      (default: all four)
# Writes <out dir>/<species>/ncbi_dataset/data/<accession>/ with the downloaded files and the filtered ones.
# An assembly already downloaded there (its *_genomic.fna present) is not downloaded again.
#
# Note on the GFF: awk splits lines on any whitespace and rejoins them with tabs, so spaces inside column 9
# (e.g. "product=uncharacterized protein") became tabs, giving lines with more than nine columns. Gene IDs,
# Parent links and coordinates come before the first space and are unaffected. Kept as run, so the output
# matches the files used.
#
# md5 checksums of the files used in the HEAL runs:
#   7eb8525ac69bc1ca69657fe988b55e4b  At_filtered.fna      d7505c6157ec475ce1a3c11c135e27a9  At_filtered.gff
#   e8e6dc54443ad9a7775636f6764a0393  Aare_filtered.fna    dfedc0c458624df16fc83f7e1498b506  Aare_filtered.gff
#   f77b8787fc2d143de93f0cd3212bd94a  Tu_filtered.fna      2e7b6da262889a0ec8ee07352ccd8116  Tu_filtered.gff
#   40170ad638f5ec251793e3c273aa6903  Aet_filtered.fna     9f73113f6b8dce29e5088078e249c5c4  Aet_filtered.gff
#
# A. kamchatica: the A. halleri and A. lyrata chromosome-level assemblies (PRJNA788966, PRJNA788965) were used as
# provided, apart possibly from removing the H and L suffixes of the chromosome names.
set -euo pipefail
OUT=${1:?usage: prepare_references.sh <out dir> [species ...]}; shift
SPECIES=("$@"); [ ${#SPECIES[@]} -eq 0 ] && SPECIES=(A.thaliana A.arenosa T.urartu A.tauschii)

# species -> accession, output prefix, header pattern before the chromosome number, chromosome range
declare -A ACC=([A.thaliana]=GCF_000001735.4 [A.arenosa]=GCA_905216605.1 [T.urartu]=GCF_003073215.2 [A.tauschii]=GCF_002575655.3)
declare -A PRE=([A.thaliana]=At [A.arenosa]=Aare [T.urartu]=Tu [A.tauschii]=Aet)
declare -A SEP=([A.thaliana]="chromosome " [A.arenosa]="chromosome: " [T.urartu]="chromosome " [A.tauschii]="chromosome ")
declare -A RANGE=([A.thaliana]=1-5 [A.arenosa]=1-8 [T.urartu]=1-7 [A.tauschii]=1-7)

for sp in "${SPECIES[@]}"; do
  acc=${ACC[$sp]:?unknown species: $sp}; d="$OUT/$sp/ncbi_dataset/data/$acc"
  if ! ls "$d"/*_genomic.fna > /dev/null 2>&1; then
    mkdir -p "$OUT/$sp"
    datasets download genome accession "$acc" --include genome,gff3 --filename "$OUT/$sp/$acc.zip"
    unzip -o -q "$OUT/$sp/$acc.zip" -d "$OUT/$sp" && rm "$OUT/$sp/$acc.zip"
  fi
  fna=$(ls "$d"/*_genomic.fna); gff="$d/genomic.gff"; p="$d/${PRE[$sp]}_filtered"
  sep=${SEP[$sp]}; re="${sep}[${RANGE[$sp]}]"

  # FASTA: keep the headers naming a chromosome in the range, renamed chromosome<N>
  awk -v re="$re" -v sep="$sep" '/^>/{keep=0;
    if($0 ~ re"[, ]" || $0 ~ re"$"){h=$0; sub(".*"sep,"",h); sub(/[^0-9].*/,"",h);
      keep=1; print ">chromosome"h; next}}
    keep' "$fna" > "$p.fna"

  # GFF: the accession -> chromosome<N> map is built from the same FASTA headers; other sequences are dropped
  awk -v re="$re" -v sep="$sep" '
  FNR==NR{
    if($0 ~ /^>/){acc=substr($1,2);
      if($0 ~ re"[, ]" || $0 ~ re"$"){h=$0; sub(".*"sep,"",h); sub(/[^0-9].*/,"",h); map[acc]="chromosome"h}}
    next
  }
  /^##sequence-region/{ if($2 in map) print "##sequence-region "map[$2]" "$3" "$4; next }
  /^#/{ print; next }
  { if($1 in map){ $1=map[$1]; print } }
  ' OFS="\t" "$fna" "$gff" > "$p.gff"

  echo "== $sp ($acc): $(grep -c '^>' "$p.fna") chromosomes"; md5sum "$p.fna" "$p.gff"
done
