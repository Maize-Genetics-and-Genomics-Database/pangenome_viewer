#!/bin/bash
# Split each NAM assembly into one FASTA per chromosome (chr1-chr10).
# Scaffolds and other unplaced sequences are left out.
#
# Usage:  bash 01_split_chromosomes.sh <fasta_dir> <out_dir>
#   <fasta_dir>  folder with <assembly>.fa for every assembly in genomes.tsv
#   <out_dir>    output folder; files go to <out_dir>/chrN/<assembly>_chrN.fa
#
# Requires: samtools

set -euo pipefail

FASTA_DIR=${1:?usage: 01_split_chromosomes.sh <fasta_dir> <out_dir>}
OUT_DIR=${2:?usage: 01_split_chromosomes.sh <fasta_dir> <out_dir>}
SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)

grep -v '^#' "$SCRIPT_DIR/genomes.tsv" | cut -f2 | while read -r asm; do
    fa="$FASTA_DIR/$asm.fa"
    [[ -s "$fa" ]] || { echo "missing $fa" >&2; exit 1; }
    [[ -s "$fa.fai" ]] || samtools faidx "$fa"
    for n in $(seq 1 10); do
        mkdir -p "$OUT_DIR/chr$n"
        samtools faidx "$fa" "chr$n" > "$OUT_DIR/chr$n/${asm}_chr$n.fa"
    done
    echo "split $asm"
done
