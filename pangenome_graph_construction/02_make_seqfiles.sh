#!/bin/bash
# Write the Cactus sequence file for each chromosome: <chr_dir>/chrN/chrN.txt
# Each line is "<sample name><TAB><absolute path to that sample's chromosome FASTA>".
#
# Usage:  bash 02_make_seqfiles.sh <chr_dir>
#   <chr_dir>  the <out_dir> used in 01_split_chromosomes.sh

set -euo pipefail

CHR_DIR=$(cd "${1:?usage: 02_make_seqfiles.sh <chr_dir>}" && pwd)   # Cactus needs absolute paths
SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)

for n in $(seq 1 10); do
    seqfile="$CHR_DIR/chr$n/chr$n.txt"
    grep -v '^#' "$SCRIPT_DIR/genomes.tsv" | while IFS=$'\t' read -r sample asm; do
        printf '%s\t%s\n' "$sample" "$CHR_DIR/chr$n/${asm}_chr$n.fa"
    done > "$seqfile"
    echo "wrote $seqfile"
done
