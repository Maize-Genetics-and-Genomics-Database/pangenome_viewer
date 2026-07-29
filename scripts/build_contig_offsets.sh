#!/bin/bash
# =============================================================================
# build_contig_offsets.sh
# =============================================================================
# Extracts contig-to-chromosome offset table from NAM chromosomal XG files
# using "vg paths -M" (metadata) which is fast and gives PHASE_BLOCK values
# that encode the absolute chromosome start position of each contig.
#
# For NAM pangenome XGs, the PHASE_BLOCK column in vg paths -M output
# encodes the contig's start position on the chromosome:
#   B97#0#chr8#145994  ->  PHASE_BLOCK=145994  ->  chr_offset=145994
#
# So for a subgraph path name like B97#0#chr8#145994[265318-268505]:
#   true_abs_start = 145994 + 265318 = 411312
#
# Output TSV columns:
#   genome  haplotype  chr  contig_idx  chr_offset
#
# Usage:
#   bash build_contig_offsets.sh <xg_dir> <output_tsv>
#
# Example:
#   bash build_contig_offsets.sh NAM_xg NAM_contig_offsets.tsv
# =============================================================================

set -euo pipefail

XG_DIR="${1:?Usage: $0 <xg_dir> <output_tsv>}"
OUT_TSV="${2:?Usage: $0 <xg_dir> <output_tsv>}"

echo "build_contig_offsets.sh: building contig offset table from ${XG_DIR}" >&2

# Write header
echo -e "genome\thaplotype\tchr\tcontig_idx\tchr_offset" > "${OUT_TSV}"

N_XG=0

for XG_FILE in "${XG_DIR}"/NAM_chr*.xg; do
    [[ -f "${XG_FILE}" ]] || continue
    CHR=$(basename "${XG_FILE}" .xg | sed 's/^NAM_//')
    echo "Processing ${XG_FILE} (${CHR})..." >&2
    N_XG=$((N_XG + 1))

    # vg paths -M outputs a metadata table with columns:
    #   #NAME  SENSE  SAMPLE  HAPLOTYPE  LOCUS  PHASE_BLOCK  SUBRANGE
    # PHASE_BLOCK = contig start position on chromosome (= chr_offset)
    # Skip header line (starts with #), skip reference paths (NO_PHASE_BLOCK)
    vg paths -M -x "${XG_FILE}" 2>/dev/null \
        | awk -v chr="${CHR}" '
            /^#/ { next }                          # skip header
            $6 == "NO_PHASE_BLOCK" { next }        # skip reference (B73)
            $5 != chr { next }                     # skip wrong chromosome
            {
                # columns: NAME SENSE SAMPLE HAPLOTYPE LOCUS PHASE_BLOCK SUBRANGE
                genome     = $3
                haplotype  = $4
                locus      = $5    # = chr
                phase_blk  = $6    # = contig start on chr = chr_offset
                # contig_idx is the phase_block value itself (matches path name)
                print genome "\t" haplotype "\t" locus "\t" phase_blk "\t" phase_blk
            }
        ' >> "${OUT_TSV}"

    N_SO_FAR=$(( $(wc -l < "${OUT_TSV}") - 1 ))
    echo "  -> ${N_SO_FAR} total entries so far" >&2
done

N_PATHS=$(( $(wc -l < "${OUT_TSV}") - 1 ))
echo "Done: processed ${N_XG} XG files, wrote ${N_PATHS} contig offset entries to ${OUT_TSV}" >&2
