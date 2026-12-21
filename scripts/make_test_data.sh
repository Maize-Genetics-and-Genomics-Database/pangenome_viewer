#!/bin/bash
# =============================================================================
# make_test_data.sh
# =============================================================================
# Cut a small test dataset for the Pangenome Viewer from the full NAM data:
# one region of one chromosome (all 26 genomes), with matching gene/CDS/UTR BEDs
# and a contig offset table. Output uses the same layout and file names as the
# full data, so the viewer runs on it unchanged.
#
# Usage:
#   bash make_test_data.sh <full_data_dir> <out_dir> [chr] [start] [end]
#     <full_data_dir>  folder with NAM_xg/, NAM_og/ and the three B73 BED files
#     <out_dir>        new folder for the test data
#     chr start end    B73 region (default: chr8 0 500000)
#
# Requires: vg, odgi, awk (all in the viewer image), and build_contig_offsets.sh
# next to this script. Run inside the container, e.g.:
#   docker run --rm -v /path/to/data:/data/work -v $PWD:/out pangenome-browser \
#       bash /app/scripts/make_test_data.sh /data/work /out/test_data
#
# Starting the region at 0 keeps B73 coordinates in the test graph identical to
# the full graph. Check the result with the comparison described in
# test_data/README.md before publishing.
# =============================================================================

set -euo pipefail

SRC=${1:?usage: make_test_data.sh <full_data_dir> <out_dir> [chr] [start] [end]}
OUT=${2:?usage: make_test_data.sh <full_data_dir> <out_dir> [chr] [start] [end]}
CHR=${3:-chr8}
START=${4:-0}
END=${5:-500000}
SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
BED_PREFIX=Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1_merged

mkdir -p "$OUT/NAM_xg" "$OUT/NAM_og"
TMP="$OUT/tmp_${CHR}_${START}_${END}"
mkdir -p "$TMP"

echo "1. Extracting B73 ${CHR}:${START}-${END} with all genomes' paths"
# Same extraction the viewer uses (vg find -E keeps every genome's path through the region,
# including its own nodes), so paths are not broken up at each variant
printf 'B73#0#%s\t%s\t%s\n' "$CHR" "$START" "$END" > "$TMP/region.bed"
# The image runs this extraction with a newer vg (VG_FIND), because vg 1.62.0 crashes in
# vg find at some loci; the viewer does the same
VGX="${VG_FIND:-vg}"
"$VGX" find -x "$SRC/NAM_xg/NAM_${CHR}.xg" -R "$TMP/region.bed" -E > "$TMP/region.vg"

echo "2. Restoring full-graph path names and building the test .xg and .og"
# Extracted paths carry a sub-range, e.g. B73#0#chr8[0-500000] and B97#0#chr8#145994[265318-268505].
# The viewer looks up B73#0#chr8 by name, so:
#   - B73: drop the sub-range (it starts at 0, so B73 coordinates are unchanged)
#   - other genomes: fold the sub-range start into the fragment's offset,
#     B97#0#chr8#145994[265318-...] -> B97#0#chr8#411312, so chromosome positions stay correct
"$VGX" convert -f -W "$TMP/region.vg" | awk 'BEGIN { FS = OFS = "\t" }
    $1 == "H" { print "H", "VN:Z:1.0", "RS:Z:B73"; next }
    $1 == "P" {
        n = $2
        if (match(n, /\[[0-9]+-[0-9]+\]$/)) {
            split(substr(n, RSTART + 1, RLENGTH - 2), r, "-")
            base = substr(n, 1, RSTART - 1)
            k = split(base, f, "#")
            if (k == 4) base = f[1] "#" f[2] "#" f[3] "#" (f[4] + r[1])
            else if (r[1] != 0) { print "B73 path does not start at 0: " n > "/dev/stderr"; exit 1 }
            n = base
        }
        $2 = n
    }
    { print }' > "$TMP/region.gfa"
vg convert -g "$TMP/region.gfa" -p > "$TMP/region.pg"
vg index -x "$OUT/NAM_xg/NAM_${CHR}.xg" "$TMP/region.pg"
odgi build -g "$TMP/region.gfa" -o "$OUT/NAM_og/NAM_${CHR}.full.og" -O

echo "3. Cutting the BED files to genes at least 5 kb inside the region (room for padding)"
for kind in odgi CDS_suffix UTR_suffix; do
    awk -v c="$CHR" -v s=$((START + 5000)) -v e=$((END - 5000)) -F'\t' \
        '($1 == c || $1 ~ "#" c "$") && $2 >= s && $3 <= e' \
        "$SRC/${BED_PREFIX}_${kind}.bed" > "$OUT/${BED_PREFIX}_${kind}.bed"
done

echo "4. Building the contig offset table for the test graph"
# Look for build_contig_offsets.sh next to this script, then in the image's /app/scripts
OFFSETS_SCRIPT=""
for d in "$SCRIPT_DIR" "$SCRIPT_DIR/scripts" /app/scripts; do
    [[ -s "$d/build_contig_offsets.sh" ]] && { OFFSETS_SCRIPT="$d/build_contig_offsets.sh"; break; }
done
[[ -n "$OFFSETS_SCRIPT" ]] || { echo "build_contig_offsets.sh not found (looked in $SCRIPT_DIR, $SCRIPT_DIR/scripts, /app/scripts)" >&2; exit 1; }
bash "$OFFSETS_SCRIPT" "$OUT/NAM_xg/" "$OUT/NAM_contig_offsets.tsv"

rm -rf "$TMP"

echo
echo "Genes in the test region: $(cut -f4 "$OUT/${BED_PREFIX}_odgi.bed" | sort -u | wc -l)"
echo "Genomes (paths) in the test graph: $(odgi paths -i "$OUT/NAM_og/NAM_${CHR}.full.og" -L | cut -d'#' -f1 | sort -u | wc -l)"
echo "File sizes:"
du -h "$OUT"/NAM_xg/* "$OUT"/NAM_og/* "$OUT"/*.bed "$OUT"/*.tsv
