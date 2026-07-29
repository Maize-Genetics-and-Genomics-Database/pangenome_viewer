#!/bin/bash
# =============================================================================
# gfa_to_untangle_tsv.sh
# =============================================================================
# Drop-in replacement for the "odgi untangle" step in odgi_visualization_plotly.sh
#
# REPLACES this block in odgi_visualization_plotly.sh:
#
#   pathID=$(odgi paths -i "${X}_sorted.og" -L | head -1)
#   odgi untangle -i "${X}_sorted.og" -r ${pathID} | \
#       awk -v OFS="\t" '{if($4 ~/B73/)print}' > "${X}_sorted_untangled.tsv"
#
# WITH:
#   bash gfa_to_untangle_tsv.sh "${X}_sorted.gfa" "${X}_sorted_untangled.tsv"
#
# HOW IT WORKS
# ------------
# odgi untangle produces rows like:
#   query_path  query_start  query_end  ref_path  ref_start  ref_end  jaccard  strand
#
# The regional GFA produced by odgi view encodes all coordinate information
# directly in the P-line path names:
#
#   B73 reference path:
#     B73#0#chr8:443995-444041
#     → ref_start = 443995, ref_end = 444041  (absolute B73 coordinates)
#
#   Non-reference haplotype path:
#     B97#0#chr8#0[145994-604853]:455721-455786
#     → bracket_offset  = 145994
#     → path_local_start = 455721
#     → abs_start = 145994 + 455721 = 601715
#
# INVERSION DETECTION
# -------------------
# Each segment in a P line has a + or - orientation suffix:
#   31389+,31390+,31392-,31393+
#
# A segment is considered INVERTED when its orientation in a haplotype path
# DIFFERS from its orientation in the B73 reference path:
#   - B73 traverses seg 31392 as +, haplotype traverses it as - → inverted
#   - B73 traverses seg 31392 as -, haplotype traverses it as - → forward
#
# The strand column in the output TSV is set to:
#   "+"  if the haplotype segment orientation matches B73
#   "-"  if it differs (inversion)
#   "*"  if the segment does not appear in B73 (novel sequence)
#
# Jaccard is set to 1.0 for all rows (the R script filters on jaccard >= 0.0
# by default so this has no effect; see note in script header).
#
# USAGE
#   bash gfa_to_untangle_tsv.sh  <input.gfa>  <output_untangled.tsv>
#
# REQUIREMENTS
#   gawk (GNU awk) — required for the match() arr[] syntax used for
#   regex capture groups. On macOS, install via: brew install gawk
#   On Linux, gawk is standard.
# =============================================================================

set -euo pipefail

GFA_IN="${1:?Usage: $0 <input.gfa> <output.tsv>}"
TSV_OUT="${2:?Usage: $0 <input.gfa> <output.tsv>}"

# Use gawk explicitly for match() capture group support.
# When this script is called from a web server (Apache/PHP), PATH is stripped
# down and gawk may not be findable via command -v. We therefore search a list
# of known locations and fall back gracefully, then verify capture group support.
GAWK=""
for candidate in \
    /opt/miniconda3/envs/odgi/bin/gawk \
    /opt/miniconda3/bin/gawk \
    /opt/homebrew/bin/gawk \
    /usr/local/bin/gawk \
    /usr/bin/gawk \
    $(command -v gawk 2>/dev/null) \
    $(command -v awk  2>/dev/null); do
    if [[ -x "$candidate" ]]; then
        result=$("$candidate" 'BEGIN{if(match("chr8:263230",/:([0-9]+)/,a)) print a[1]; else print "FAIL"}' 2>/dev/null)
        if [[ "$result" == "263230" ]]; then
            GAWK="$candidate"
            break
        fi
    fi
done

if [[ -z "$GAWK" ]]; then
    echo "ERROR: No gawk with capture group support found. Install gawk." >&2
    exit 1
fi

echo "gfa_to_untangle_tsv.sh: using gawk at ${GAWK}" >&2

"$GAWK" -v offset_table="${OFFSET_TABLE:-}" '
BEGIN { OFS = "\t"

    # ── Load contig offset table if provided ──────────────────────────────────
    if (offset_table != "") {
        while ((getline line < offset_table) > 0) {
            if (line ~ /^genome/) continue   # skip header
            n = split(line, f, "\t")
            if (n >= 5) {
                key = f[1] "#" f[2] "#" f[3] "#" f[4]
                contig_offset[key] = f[5] + 0
            }
        }
        close(offset_table)
    }
}

# ── Collect segment lengths from S lines ──────────────────────────────────────
/^S/ {
    seg_id          = $2
    seg_seq         = $3
    seg_len[seg_id] = length(seg_seq)
}

# ── Collect all P lines ───────────────────────────────────────────────────────
/^P/ {
    path_name = $2
    seg_list  = $3

    is_ref = (path_name ~ /^B73#/)

    # Parse bracket offset for non-ref paths
    # e.g. B97#0#chr8#0[145994-604853]:455721-455786 → bracket = 145994
    bracket    = 0
    path_start = 0
    path_end   = 0

    if (match(path_name, /\[([0-9]+)-[0-9]+\]/, arr)) bracket = arr[1]
    if (match(path_name, /:([0-9]+)-([0-9]+)$/, arr)) {
        path_start = arr[1]
        path_end   = arr[2]
    }

    abs_start = bracket + path_start
    abs_end   = bracket + path_end

    accession = path_name
    sub(/#.*/, "", accession)

    path_abs_start[path_name] = abs_start
    path_abs_end[path_name]   = abs_end
    path_seg_list[path_name]  = seg_list
    path_is_ref[path_name]    = is_ref
    path_accession[path_name] = accession

    if (is_ref) {
        ref_path_name = path_name
        ref_abs_start = abs_start
        ref_abs_end   = abs_end
    }

    path_names[n_paths++] = path_name
}

# ── After all lines read ──────────────────────────────────────────────────────
END {

    if (!ref_path_name) {
        print "ERROR: No B73 reference P line found in GFA" > "/dev/stderr"
        exit 1
    }

    # ── Build reference segment map ───────────────────────────────────────────
    # For each segment in the B73 path, record:
    #   ref_seg_ref_start[seg_id]  — absolute B73 start coordinate
    #   ref_seg_ref_end[seg_id]    — absolute B73 end coordinate
    #   ref_seg_strand[seg_id]     — orientation in B73 path (+ or -)

    n_ref_segs = split(path_seg_list[ref_path_name], ref_segs, ",")
    cum_pos    = ref_abs_start

    for (i = 1; i <= n_ref_segs; i++) {
        seg_raw    = ref_segs[i]
        ref_strand = "+"
        if (sub(/-$/, "", seg_raw)) ref_strand = "-"
        else sub(/\+$/, "", seg_raw)

        slen = (seg_raw in seg_len) ? seg_len[seg_raw] : 1

        ref_seg_ref_start[seg_raw] = cum_pos
        ref_seg_ref_end[seg_raw]   = cum_pos + slen
        ref_seg_strand[seg_raw]    = ref_strand

        cum_pos += slen
    }

    # ── Emit B73 self-reference rows (query = ref = B73, absolute coords) ────
    # odgi untangle always includes these rows first. They represent the B73
    # reference mapped against itself — every segment maps perfectly with
    # identical query and ref coordinates, jaccard = 1, strand = +.
    for (i = 1; i <= n_ref_segs; i++) {
        seg_raw = ref_segs[i]
        sub(/[+-]$/, "", seg_raw)
        rs = ref_seg_ref_start[seg_raw]
        re = ref_seg_ref_end[seg_raw]
        print ref_path_name, rs, re, \
              ref_path_name, rs, re, \
              "1", "+", "1", "1"
    }

    # ── Walk each non-B73 path and emit untangle-style rows ───────────────────
    for (pi = 0; pi < n_paths; pi++) {
        pname = path_names[pi]
        if (path_is_ref[pname]) continue

        n_segs    = split(path_seg_list[pname], segs, ",")
        query_pos = path_abs_start[pname]   # absolute genomic start

        for (si = 1; si <= n_segs; si++) {
            seg_raw    = segs[si]

            # Extract strand from segment ID suffix
            hap_strand = "+"
            if (sub(/-$/, "", seg_raw)) hap_strand = "-"
            else sub(/\+$/, "", seg_raw)

            slen = (seg_raw in seg_len) ? seg_len[seg_raw] : 1

            if (seg_raw in ref_seg_ref_start) {
                r_start = ref_seg_ref_start[seg_raw]
                r_end   = ref_seg_ref_end[seg_raw]
                q_start = query_pos
                q_end   = query_pos + slen

                # Inversion detection:
                # If the haplotype traverses this segment in the OPPOSITE
                # orientation to B73, it is an inversion → strand = "-"
                # If orientations match → strand = "+"
                if (hap_strand == ref_seg_strand[seg_raw]) {
                    out_strand = "+"
                } else {
                    out_strand = "-"
                }

                print pname,    \
                      q_start,  \
                      q_end,    \
                      ref_path_name, \
                      r_start,  \
                      r_end,    \
                      "1",      \
                      out_strand, \
                      "1", "1"
            }
            # Segments absent from B73 are skipped (novel sequence in haplotype)
            # — these appear as white gaps in the R visualization, matching
            # odgi untangle behaviour for sequence not in the reference.

            query_pos += slen
        }
    }
}
' "$GFA_IN" | sort -k1,1 -k2,2n > "$TSV_OUT"

N_ROWS=$(wc -l < "$TSV_OUT")
N_INV=$(awk '$8 == "-"' "$TSV_OUT" | wc -l)
echo "Written: $TSV_OUT ($N_ROWS rows, $N_INV inverted segments)"
