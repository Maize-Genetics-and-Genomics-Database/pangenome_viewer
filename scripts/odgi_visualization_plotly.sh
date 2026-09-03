#!/bin/bash

##Require:
#vg
#odgi
#python3
#gawk
#Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1_merged_odgi.bed (in same directory as this script)
#Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1_merged_CDS_suffix.bed (in same directory as this script)
#Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1_merged_CDS_suffix.bed 
#invert_sort_paths_by_haplotype.py  (in same directory as this script)
#addcolors.sh  (in same directory as this script)
#gfa_to_untangle_tsv.sh  (in same directory as this script)
#odgi_untangle_viz.R   (in same directory as this script)

#Usage: bash odgi_visualization_plotly.sh <gene_model_ID>
##OR:   bash odgi_visualization_plotly.sh <chrID> <start> <stop>

# Directory containing this script (so gfa_to_untangle_tsv.sh is always found)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# ── Parse optional zoom-drill args (--src_tsv, --pan_xmin, --pan_xmax) ────────
EXTRA_RARGS=""
i=1
for arg in "$@"; do
  if [[ "$arg" == "--src_tsv" || "$arg" == "--pan_xmin" || "$arg" == "--pan_xmax" ]]; then
    eval "val=\${$((i+1))}"
    EXTRA_RARGS="$EXTRA_RARGS $arg $(printf '%q' "$val")"
  fi
  i=$((i+1))
done

# ── Helper: vg find with odgi extract fallback ────────────────────────────────
# Usage: extract_gfa <xg_file> <og_file> <bed_file> <out_prefix>
extract_gfa() {
    local xg_file="$1"
    local og_file="$2"
    local bed_file="$3"
    local out_prefix="$4"

    echo "Attempting vg find extraction..."
    vg find -x "${xg_file}" -R "${bed_file}" -E 2>/dev/null \
        | vg convert -f - 2>/dev/null \
        | vg convert -t 10 -g - -f 2>/dev/null \
        > "${out_prefix}_raw.gfa" 2>/dev/null

    # Convert W-lines to P-lines for odgi compatibility
    # W: sample hap_idx contig start end path_expr  (>N=fwd, <N=rev)
    # P: name path_expr overlaps               (N+=fwd, N-=rev)
    python3 - "${out_prefix}_raw.gfa" "${out_prefix}.gfa" << 'PYEOF_INNER'
import sys, re

infile  = sys.argv[1]
outfile = sys.argv[2]

with open(infile) as fin, open(outfile, 'w') as fout:
    for line in fin:
        if line.startswith('W\t'):
            f = line.rstrip('\n').split('\t')
            if len(f) < 7:
                continue
            name = f[1] + '#' + f[2] + '#' + f[3] + ':' + f[4] + '-' + f[5]
            expr = f[6]
            # W-line path: >nodeID<nodeID>nodeID (no commas, > = fwd, < = rev)
            # P-line path: nodeID+,nodeID-,nodeID+ (comma-separated, strand after)
            steps = re.findall(r'[<>][^<>]+', expr)
            p_steps = []
            for step in steps:
                strand = '+' if step[0] == '>' else '-'
                p_steps.append(step[1:] + strand)
            p_expr = ','.join(p_steps)
            ovl = ','.join(['*'] * (len(p_steps) - 1)) if len(p_steps) > 1 else '*'
            fout.write('P\t' + name + '\t' + p_expr + '\t' + ovl + '\n')
        else:
            fout.write(line)
PYEOF_INNER
    rm -f "${out_prefix}_raw.gfa"


    # Check GFA was generated successfully — count P path lines
    local PATH_COUNT=0
    if [[ -f "${out_prefix}.gfa" ]]; then
        PATH_COUNT=$(awk '/^P/{n++} END{print n+0}' "${out_prefix}.gfa" 2>/dev/null)
    fi
    PATH_COUNT=${PATH_COUNT:-0}
    echo "vg find GFA check: PATH_COUNT=${PATH_COUNT}"

    if [[ "$PATH_COUNT" -lt 2 ]]; then
        echo "vg find failed or incomplete (${PATH_COUNT} path lines) — falling back to odgi extract..."
        rm -f "${out_prefix}.gfa"
        odgi extract -i "${og_file}" \
                     -o "${out_prefix}_extract.og" \
                     -b "${bed_file}" \
                     -c 0 -E --threads 10 -P

        # Check if the extracted .og has any non-B73 paths
        NON_B73=$(odgi paths -i "${out_prefix}_extract.og" -L \
            | grep -v "^B73" | grep -v "^CDS" | grep -v "^UTR" \
            | wc -l | tr -d "[:space:]") 
        if [[ "${NON_B73}" -eq 0 ]]; then
            echo "Complex region: extracted graph contains only B73 path — writing flag and exiting" >&2
            echo "COMPLEX_REGION" > "${out_prefix}_complex_region.txt"
            rm -f "${out_prefix}_extract.og"
            return 1
        fi

        odgi view -i "${out_prefix}_extract.og" -g > "${out_prefix}.gfa"
        rm -f "${out_prefix}_extract.og"
    else
        echo "vg find succeeded (${PATH_COUNT} path lines)"
    fi
}

# ── Contig offset table for true absolute genomic coordinates ─────────────────
# Built once by build_contig_offsets.sh; used by gfa_to_untangle_tsv.sh to
# convert subgraph-local coordinates to true absolute NAM genome coordinates.
OFFSET_TABLE="${WORK_DIR:-/data/work}/NAM_contig_offsets.tsv"
if [[ ! -f "${OFFSET_TABLE}" ]]; then
    echo "Warning: NAM_contig_offsets.tsv not found at ${OFFSET_TABLE}" >&2
    echo "  JBrowse coordinates for non-B73 genomes may be approximate." >&2
    OFFSET_TABLE=""
fi

# ── Branch 1: Gene model ID provided ──────────────────────────────────────────
if [[ "$1" =~ ^Z[a-z] ]] && [[ ! "$2" =~ ^chr ]] && [[ ! "$2" =~ ^[0-9]+$ ]]; then
    echo "Gene model ID detected: $1"

    grep "${1}" Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1_merged_odgi.bed > "${1}_gene.bed"

    result=$(awk -F'\t|#' '{print $3; exit}' "${1}_gene.bed")

    extract_gfa \
        "NAM_xg/NAM_${result}.xg" \
        "NAM_og/NAM_${result}.full.og" \
        "${1}_gene.bed" \
        "${1}"
    EXTRACT_RC=$?

    # Check if extract_gfa flagged a complex region
    if [[ -f "${1}_complex_region.txt" ]] || [[ $EXTRACT_RC -ne 0 ]]; then
        echo "Complex region detected for ${1} — skipping visualization" >&2
        echo "COMPLEX_REGION" > "${1}_complex_region.txt"
        exit 0
    fi

    odgi build -g "${1}.gfa" -o "${1}.og" -s -O

    # Check if the built .og has any non-B73 paths (vg find may succeed but
    # return a GFA with only B73 in complex regions)
    NON_B73=$(odgi paths -i "${1}.og" -L \
        | grep -v "^B73" | grep -v "^CDS" | grep -v "^UTR" \
        | wc -l | tr -d "[:space:]") 
    if [[ "${NON_B73}" -eq 0 ]]; then
        echo "Complex region: built graph contains only B73 path for ${1} — writing flag and exiting" >&2
        echo "COMPLEX_REGION" > "${1}_complex_region.txt"
        exit 0
    fi

    # Save original GFA for vg deconstruct (before injection/sorting changes paths)
    cp "${1}.gfa" "${1}_original.gfa"

    # Get genomic coordinates of genespace, CDS, and UTR features:
    grep "${1}" Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1_merged_CDS_suffix.bed > "${1}_CDS.bed"
    grep "${1}" Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1_merged_UTR_suffix.bed > "${1}_UTR.bed"

    # Format extracted CDS coordinates:
    odgi procbed -i "${1}.og" -b "${1}_CDS.bed" > "${1}_CDS.adj.bed"

    # Inject CDS annotation BED as paths into the graph (this is critical for correct downstream untangle file):
    odgi inject -i "${1}.og" -b "${1}_CDS.adj.bed" -o "${1}_CDS_injected.og"

    # Format extracted UTR coordinates:
    odgi procbed -i "${1}_CDS_injected.og" -b "${1}_UTR.bed" > "${1}_CDS_UTR.adj.bed"

    # Inject UTR annotation BED as paths into the graph (this is critical for correct downstream untangle file):
    odgi inject -i "${1}_CDS_injected.og" -b "${1}_CDS_UTR.adj.bed" -o "CDS_UTR_injected_${1}.og"

    # Sort (to keep layout clean):
    odgi sort -i "CDS_UTR_injected_${1}.og" -o "${1}_sorted.og" -O -p Ygs

    odgi paths -i "${1}_sorted.og" -L > "${1}_all_paths.txt"

    python3 "${SCRIPT_DIR}/invert_sort_paths_by_haplotype.py" "${1}_all_paths.txt"

    odgi paths -i "${1}_sorted.og" -L > "${1}_color_paths.temp"
    sh "${SCRIPT_DIR}/addcolors.sh" "${1}_color_paths.temp"

    cat "${1}_all_paths_ordered.txt" | tr '#' '\t' | cut -f 1 | tr '_' '\t' | \
        cut -f 1 | uniq > "${1}_namlist"

    odgi viz -i "${1}_sorted.og" \
        -M "${1}_namlist" \
        -a 10 \
        -p "${1}_all_paths_ordered.txt" \
        -F "${1}_color_paths.temp_colors" \
        -c 6 -o "${1}_sorted.png"

    # ── Generate untangled.tsv via GFA path extraction ────────────────────────
    odgi view -i "${1}_sorted.og" -g > "${1}_sorted.gfa"

     echo "Generating stats and vcf from initial og file and GFA path coordinates (no injected features)..."
     bash "${SCRIPT_DIR}/stats.sh" ${1}

    echo "Generating untangle TSV from GFA path coordinates..."
    bash "${SCRIPT_DIR}/gfa_to_untangle_tsv.sh" \
        "${1}_sorted.gfa" \
        "${1}_sorted_untangled.tsv" \
        "${OFFSET_TABLE}"

    echo "$(date): Starting Rscript"
    Rscript "${SCRIPT_DIR}/odgi_untangle_viz.R" "${1}_sorted_untangled.tsv" "${1}" \
        --ref_start "${gene_start}" --ref_end "${gene_end}" \
        --offset_table "${OFFSET_TABLE}" $EXTRA_RARGS
    echo "$(date): Rscript done"

# ── Branch 2: Chromosome coordinates provided ─────────────────────────────────
elif [[ "$1" =~ ^chr ]] && [[ "$2" =~ ^[0-9]+$ ]] && [[ "$3" =~ ^[0-9]+$ ]] && \
     [[ $(( $3 - $2 )) -le 10000 ]]; then

    PREFIX="${1}_${2}_${3}"
    printf "%s\t%s\t%s\n" "B73#0#$1" "$2" "$3" > "${PREFIX}.bed"

    extract_gfa \
        "NAM_xg/NAM_${1}.xg" \
        "NAM_og/NAM_${1}.full.og" \
        "${PREFIX}.bed" \
        "${PREFIX}"
    EXTRACT_RC=$?

    # Check if extract_gfa flagged a complex region
    if [[ -f "${PREFIX}_complex_region.txt" ]] || [[ $EXTRACT_RC -ne 0 ]]; then
        echo "Complex region detected for ${PREFIX} — skipping visualization" >&2
        echo "COMPLEX_REGION" > "${PREFIX}_complex_region.txt"
        exit 0
    fi

    odgi build -g "${PREFIX}.gfa" -o "${PREFIX}.og" -s -O

    # Check if the built .og has any non-B73 paths
    NON_B73=$(odgi paths -i "${PREFIX}.og" -L \
        | grep -v "^B73" | grep -v "^CDS" | grep -v "^UTR" \
        | wc -l | tr -d "[:space:]") 
    if [[ "${NON_B73}" -eq 0 ]]; then
        echo "Complex region: built graph contains only B73 path for ${PREFIX} — writing flag and exiting" >&2
        echo "COMPLEX_REGION" > "${PREFIX}_complex_region.txt"
        exit 0
    fi

    # Save original GFA for vg deconstruct
    cp "${PREFIX}.gfa" "${PREFIX}_original.gfa"

    # Intersect with gene annotation to check if any gene models overlap the region:
    bedtools intersect \
        -a Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1_merged_odgi.bed \
        -b "${PREFIX}.bed" -wa > "${PREFIX}_gene.bed"

   # ── Sub-branch 2a: No gene models in region — no annotation to inject ─────
    if [[ ! -s "${PREFIX}_gene.bed" ]]; then

    odgi sort -i "${PREFIX}.og" -o "${PREFIX}_sorted.og" -O -p Ygs

    odgi paths -i "${PREFIX}_sorted.og" -L > "${PREFIX}_all_paths.txt"

    python3 "${SCRIPT_DIR}/invert_sort_paths_by_haplotype.py" "${PREFIX}_all_paths.txt"

    odgi paths -i "${PREFIX}_sorted.og" -L > "${PREFIX}_color_paths.temp"
    sh "${SCRIPT_DIR}/addcolors.sh" "${PREFIX}_color_paths.temp"

    cat "${PREFIX}_all_paths_ordered.txt" | tr '#' '\t' | cut -f 1 | tr '_' '\t' | \
        awk '{if ($1 ~/CDS/ || $1 ~/UTR/)print $1"_"$2; else print $1}' | \
        uniq > "${PREFIX}_namlist"

    odgi viz -i "${PREFIX}_sorted.og" \
        -M "${PREFIX}_namlist" \
        -a 10 \
        -p "${PREFIX}_all_paths_ordered.txt" \
        -F "${PREFIX}_color_paths.temp_colors" \
        -c 6 -o "${PREFIX}_sorted.png"

    # ── Generate stats and untangled.tsv (no annotation — unannotated region) ─
    odgi view -i "${PREFIX}_sorted.og" -g > "${PREFIX}_sorted.gfa"

    echo "Generating stats and vcf..."
    bash "${SCRIPT_DIR}/stats.sh" ${PREFIX}

    echo "Generating untangle TSV from GFA path coordinates..."
    bash "${SCRIPT_DIR}/gfa_to_untangle_tsv.sh" \
        "${PREFIX}_sorted.gfa" \
        "${PREFIX}_sorted_untangled.tsv" \
        "${OFFSET_TABLE}"

    echo "$(date): Starting Rscript"
    Rscript "${SCRIPT_DIR}/odgi_untangle_viz.R" "${PREFIX}_sorted_untangled.tsv" "${PREFIX}" \
        --ref_start "${2}" --ref_end "${3}" \
        --offset_table "${OFFSET_TABLE}" $EXTRA_RARGS
    echo "$(date): Rscript done"
    else

        # Intersect CDS and UTR annotations with the region:
        bedtools intersect \
            -a Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1_merged_CDS_suffix.bed \
            -b "${PREFIX}.bed" -wa > "${PREFIX}_CDS.bed"
        bedtools intersect \
            -a Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1_merged_UTR_suffix.bed \
            -b "${PREFIX}.bed" -wa > "${PREFIX}_UTR.bed"

        # Format extracted CDS coordinates:
        odgi procbed -i "${PREFIX}.og" -b "${PREFIX}_CDS.bed" > "${PREFIX}_CDS.adj.bed"

        # Inject CDS annotation BED as paths into the graph (this is critical for correct downstream untangle file):
        odgi inject -i "${PREFIX}.og" -b "${PREFIX}_CDS.adj.bed" -o "${PREFIX}_CDS_injected.og"

        # Format extracted UTR coordinates:
        odgi procbed -i "${PREFIX}_CDS_injected.og" -b "${PREFIX}_UTR.bed" > "${PREFIX}_CDS_UTR.adj.bed"

        # Inject UTR annotation BED as paths into the graph (this is critical for correct downstream untangle file):
        odgi inject -i "${PREFIX}_CDS_injected.og" -b "${PREFIX}_CDS_UTR.adj.bed" -o "CDS_UTR_injected_${PREFIX}.og"

        # Sort (to keep layout clean):
        odgi sort -i "CDS_UTR_injected_${PREFIX}.og" -o "${PREFIX}_sorted.og" -O -p Ygs

        # Get odgi paths:
        odgi paths -i "${PREFIX}_sorted.og" -L > "${PREFIX}_all_paths.txt"

        # Order paths based on schema for image:
        python3 "${SCRIPT_DIR}/invert_sort_paths_by_haplotype.py" "${PREFIX}_all_paths.txt"

        # Generate colors for image:
        odgi paths -i "${PREFIX}_sorted.og" -L > "${PREFIX}_color_paths.temp"
        sh "${SCRIPT_DIR}/addcolors.sh" "${PREFIX}_color_paths.temp"

	#replace this with earlier ${PREFIX}_namlist command for better -M command:
#	cat "${PREFIX}_all_paths_ordered.txt" | tr '#' '\t' | cut -f 1 | tr '_' '\t' | awk '{if ($1 ~/CDS/ || $1 ~/UTR/)print $1"_"$2; else print $1}' | uniq > "${PREFIX}_namlist"

	cat "${PREFIX}_all_paths_ordered.txt" | tr '#' '\t' | cut -f 1 | tr '_' '\t' | grep -v "UTR" | grep -v "CDS" | cut -f 1 | uniq > "${PREFIX}_namlist"

        # Generate image:
        odgi viz -i "${PREFIX}_sorted.og" \
            -M "${PREFIX}_namlist" \
            -a 10 \
            -p "${PREFIX}_all_paths_ordered.txt" \
            -F "${PREFIX}_color_paths.temp_colors" \
            -c 6 -o "${PREFIX}_sorted.png"

    # ── Generate stats files and untangled.tsv via GFA path extraction ────────────────────────
    odgi view -i "${PREFIX}_sorted.og" -g > "${PREFIX}_sorted.gfa"

     echo "Generating stats and vcf from initial og file and GFA path coordinates (no injected features)..."
     bash "${SCRIPT_DIR}/stats.sh" ${PREFIX}

    echo "Generating untangle TSV from GFA path coordinates..."
    bash "${SCRIPT_DIR}/gfa_to_untangle_tsv.sh" \
        "${PREFIX}_sorted.gfa" \
        "${PREFIX}_sorted_untangled.tsv" \
        "${OFFSET_TABLE}"

    echo "$(date): Starting Rscript"
    Rscript "${SCRIPT_DIR}/odgi_untangle_viz.R" "${PREFIX}_sorted_untangled.tsv" "${PREFIX}" \
        --ref_start "${2}" --ref_end "${3}" \
        --offset_table "${OFFSET_TABLE}" $EXTRA_RARGS
    echo "$(date): Rscript done"

    fi

# ── Error: invalid input ───────────────────────────────────────────────────────
else
    echo "Error: provide EITHER a gene model ID OR chr start stop (≤10kb span, not both)"
    exit 1

fi
