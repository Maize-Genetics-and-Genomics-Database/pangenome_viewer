#!/bin/bash

STATS=$1
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

if [[ -z "$STATS" ]]; then
    echo "Usage: bash stats.sh <prefix>"
    exit 1
fi

echo "Generating stats for: ${STATS}"

if [[ ! -f "${STATS}_all_paths.txt" ]]; then
    echo "Error: ${STATS}_all_paths.txt not found" | tee -a "${STATS}_stats.log"
    exit 1
fi
if [[ ! -f "${STATS}_sorted.og" ]]; then
    echo "Error: ${STATS}_sorted.og not found" | tee -a "${STATS}_stats.log"
    exit 1
fi

# Haplotype paths = every path except the CDS/UTR annotation paths injected for plotting.
grep -v -E "^(CDS|UTR)" "${STATS}_all_paths.txt" > "${STATS}_all_paths_haplotypes.txt"
grep    -E "^(CDS|UTR)" "${STATS}_all_paths.txt" > "${STATS}_annotation_paths.txt"

OG="${STATS}_sorted.og"
GFA="${STATS}_sorted.gfa"

# The statistics describe the extracted subgraph and its haplotype paths only. The injected
# annotation paths split nodes and add paths, steps and depth, so they must not be counted:
#   HAP_OG  = graph built from the original extracted GFA (before injection): used for the
#             counts (length, nodes, edges, paths, steps), node degree and path depth
#   SORT_OG = the sorted graph with the annotation paths dropped: used only for the layout
#             metric (mean path-node distance), which needs the sorted node order
HAP_OG="${STATS}_hap.og"
if [[ -s "${STATS}_original.gfa" ]] && odgi build -g "${STATS}_original.gfa" -o "${HAP_OG}" -O 2>>"${STATS}_stats.log"; then
    :
else
    echo "Warning: original GFA unavailable; node/edge counts include nodes split by annotation injection" | tee -a "${STATS}_stats.log"
    if [[ -s "${STATS}_annotation_paths.txt" ]]; then
        odgi paths -i "${OG}" -X "${STATS}_annotation_paths.txt" -o "${HAP_OG}"
    else
        cp "${OG}" "${HAP_OG}"
    fi
fi
SORT_OG="${STATS}_sorted_hap.og"
if [[ -s "${STATS}_annotation_paths.txt" ]]; then
    odgi paths -i "${OG}" -X "${STATS}_annotation_paths.txt" -o "${SORT_OG}"
else
    SORT_OG="${OG}"
fi

odgi stats  -i "${HAP_OG}"  -S > "${STATS}_stats.tsv"
odgi stats  -i "${SORT_OG}" -s > "${STATS}_presence.tsv"
odgi degree -i "${HAP_OG}"       > "${STATS}_node_degree.tsv"
# -R only chooses which paths are reported; -s chooses which paths are counted
odgi depth  -i "${HAP_OG}" -s "${STATS}_all_paths_haplotypes.txt" -R "${STATS}_all_paths_haplotypes.txt" > "${STATS}_path_depth.tsv"
rm -f "${HAP_OG}" "${STATS}_sorted_hap.og" "${STATS}_annotation_paths.txt"

# ── VCF ───────────────────────────────────────────────────────────────────────
deconpath=$(grep "B73" "${STATS}_all_paths_haplotypes.txt" | head -1)
NORMALIZE="${SCRIPT_DIR}/normalize_pnames.py"

VCF_GFA="${STATS}_original.gfa"
if [[ ! -f "${VCF_GFA}" ]]; then
    VCF_GFA="${GFA}"
fi

echo "VCF: path=${deconpath}" | tee -a "${STATS}_stats.log"
echo "     gfa=${VCF_GFA}" | tee -a "${STATS}_stats.log"

VG_EXIT=1
GBWT="${STATS}_original.gbwt"

if [[ -n "${deconpath}" ]] && [[ -f "${VCF_GFA}" ]]; then

    # Attempt 1: vg convert GFA | vg deconstruct
    echo "VCF attempt 1" | tee -a "${STATS}_stats.log"
    vg convert -g "${VCF_GFA}" 2>"${STATS}_vg.log" \
        | vg deconstruct -a - -p "${deconpath}" \
        > "${STATS}_variants.vcf" 2>>"${STATS}_vg.log"
    grep -q "^#CHROM" "${STATS}_variants.vcf" 2>/dev/null && VG_EXIT=0 || VG_EXIT=1

    # Attempt 2: normalize P-line names, build GBWT, vg deconstruct -g
    if [[ $VG_EXIT -ne 0 ]] && [[ -f "${NORMALIZE}" ]]; then
        echo "VCF attempt 2 (normalize names + GBWT)" | tee -a "${STATS}_stats.log"
        cat "${STATS}_vg.log" >> "${STATS}_stats.log"
        > "${STATS}_vg.log"

        NORM_GFA="${STATS}_norm.gfa"

        # Normalize path names; capture normalized B73 name from stderr mapping
        python3 "${NORMALIZE}" < "${VCF_GFA}" > "${NORM_GFA}" \
            2> "${STATS}_norm.log"
        cat "${STATS}_norm.log" >> "${STATS}_stats.log"

        # Derive normalized deconpath (strip coordinates from contig field)
        norm_deconpath=$(grep "^  ${deconpath} ->" "${STATS}_norm.log" \
            | sed 's/.*-> //' | tr -d '[:space:]')
        if [[ -z "${norm_deconpath}" ]]; then
            norm_deconpath="${deconpath}"
        fi
        echo "     norm_path=${norm_deconpath}" | tee -a "${STATS}_stats.log"

        vg gbwt -G "${NORM_GFA}" -o "${GBWT}" \
            2>>"${STATS}_vg.log"

        # Attempt 2a: normalized path as-is
        echo "VCF attempt 2a (norm path as-is)" | tee -a "${STATS}_stats.log"
        vg convert -g "${NORM_GFA}" 2>>"${STATS}_vg.log" \
            | vg deconstruct -a - -p "${norm_deconpath}" -g "${GBWT}" \
            > "${STATS}_variants.vcf" 2>>"${STATS}_vg.log"
        grep -q "^#CHROM" "${STATS}_variants.vcf" 2>/dev/null && VG_EXIT=0 || VG_EXIT=1

        # Attempt 2b: normalized path with trailing #0
        if [[ $VG_EXIT -ne 0 ]] && [[ -f "${GBWT}" ]]; then
            echo "VCF attempt 2b (norm path with #0)" | tee -a "${STATS}_stats.log"
            cat "${STATS}_vg.log" >> "${STATS}_stats.log"
            > "${STATS}_vg.log"
            vg convert -g "${NORM_GFA}" 2>>"${STATS}_vg.log" \
                | vg deconstruct -a - -p "${norm_deconpath}#0" -g "${GBWT}" \
                > "${STATS}_variants.vcf" 2>>"${STATS}_vg.log"
            grep -q "^#CHROM" "${STATS}_variants.vcf" 2>/dev/null && VG_EXIT=0 || VG_EXIT=1
        fi

        rm -f "${NORM_GFA}" "${GBWT}" "${STATS}_norm.log"
    fi

    # Attempt 3: vg deconstruct -v directly on original GFA
    if [[ $VG_EXIT -ne 0 ]]; then
        echo "VCF attempt 3 (vg deconstruct -v)" | tee -a "${STATS}_stats.log"
        cat "${STATS}_vg.log" >> "${STATS}_stats.log"
        > "${STATS}_vg.log"
        vg deconstruct -a -v "${VCF_GFA}" -p "${deconpath}" \
            > "${STATS}_variants.vcf" 2>"${STATS}_vg.log"
        grep -q "^#CHROM" "${STATS}_variants.vcf" 2>/dev/null && VG_EXIT=0 || VG_EXIT=1
    fi

    if [[ $VG_EXIT -ne 0 ]]; then
        echo "Warning: all vg deconstruct attempts failed" | tee -a "${STATS}_stats.log"
        cat "${STATS}_vg.log" >> "${STATS}_stats.log"
        printf "##fileformat=VCFv4.2\n" > "${STATS}_variants.vcf"
    else
        N_VAR=$(grep -vc '^#' "${STATS}_variants.vcf" 2>/dev/null || echo 0)
        echo "VCF generated: ${N_VAR} variants" | tee -a "${STATS}_stats.log"
        grep "^#CHROM" "${STATS}_variants.vcf" >> "${STATS}_stats.log" || true
    fi

else
    echo "Warning: skipping vg (no B73 path or no GFA)" | tee -a "${STATS}_stats.log"
    printf "##fileformat=VCFv4.2\n" > "${STATS}_variants.vcf"
fi

# ── Stats visualization ───────────────────────────────────────────────────────
echo "Generating stats visualization..."
Rscript "${SCRIPT_DIR}/stats_viz.R" "${STATS}" "${STATS}" 2>> "${STATS}_stats.log" \
    && echo "stats_viz.R complete" \
    || echo "Warning: stats_viz.R failed"

echo "Stats complete for: ${STATS}"
ls -lh "${STATS}_stats.tsv" "${STATS}_node_degree.tsv" \
        "${STATS}_path_depth.tsv" "${STATS}_variants.vcf" \
        "${STATS}_stats_panel.png" 2>&1 | tee -a "${STATS}_stats.log"
