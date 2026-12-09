#!/bin/bash
#SBATCH --job-name=cactus_NAM
#SBATCH --array=1-10                 # one task per chromosome
#SBATCH --time=72:00:00              # chr1 and chr10 each took about 49 h
#SBATCH --cpus-per-task=[N]          # set for your cluster
#SBATCH --mem=[N]G                   # set for your cluster
#SBATCH --output=cactus_chr%a_%j.out
#SBATCH --mail-type=BEGIN,END,FAIL
#
# Build the NAM pangenome graph for one chromosome with Minigraph-Cactus.
#
# Usage:  CHR_DIR=/path/to/chr_dir OUT_DIR=/path/to/graphs CACTUS_SIF=/path/to/cactus_v3.1.4.sif \
#         sbatch 03_cactus_pangenome.sbatch
#   CHR_DIR     folder from 01/02 (contains chrN/chrN.txt)
#   OUT_DIR     output folder; results go to OUT_DIR/NAM_chrN/
#   CACTUS_SIF  Cactus image (we used v3.1.4, run with Toil 9.1.2):
#               apptainer pull cactus_v3.1.4.sif docker://quay.io/comparative-genomics-toolkit/cactus:v3.1.4
#   JOBSTORE_ROOT (optional) fast local scratch for the Toil job store; default /tmp
#
# Settings: B73 is the reference; default clipping (unaligned sequence >= 10 kb removed
# from non-reference haplotypes); no allele-frequency filter. Outputs include the clipped
# graph (.gfa.gz, .gbz, .xg), the per-chromosome odgi graph, a VCF and the unclipped
# alignment (NAM_chrN.full.hal).

set -euo pipefail
module load apptainer        # adjust for your cluster

: "${CHR_DIR:?set CHR_DIR}" "${OUT_DIR:?set OUT_DIR}" "${CACTUS_SIF:?set CACTUS_SIF}"
CHR="chr${SLURM_ARRAY_TASK_ID}"
JOBSTORE="${JOBSTORE_ROOT:-/tmp}/${USER}_cactus_js_${CHR}"
rm -rf "$JOBSTORE"
mkdir -p "$OUT_DIR"

apptainer exec --bind "${JOBSTORE_ROOT:-/tmp}" --bind "$CHR_DIR" --bind "$OUT_DIR" "$CACTUS_SIF" \
    cactus-pangenome "$JOBSTORE" "$CHR_DIR/$CHR/$CHR.txt" \
        --outDir "$OUT_DIR/NAM_$CHR" \
        --outName "NAM_$CHR" \
        --reference B73 \
        --vcf --gfa --gbz --xg --chrom-og

# Record the versions used next to the outputs
apptainer exec "$CACTUS_SIF" pip show cactus toil 2>/dev/null \
    | grep -E '^(Name|Version):' > "$OUT_DIR/NAM_$CHR/versions.txt" || true
