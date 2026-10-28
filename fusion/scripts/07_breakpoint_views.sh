#!/usr/bin/env bash
# 07_breakpoint_views.sh -- IGV-ready BAMs contrasting fusion-supporting reads with
# wild-type reads at the same breakpoints, tagged by cluster (CL) and read class (FS).
# In IGV: Group alignments by tag FS; Colour alignments by tag CL.
# Runtime: < 5 min. Needs a sorted genome BAM spanning the breakpoints: set
# GENOME_BAM in config.sh to your full-run minimap2 BAM (all reads).
set -euo pipefail
source "$(dirname "$0")/../config.sh"
BIN=$(cd "$(dirname "$0")/../bin" && pwd)
R=${WORK}/results; OUT=${R}/breakpoint_views; mkdir -p "${OUT}"
FUSIONS=${FUSIONS:-"RICTOR--FYB1 KATNAL1--ZC3H13 BMPR2--TYW5"}

bam=${GENOME_BAM:-$(ls "${R}"/*.sorted.bam 2>/dev/null | head -n 1 || true)}
[[ -n "${bam}" && -s "${bam}" ]] || die "no sorted genome BAM: set GENOME_BAM in config.sh to your full-run minimap2 BAM"

# shellcheck disable=SC2086
"$(container)" exec -e -B "${WORK}" -B "${BIN}" -B "$(dirname "${bam}")" "${CTAT_SIF}" \
    python3 -I "${BIN}/breakpoint_views.py" "${bam}" "${WORK}/demux/cells.cell_clusters.tsv" "${OUT}" \
        --pred "${WORK}/ctat_LR_fusion_outdir/ctat-LR-fusion.fusion_predictions.tsv" \
        --fusions ${FUSIONS} \
    2>&1 | tee "${LOGS}/breakpoint_views.log"
ls -lh "${OUT}"
