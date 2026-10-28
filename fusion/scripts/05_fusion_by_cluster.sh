#!/usr/bin/env bash
# 05_fusion_by_cluster.sh -- per-cell attribution of every fusion call.
# Maps each call's supporting reads -> cell barcode -> Leiden cluster, so that
# single-cluster (candidate genuine) calls can be told from multi-cluster
# (candidate chimera) calls. Runtime: < 1 min.
set -euo pipefail
source "$(dirname "$0")/../config.sh"
activate_aux
BIN=$(cd "$(dirname "$0")/../bin" && pwd)
R=${WORK}/results; mkdir -p "${R}"
# genome-wide run (default filters), tabulated per cluster
for run in genomewide:ctat_LR_fusion_outdir; do
    tag=${run%%:*}; pred=${WORK}/${run#*:}/ctat-LR-fusion.fusion_predictions.tsv
    if [[ ! -s "${pred}" ]]; then log "skip ${tag}: no ${pred}"; continue; fi
    log "== ${tag} =="
    python -I "${BIN}/fusion_by_cluster.py" "${pred}" "${WORK}/demux/cells.cell_clusters.tsv" \
        --target RICTOR--FYB1 --out "${R}/scmixology2.${tag}"
done 2>&1 | tee "${LOGS}/fusion_by_cluster.log"
log "results in ${R}"
