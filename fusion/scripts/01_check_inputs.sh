#!/usr/bin/env bash
# 01_check_inputs.sh -- verify every input exists before anything long-running starts.
# Runtime: < 2 min (read count is skipped unless COUNT_READS=1, which adds ~5 min).
set -euo pipefail
source "$(dirname "$0")/../config.sh"

[[ -s "${READS}" ]] || die "reads not found: ${READS}"
log "reads: ${READS} ($(du -h "${READS}" | cut -f1))"
log "first read header: $(zcat "${READS}" | head -n 1)"

if [[ "${COUNT_READS:-0}" == 1 ]]; then
    n=$(( $(zcat "${READS}" | wc -l) / 4 ))
    log "read count: ${n} (expected 25,164,948)"
fi

# Locate the barcode -> cluster table if not given.
if [[ -z "${CLUSTERS}" ]]; then
    log "searching for cluster tables under ${PROJ}"
    find "${PROJ}" \( -iname '*percell*allclusters*' -o -iname '*cluster*' -o -iname '*umap*' \) \
        -type f \( -name '*.csv' -o -name '*.tsv' -o -name '*.txt' -o -name '*.gz' \) 2>/dev/null \
        | grep -v "${WORK}" | tee "${LOGS}/cluster_table_candidates.txt"
    die "set CLUSTERS in config.sh to the correct file from the list above, then re-run"
fi
[[ -s "${CLUSTERS}" ]] || die "cluster table not found: ${CLUSTERS}"
log "cluster table: ${CLUSTERS}"
head -n 3 "${CLUSTERS}"

if [[ -n "${FLEXIPLEX_FQ}" ]]; then
    [[ -s "${FLEXIPLEX_FQ}" ]] || die "FLEXIPLEX_FQ set but missing: ${FLEXIPLEX_FQ}"
    log "reusing upstream flexiplex output: ${FLEXIPLEX_FQ}"
    log "header: $(zcat -f "${FLEXIPLEX_FQ}" | head -n 1)"
fi
log "inputs OK"
