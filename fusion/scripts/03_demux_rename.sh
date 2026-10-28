#!/usr/bin/env bash
# 03_demux_rename.sh -- assign CB/UMI to each read and encode them as CB^UMI^readID.
# Barcodes are matched against the cells in the cluster table, so every fusion read
# that comes out of ctat-LR-fusion can be placed in a Leiden cluster.
# Runtime: flexiplex on 25 M reads with a known list ~1-2 h at 32 threads; rename ~20 min.
# RAM: < 8 GB. Disk: ~2x the input FASTQ.
set -euo pipefail
source "$(dirname "$0")/../config.sh"
activate_aux
BIN=$(cd "$(dirname "$0")/../bin" && pwd)
D=${WORK}/demux; mkdir -p "${D}"; cd "${D}"

[[ -n "${CLUSTERS}" ]] || die "CLUSTERS unset in config.sh (run 01_check_inputs.sh)"
python -I "${BIN}/make_whitelist.py" "${CLUSTERS}" "${D}/cells" ${CLUSTER_ARGS:-} \
    2>&1 | tee "${LOGS}/whitelist.log"

if [[ -n "${FLEXIPLEX_FQ}" ]]; then
    demux=${FLEXIPLEX_FQ}
    log "reusing upstream flexiplex output (must have been run against the same cell list)"
else
    demux=${D}/flexiplex.fastq.gz
    if [[ ! -s "${demux}" ]]; then
        log "flexiplex -d 10x3v3 against $(wc -l < cells.whitelist.txt) known cells"
        # 10x3v3 preset = -x CTACACGACGCTCTTCCGATCT -b 16?  -u 12? -x TTTTTTTTT -f 8 -e 2
        pigz -dc -p 4 "${READS}" \
            | /usr/bin/time -v flexiplex -d 10x3v3 -k cells.whitelist.txt -p "${THREADS}" 2> "${LOGS}/flexiplex.log" \
            | pigz -p 8 > "${demux}.tmp"
        mv "${demux}.tmp" "${demux}"
    fi
fi

out=${D}/reads.cb_umi_named.fastq.gz
if [[ ! -s "${out}" ]]; then
    log "renaming to CB^UMI^readID"
    pigz -dc "${demux}" | python -I "${BIN}/flexiplex_to_ctat_names.py" 2> "${LOGS}/rename.log" \
        | pigz -p 8 > "${out}.tmp"
    mv "${out}.tmp" "${out}"
fi
cat "${LOGS}/rename.log"
log "example header: $(pigz -dc "${out}" | head -n 1)"
log "demux done: ${out}"
