#!/usr/bin/env bash
# 04_run_ctat_lr_fusion.sh -- genome-wide long-read fusion calling, single-cell-named reads.
# Default filters are kept: this is a positive control, so the call must survive the
# caller's standard settings rather than tuned ones.
# Runtime estimate: 4-10 h at 32 CPU for ~25 M ONT reads (minimap2 phase dominates);
#   actual wall time and peak RSS are written to logs/ctat_lr_fusion.time.log.
# RAM: plan for 64 GB. Disk: ~100-200 GB of intermediates.
set -euo pipefail
source "$(dirname "$0")/../config.sh"

reads=${WORK}/demux/reads.cb_umi_named.fastq.gz
outdir=${WORK}/ctat_LR_fusion_outdir
[[ -s "${reads}" ]] || die "missing ${reads} (run 03_demux_rename.sh)"
[[ -e "${CTAT_LIB_DIR}/ref_genome.fa.mm2" ]] || die "genome lib not prepared (run 02_get_ctat_lib.sh)"

log "ctat-LR-fusion v${CTAT_LR_VERSION}, ${THREADS} CPU"
# --no_sc_read_rename : names are already CB^UMI^readID; stop the tool re-encoding from tags.
# --vis               : igv-reports HTML of breakpoint evidence (ctat-LR-fusion.fusion_inspector_web.html).
/usr/bin/time -v "$(container)" exec -e \
    -B "${WORK}" -B "${CTAT_LIB_ROOT}" "${CTAT_SIF}" \
    ctat-LR-fusion \
        -T "${reads}" \
        --genome_lib_dir "${CTAT_LIB_DIR}" \
        --CPU "${THREADS}" \
        --vis \
        --no_sc_read_rename \
        -o "${outdir}" \
    > "${LOGS}/ctat_lr_fusion.log" 2> "${LOGS}/ctat_lr_fusion.time.log"

ls -lh "${outdir}"/ctat-LR-fusion.fusion_predictions*.tsv "${outdir}"/*.html
grep -E 'Elapsed|Maximum resident' "${LOGS}/ctat_lr_fusion.time.log"
log "ctat-LR-fusion done"
