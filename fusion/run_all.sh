#!/usr/bin/env bash
# run_all.sh -- run every step in order, logging wall time per step.
# Detached:  tmux new -d -s ctatlr ./run_all.sh   then  tmux attach -t ctatlr
# Steps are idempotent: re-running skips finished outputs (resumes a stalled download).
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
source "${HERE}/config.sh"

for s in 00_setup_software 01_check_inputs 02_get_ctat_lib 03_demux_rename \
         04_run_ctat_lr_fusion 05_fusion_by_cluster; do
    log "=== ${s} start ==="
    SECONDS=0
    bash "${HERE}/scripts/${s}.sh" || { rc=$?; log "=== ${s} FAILED (exit ${rc}) ==="; exit "${rc}"; }
    log "=== ${s} done in $((SECONDS / 60)) min ==="
done 2>&1 | tee -a "${LOGS}/run_all.log"

# Breakpoint views (07) are optional and run separately: they need a sorted genome
# BAM spanning the breakpoints. Set GENOME_BAM in config.sh to your full-run
# minimap2 BAM, then:  bash "${HERE}/scripts/07_breakpoint_views.sh"
