#!/usr/bin/env bash
# 02_get_ctat_lib.sh -- download, verify, unpack the CTAT genome lib; build the minimap2 index.
# Runtime: download 36 GB (1-6 h depending on link) + untar ~30 min + mm2 index ~30-60 min.
# Disk: ~36 GB tarball + ~70 GB unpacked (tarball deleted afterwards only if KEEP_TARBALL=0).
# RAM: ~16 GB for the minimap2 index build.
set -euo pipefail
source "$(dirname "$0")/../config.sh"
activate_aux
mkdir -p "${CTAT_LIB_ROOT}"; cd "${CTAT_LIB_ROOT}"
tarball=$(basename "${CTAT_LIB_URL}")

# 1. Resumable, multi-connection download. aria2c resumes from its .aria2 control file
#    after a stall or a killed session; re-running this script simply continues.
if [[ ! -e "${tarball}.ok" ]]; then
    log "downloading ${CTAT_LIB_URL}"
    for attempt in 1 2 3 4 5; do
        aria2c --continue=true --max-connection-per-server=8 --split=8 --min-split-size=100M \
               --max-tries=0 --retry-wait=30 --timeout=120 --file-allocation=none \
               --summary-interval=300 -o "${tarball}" "${CTAT_LIB_URL}" && break
        log "aria2c attempt ${attempt} failed; retrying in 60 s"; sleep 60
    done
    [[ ! -e "${tarball}.aria2" ]] || die "download incomplete (control file still present)"

    # 2. Integrity. Broad publishes .md5sum for older libs but (as of Oct 2026) not for v44.
    #    Use it if it has appeared; otherwise verify the gzip stream end-to-end and record
    #    our own SHA-256 so chapter readers can check against it.
    if wget -q -O "${tarball}.md5sum" "${CTAT_LIB_URL}.md5sum" && [[ -s "${tarball}.md5sum" ]]; then
        log "verifying against published md5"
        expected=$(awk '{print $1}' "${tarball}.md5sum")
        observed=$(md5sum "${tarball}" | awk '{print $1}')
        [[ "${expected}" == "${observed}" ]] || die "md5 mismatch: ${observed} != ${expected}"
    else
        rm -f "${tarball}.md5sum"
        log "no published md5; testing gzip integrity"
        pigz -t -p "${THREADS}" "${tarball}" || die "gzip integrity test failed -- delete and re-download"
    fi
    sha256sum "${tarball}" | tee "${tarball}.sha256" > "${LOGS}/ctat_lib.sha256"
    touch "${tarball}.ok"
fi

# 3. Unpack.
if [[ ! -d "${CTAT_LIB_DIR}" ]]; then
    log "unpacking"
    tar -I "pigz -p ${THREADS}" -xf "${tarball}"
fi
[[ -s "${CTAT_LIB_DIR}/ref_genome.fa" ]] || die "unexpected lib layout: ${CTAT_LIB_DIR}"
[[ "${KEEP_TARBALL:-1}" == 1 ]] || rm -f "${tarball}"

# 4. One-off minimap2 index (ref_genome.fa.mm2) for ctat-LR-fusion.
#    The argument check demands -T even with --prep_reference_only; the reads are not read.
if [[ ! -e "${CTAT_LIB_DIR}/ref_genome.fa.mm2" || ! -e "${CTAT_LIB_DIR}/ref_annot.gtf.mm2.splice.bed" ]]; then  # v44 plug-n-play ships both
    log "building minimap2 index (--prep_reference_only)"
    /usr/bin/time -v "$(container)" exec -e -B "${CTAT_LIB_ROOT}" -B "$(dirname "${READS}")" "${CTAT_SIF}" \
        ctat-LR-fusion -T "${READS}" --genome_lib_dir "${CTAT_LIB_DIR}" \
                       --prep_reference_only --CPU "${THREADS}" \
        2>&1 | tee "${LOGS}/prep_reference.log"
fi
[[ -e "${CTAT_LIB_DIR}/ref_genome.fa.mm2" ]] || die "minimap2 index missing after prep"
log "CTAT genome lib ready: ${CTAT_LIB_DIR}"
