#!/usr/bin/env bash
# 00_setup_software.sh -- container for ctat-LR-fusion + small conda env for helpers.
# Runtime: ~5-10 min (1.2 GB image pull + env solve). Disk: ~1.5 GB.
set -euo pipefail
source "$(dirname "$0")/../config.sh"

# 1. ctat-LR-fusion image, pinned tag, pulled from Docker Hub into a SIF.
#    (The Broad CTAT_SINGULARITY site only carries v1.1.1; Docker Hub carries
#     current releases, and the tag pins the exact build used in the chapter.)
mkdir -p "$(dirname "${CTAT_SIF}")"
if [[ ! -s "${CTAT_SIF}" ]]; then
    log "pulling trinityctat/ctat_lr_fusion:${CTAT_LR_VERSION}"
    "$(container)" pull "${CTAT_SIF}" "docker://trinityctat/ctat_lr_fusion:${CTAT_LR_VERSION}"
fi
"$(container)" exec -e "${CTAT_SIF}" ctat-LR-fusion --version | tee "${LOGS}/ctat_lr_fusion.version"

# 2. helper env: flexiplex (barcode/UMI demux), pigz, aria2 (resumable download), pandas.
source "${CONDA_BASE}/etc/profile.d/conda.sh"
if ! conda env list | awk '{print $1}' | grep -qx "${AUX_ENV}"; then
    log "creating conda env ${AUX_ENV}"
    conda create -y -n "${AUX_ENV}" -c conda-forge -c bioconda \
        flexiplex pigz aria2 "python>=3.10" pandas scipy
fi
conda activate "${AUX_ENV}"
{ flexiplex -h 2>&1 | head -n 3 || true; aria2c --version | head -n 1 || true; python -c 'import pandas; print("pandas", pandas.__version__)'; } \
    | tee "${LOGS}/aux_env.versions"
conda env export -n "${AUX_ENV}" > "${WORK}/aux_env.lock.yml"
log "software ready"
