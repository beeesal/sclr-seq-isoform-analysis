# config.sh -- edit paths here only; every script sources this file.
# Per-cell fusion attribution on scmixology2 with ctat-LR-fusion (single-cell mode).

# ---- inputs -------------------------------------------------------------------
export PROJ=/path/to/your/project
export READS=${PROJ}/data/ERR9958136.fastq.gz            # raw ONT reads, 25,164,948
# barcode -> Leiden cluster table from the full-depth run (5 clusters = 5 cell lines)
export CLUSTERS=${PROJ}/full_run_analysis/percell_design_allclusters.tsv
export CLUSTER_ARGS="--barcode-col sampleID --cluster-col condition"                 # e.g. "--barcode-col cell --cluster-col leiden"
                                                         # if auto-detection picks the wrong columns
export FLEXIPLEX_FQ=""                                   # optional: existing flexiplex-demultiplexed FASTQ
                                                         # from upstream; empty = run flexiplex here
export GENOME_BAM=""                                     # optional: full-run minimap2 genome BAM (ALL reads)
                                                         # for 07 breakpoint views; set to your full-run minimap2 BAM

# ---- outputs ------------------------------------------------------------------
export WORK=${PROJ}/fusion_ctatLR                         # everything this pipeline writes
export LOGS=${WORK}/logs

# ---- software (pinned for reproducibility) ------------------------------------
export CTAT_LR_VERSION=1.6.0                             # docker://trinityctat/ctat_lr_fusion:<tag>
export CTAT_SIF=${WORK}/containers/ctat_lr_fusion_v${CTAT_LR_VERSION}.sif
export CONDA_BASE=/path/to/miniconda3
export AUX_ENV=ctatlr_aux                                # flexiplex, pigz, aria2, pandas

# ---- CTAT genome lib (GRCh38, GENCODE v44, plug-n-play) ------------------------
export CTAT_LIB_NAME=GRCh38_gencode_v44_CTAT_lib_Oct292023
export CTAT_LIB_URL=https://data.broadinstitute.org/Trinity/CTAT_RESOURCE_LIB/${CTAT_LIB_NAME}.plug-n-play.tar.gz
export CTAT_LIB_ROOT=${WORK}/ctat_genome_lib
export CTAT_LIB_DIR=${CTAT_LIB_ROOT}/${CTAT_LIB_NAME}.plug-n-play/ctat_genome_lib_build_dir

# ---- resources ----------------------------------------------------------------
export THREADS=32

# ---- helpers ------------------------------------------------------------------
mkdir -p "${WORK}" "${LOGS}"
log() { printf '[%s] %s\n' "$(date '+%F %T')" "$*"; }
die() { log "ERROR: $*"; exit 1; }
container() {  # singularity or apptainer, whichever the HPC provides
    if command -v apptainer >/dev/null; then echo apptainer
    elif command -v singularity >/dev/null; then echo singularity
    else die "neither apptainer nor singularity on PATH (try: module load singularity)"; fi
}
activate_aux() { source "${CONDA_BASE}/etc/profile.d/conda.sh" && conda activate "${AUX_ENV}"; }
