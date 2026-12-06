# Single-cell long-read sequencing analysis

Companion code for the book chapter **"Computational Analysis of Single-Cell
Long-Read Sequencing Data"** (S. Bhatia & U. Schmitz), *RNA Bioinformatics*,
3rd ed., Methods in Molecular Biology.

This repository reproduces the downstream analysis presented in the chapter,
from preprocessing through to differential transcript usage, the functional
consequences of isoform switching, and fusion detection, using the published
**scmixology2** dataset.

---

## Dataset

| | |
|---|---|
| Dataset | scmixology2 — five human lung adenocarcinoma lines (HCC827, H1975, H838, A549, H2228) |
| Chemistry | 10x Genomics 3′ v3 + Oxford Nanopore PromethION |
| Source | Tian *et al.* 2021 (FLAMES); rebasecalled by You *et al.* 2023 (BLAZE) |
| Reads | ENA run **ERR9958136** (PRJEB54718), 25,164,948 reads |
| Reference | GRCh38 primary assembly + GENCODE v48 (isoform analysis); GRCh38/GENCODE v44 CTAT library (fusion) |
| Cells | 182 (flexiplex knee-filtered whitelist); 5 Leiden clusters |

The full dataset is used throughout; a small read subset can be used for a quick
end-to-end trial while setting up the pipeline.

---

## Requirements

Install tools in isolated conda/mamba environments or containers (see
`environment/`). Key dependencies:

- **Preprocessing / QC:** spl-IsoQuant, SQANTI3, minimap2, flexiplex, samtools
- **Single-cell (Python):** scanpy, leidenalg, anndata, pandas, numpy, scipy, pysam
- **DTU / consequences (R ≥ 4.4):** satuRn, IsoformSwitchAnalyzeR, sva,
  BSgenome.Hsapiens.UCSC.hg38, scisorseqR
- **Fusion:** ctat-LR-fusion v1.6.0 (Docker/Singularity), the matching CTAT
  genome library, aria2, pigz

> Record exact versions and pin your environments (see Notes in the chapter).
> Isoform-level results can be sensitive to software and annotation versions.

---

## Configuration

All scripts resolve paths from a single environment variable:

```bash
export BOOKCHAPTER_DIR=/path/to/your/project
```

The fusion pipeline is configured through `fusion/config.sh` (paths, cluster
table, container and reference-library locations). Edit it once before running.

---

## Pipeline

Run in order. Headline numbers from our run are given so you can confirm
reproduction. Preprocessing (steps 1–2) is the heavy part; the downstream
analysis scripts (steps 3–6) run in minutes against those outputs.

### 1. Preprocessing and quantification (spl-IsoQuant)

Per-cell quantification against the reference, and a parallel pseudobulk run for
transcript discovery + SQANTI-ready output:

```bash
# per-cell quantification (reference)
splisoquant.py --reference GRCh38.primary_assembly.genome.fa \
  --genedb gencode.v48.primary_assembly.annotation.gtf --complete_genedb \
  --fastq ERR9958136.fastq.gz --barcode_whitelist whitelist_182.txt \
  --mode tenX_v3 --data_type nanopore -o spl_isoquant -t 16

# parallel pseudobulk run: discovery + SQANTI output
splisoquant.py --reference GRCh38.primary_assembly.genome.fa \
  --genedb gencode.v48.primary_assembly.annotation.db --complete_genedb \
  --fastq ERR9958136.fastq.gz --barcode_whitelist whitelist_182.txt \
  --mode tenX_v3 --data_type nanopore \
  --analysis quantification transcript_discovery --sqanti_output \
  -o spl_isoquant_discovery -t 16
```
Expected: 25,164,948 reads → 77.0% barcoded → **5,081,581 unique molecules**
across 182 cells; per-cell isoform matrix of **51,430** transcripts.

### 2. Structural QC and classification (SQANTI3)

```bash
sqanti3_qc.py --isoforms discovered.gtf \
  --refGTF gencode.v48.primary_assembly.annotation.gtf \
  --refFasta GRCh38.primary_assembly.genome.fa \
  -d sqanti_out -o scmix --report skip
```
Expected: **68,603** classified transcripts — 67.0% FSM, 12.9% ISM, 16.5% novel
(8.0% NIC + 8.5% NNIC), remainder antisense/genic/fusion/intergenic.

### 3. Per-cell matrices and clustering

```bash
python3 -I scripts/build_percell_all.py        # per-cell gene & isoform matrices
# gene- and isoform-level Leiden clustering (scanpy); see chapter §3.5–3.6
```
Expected: **182 cells, 5 clusters** (45 / 36 / 39 / 44 / 18).

### 4. Differential transcript usage (satuRn + SVA)

```bash
/usr/bin/Rscript scripts/dtu_saturn_all_sva.R
```
Expected: svaseq estimates **16 surrogate variables** → **665** genes with
significant DTU across the five clusters (per-pair 61–219). A ΔΠ-based DIE
cross-check (scisorseqR) recovers a concordant core (~two-thirds).

### 5. Functional consequences of isoform switching (IsoformSwitchAnalyzeR)

```bash
/usr/bin/Rscript scripts/isa2_switch_consequences.R
```
Expected: **633 / 665** switching genes carry a predicted consequence;
alternative-splicing events are dominated by ATSS (1,929) and ATTS (1,645).

### 6. Fusion detection

A fast SQANTI structural-category screen, then the dedicated per-cell caller:

```bash
# quick screen (SQANTI fusion category): reports count + gene pairs
python3 -I scripts/fusion_screen.py            # expected: 338 fusion-category transcripts

# dedicated, per-cell fusion calling (ctat-LR-fusion); see fusion/
cd fusion && bash run_all.sh                    # expected: 269 fusion gene pairs
```
Per-cell attribution confines genuine rearrangements to a single cell line
(e.g. RICTOR–FYB1 in A549) and exposes library chimeras spread across all lines.
See `fusion/README` for the step scripts, runtimes and resource needs.

---

## Repository structure

```
scripts/
  build_percell_all.py            per-cell gene & isoform matrices
  dtu_saturn_all_sva.R            DTU: satuRn + svaseq (SVA correction)
  isa2_switch_consequences.R      switch consequences + AS-event decomposition
  subset_gtf.py                   restrict GTF to quantified transcripts (ISA2 input)
  fusion_screen.py                SQANTI fusion-category screen
  fusion_callers.md               notes on dedicated long-read fusion callers
fusion/                           ctat-LR-fusion pipeline
  config.sh                       all paths, versions, cluster table
  run_all.sh                      runs the steps in order, logs per-step time
  scripts/00_*.sh .. 07_*.sh      setup, inputs, reference, barcodes, calling, attribution
  bin/*.py                        per-cell attribution, breakpoint views, figures
environment/                      conda environment files
```

---

## Citation

If you use this code, please cite the chapter:

> Bhatia S., Schmitz U. Computational Analysis of Single-Cell Long-Read
> Sequencing Data. In: *RNA Bioinformatics*, 3rd ed. Methods in Molecular
> Biology. Springer (in press).

and the underlying tools (spl-IsoQuant, SQANTI3, satuRn, IsoformSwitchAnalyzeR,
scisorseqR, ctat-LR-fusion, flexiplex, scanpy), as listed in the chapter.

## Setup

Two environments cover the workflow:

1. **Python** (clustering inputs, per-cell matrices, QC, fusion attribution):
   ```bash
   conda env create -f environment.yml
   conda activate sclr-seq
   ```
2. **R** (clustering, differential transcript usage, switch consequences):
   ```bash
   Rscript setup_R.R
   ```

Command-line tools (spl-IsoQuant, SQANTI3, minimap2, samtools, flexiplex,
ctat-LR-fusion) are installed separately per their own documentation.

Script paths are **relative** — run scripts from the repository root, or edit the
path variables at the top of each script to point at your data.
