# Dedicated long-read fusion detection

`fusion_screen.py` is a fast first pass on SQANTI's `fusion` category. It is a
screen, not validation: the category also catches read-through transcription
and chimeric-mapping artefacts. For a defensible fusion call in the chapter,
run a purpose-built long-read caller on the aligned/raw reads and report its
result alongside (or in place of) the SQANTI screen.

## Recommended: ctat-LR-fusion (long-read, single-cell aware)

The best fit for scLR-seq: it is built for long reads and takes the 10x
cell barcode + UMI, so it reports fusions **per cell** — letting you show that
a genuine rearrangement is confined to a single Leiden cluster (i.e. one cell
line) rather than inferring it from a bulk read tally. Part of the Trinity
CTAT toolkit.

```bash
# genome_lib_dir = a CTAT genome library matching your assembly (GRCh38)
ctat-LR-fusion \
    --transcripts ERR9958136.fastq.gz \
    --genome_lib_dir /refs/GRCh38_gencode_vXX_CTAT_lib \
    --CB_UMI 10x \                 # emit per-cell-barcode fusion evidence
    --vis \                        # igv-report visualisation of the junction
    --output ctat_LR_fusion_out \
    --CPU 16
```

Key output: `ctat-LR-fusion.fusion_predictions.tsv` (fusion gene pair, breakpoint,
supporting reads) plus a per-cell-barcode breakdown when `--CB_UMI` is set.
Cross-tabulate the barcodes against your Leiden clusters to see which fusions
concentrate in one cluster (candidate genuine rearrangements) and which spread
across all clusters (candidate library chimeras).

## Alternative: LongGF (fast, BAM-based)

Lightweight; takes a **name-sorted** alignment BAM (minimap2 `-ax splice`).
No single-cell awareness — you get bulk fusion candidates, then intersect the
supporting read names with your barcode table yourself.

```bash
samtools sort -n -@8 aligned.bam -o aligned.namesorted.bam
# args: GTF  BAM  min_overlap_len  bin_size  min_map_len  [pseudogene] [secondary]
LongGF gencode.v48.annotation.gtf aligned.namesorted.bam 100 50 100 0 0 \
    > longgf_fusions.log
```

## Alternative: JAFFAL (JAFFA for long reads)

Assembly/alignment hybrid tuned for noisy long reads; robust but heavier.

```bash
bpipe run /path/to/JAFFA/JAFFAL.groovy ERR9958136.fastq.gz
# -> jaffa_results.csv (fusion gene, breakpoints, classification, spanning reads)
```

## What to report in the chapter

1. The SQANTI fusion-category count (screen) and the leading candidates.
2. The dedicated caller's output (ctat-LR-fusion preferred) with the
   breakpoint and supporting-read count per gene pair.
3. The per-cell/per-cluster distribution of each candidate — the point that
   only long-read single-cell makes: a genuine rearrangement is restricted to
   one cluster, whereas a chimera is smeared across all of them.
4. The honest caveat: fusion category != validated fusion; callers disagree on
   borderline events; single-cluster confinement is supporting evidence, not
   proof, and orthogonal confirmation (karyotype, DNA-level breakpoint) is
   needed before claiming a novel fusion.
