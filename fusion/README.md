# Per-cell fusion attribution: ctat-LR-fusion on scmixology2

This pipeline runs a dedicated long-read fusion caller (ctat-LR-fusion) on the
scmixology2 reads, encodes the 10x cell barcode and UMI into each read name so
that calls can be resolved **per cell**, and then asks, for every candidate
fusion, whether its supporting reads are confined to a single Leiden cluster
(one cell line) or spread across all of them.

The distinction is the whole point: a genuine somatic rearrangement is carried
by one line and concentrates in that line's cluster, whereas a reverse-
transcription / template-switch chimera or a mapping artefact is smeared across
clusters. Short-read single-cell cannot make this call; long reads spanning the
junction, tagged with the cell barcode, can.

## Inputs

| | |
|---|---|
| Reads | `ERR9958136.fastq.gz` (scmixology2, 25.16 M reads) |
| Barcode whitelist | 182-cell flexiplex knee-filtered whitelist |
| Cell → cluster table | 5 Leiden clusters (gene-level), from `build_percell_all.py` |
| Reference | GRCh38 / GENCODE v44 CTAT genome library |
| Caller | ctat-LR-fusion v1.6.0 (Singularity) |

## Pipeline

Configured through `config.sh` (paths, container and reference-library
locations, the cluster table). Edit it once, then:

```bash
bash run_all.sh      # runs the steps below in order, logging per-step time
```

| Step | Script | Does |
|---|---|---|
| 0 | `scripts/00_setup_software.sh` | pull/locate the ctat-LR-fusion container |
| 1 | `scripts/01_check_inputs.sh` | sanity-check reads, whitelist, cluster table |
| 2 | `scripts/02_get_ctat_lib.sh` | fetch/verify the GRCh38 CTAT genome library |
| 3 | `scripts/03_demux_rename.sh` | demux with flexiplex; rewrite read names as `CB^UMI^readID` |
| 4 | `scripts/04_run_ctat_lr_fusion.sh` | genome-wide ctat-LR-fusion with `--CB_UMI` |
| 5 | `scripts/05_fusion_by_cluster.sh` | map supporting reads → barcodes → clusters |
| 7 | `scripts/07_breakpoint_views.sh` | breakpoint / read-support views for the single-cluster calls |

`bin/` holds the helpers these call:

```
bin/make_whitelist.py            build/format the barcode whitelist
bin/flexiplex_to_ctat_names.py   rewrite read names to CB^UMI^readID for ctat
bin/fusion_by_cluster.py         per-cell attribution: reads -> barcode -> cluster
bin/breakpoint_views.py          breakpoint / junction read views
bin/plot_fusion_reads.py         per-cluster read-count heatmap (chapter Figure 5a)
```

## Expected output

The genome-wide run calls on the order of **269 fusion gene pairs**. The
per-cluster attribution (`05`) separates them into:

- **Single-cluster calls** — reads confined (≥ ~80%) to one cluster. These are
  the candidate genuine rearrangements, e.g. RICTOR–FYB1 in the A549 cluster.
  Their breakpoints and read support are shown by `07` (chapter Figure 5b).
- **Multi-cluster calls** — reads spread across clusters (e.g. FTL-containing
  pairs). These behave as library chimeras and are reported as such.

Key files:

- `*.fusion_predictions.tsv` — ctat-LR-fusion calls (gene pair, breakpoint, reads).
- `*.by_cluster.tsv` — per-cluster read tally for each fusion.
- the per-cluster heatmap PNG (Figure 5a).

## Runtime / resources (our run)

| Step | Wall time | Peak RAM | Disk |
|---|---|---|---|
| 02 CTAT library | download-bound | — | ~30 GB |
| 03 demux + rename | ~1–2 h | < 16 GB | ~30 GB |
| 04 genome-wide ctat-LR-fusion | ~6–12 h | ~50 GB | ~40 GB |
| 05 + 07 attribution / views | minutes | < 8 GB | small |

## Caveats

- **Screen vs validation.** A fusion call — even from a dedicated caller — is a
  candidate. Callers disagree on borderline events; single-cluster confinement
  is supporting evidence, not proof. A novel-fusion claim needs orthogonal
  confirmation (karyotype, DNA-level breakpoint).
- **Cluster ≠ cell line without independent labelling.** Concentration of a
  fusion's reads in one cluster shows the event is cell-type-restricted. Naming
  that cluster after a specific line requires independent support (SNP-based
  demultiplexing, e.g. vireo/souporcell, or the published cell-line
  assignments) — not the fusion itself.
- **`--min_FFPM` scales with library size.** ctat-LR-fusion's default abundance
  filter is expressed per million input reads, so on a 25 M-read library it sets
  a non-trivial absolute read floor. A real fusion carried by only a handful of
  cells can fall below it; relax the filter if you are probing the detection
  limit, and treat anything near the floor with care.
- **Annotation.** The CTAT library uses GENCODE v44; the isoform analysis used
  v48. Gene identities are unaffected.
