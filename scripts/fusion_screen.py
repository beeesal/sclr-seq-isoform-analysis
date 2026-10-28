#!/usr/bin/env python3
# =============================================================================
# fusion_screen.py
#
# Cluster-resolved screen for fusion transcripts, using files you already have:
#   * the SQANTI3 classification table  (structural_category == "fusion")
#   * the per-cell isoform count matrix + the cell->cluster design
#
# Purpose in the chapter: a fast first pass that points you at candidate
# fusion transcripts and shows how their reads distribute across the Leiden
# clusters (i.e. across the cell lines). A rearrangement genuinely carried by
# one line concentrates in that line's cluster; a library chimera or mapping
# artefact spreads across clusters.
#
# IMPORTANT METHODOLOGICAL CAVEAT (state this in the chapter):
#   SQANTI's "fusion" structural category flags a transcript spanning two
#   annotated genes. That is a SCREEN, not validation: it also catches
#   read-through transcription and mapping artefacts. For a definitive call,
#   run a dedicated long-read fusion caller (JAFFAL, LongGF, or ctat-LR-fusion)
#   on the aligned reads - see fusion_callers.md for the invocations. This
#   script is the fast first pass that points you at the candidates.
#
# Usage:
#   python3 -I fusion_screen.py
# Paths can be overridden with environment variables (see below).
# =============================================================================

import os
import sys
import pandas as pd

PROJ = os.environ.get("BOOKCHAPTER_DIR", ".")

# SQANTI3 classification table (sqanti3_qc.py output: *_classification.txt)
SQANTI = os.environ.get(
    "SQANTI_CLASS",
    os.path.join(PROJ, "results", "sqanti", "OUT_classification.txt"))

# per-cell isoform counts (rows = isoform IDs, cols = cell barcodes) and the
# cell -> cluster table, as built by build_percell_all.py
COUNTS = os.environ.get(
    "PERCELL_COUNTS",
    os.path.join(PROJ, "scripts", "percell_counts_allclusters.tsv"))
DESIGN = os.environ.get(
    "PERCELL_DESIGN",
    os.path.join(PROJ, "scripts", "percell_design_allclusters.tsv"))

OUT_DIR = os.environ.get("FUSION_OUT",
                         os.path.join(PROJ, "results", "fusion"))
os.makedirs(OUT_DIR, exist_ok=True)


def die(msg):
    sys.stderr.write("ERROR: " + msg + "\n")
    sys.exit(1)


def find_col(cols, *candidates):
    """Case-insensitive column lookup; returns the real name or None."""
    low = {c.lower(): c for c in cols}
    for cand in candidates:
        if cand.lower() in low:
            return low[cand.lower()]
    return None


# ---- load SQANTI classification ---------------------------------------------
if not os.path.exists(SQANTI):
    die(f"SQANTI classification not found: {SQANTI}\n"
        "Set SQANTI_CLASS to the sqanti3_qc.py *_classification.txt file.")

sq = pd.read_csv(SQANTI, sep="\t", dtype=str, low_memory=False)
iso_col = find_col(sq.columns, "isoform")
cat_col = find_col(sq.columns, "structural_category")
gene_col = find_col(sq.columns, "associated_gene")
if not all([iso_col, cat_col, gene_col]):
    die("SQANTI table missing one of: isoform / structural_category / "
        f"associated_gene. Found columns: {list(sq.columns)[:12]} ...")

fusion = sq[sq[cat_col].str.lower() == "fusion"].copy()
print(f"SQANTI fusion-category transcripts: {len(fusion)}")
if len(fusion) == 0:
    die("No fusion-category transcripts in the SQANTI table - nothing to screen.")

# associated_gene for a fusion is the joined partners, e.g. "GENEA_GENEB".
fusion["gene_pair"] = fusion[gene_col].fillna("NA")
fusion_isos = fusion[iso_col].tolist()

# ---- load per-cell counts + design ------------------------------------------
if not (os.path.exists(COUNTS) and os.path.exists(DESIGN)):
    die(f"Per-cell counts/design not found:\n  {COUNTS}\n  {DESIGN}")

cnt = pd.read_csv(COUNTS, sep="\t", index_col=0)
des = pd.read_csv(DESIGN, sep="\t")

# design: expect a cell-id column and a cluster/condition column
cell_col = find_col(des.columns, "cell", "cell_id", "cellid", "barcode", "sample", "sampleid", "sample_id")
clus_col = find_col(des.columns, "cluster", "condition", "group", "cell_type")
if not all([cell_col, clus_col]):
    die(f"Design needs a cell column and a cluster column. Found: {list(des.columns)}")
cell2clus = dict(zip(des[cell_col].astype(str), des[clus_col].astype(str)))

# align count columns to clusters
cols = [c for c in cnt.columns if str(c) in cell2clus]
if not cols:
    die("No overlap between count-matrix columns and design cell IDs - "
        "check that both use the same barcode formatting.")
missing = [c for c in cnt.columns if str(c) not in cell2clus]
if missing:
    print(f"  note: {len(missing)} count columns not in design (ignored).")

clusters = sorted(set(cell2clus[str(c)] for c in cols))
print(f"Clusters: {clusters}  (cells used: {len(cols)})")

# ---- tally fusion reads per cluster -----------------------------------------
present = [i for i in fusion_isos if i in cnt.index]
absent = len(fusion_isos) - len(present)
if absent:
    print(f"  note: {absent}/{len(fusion_isos)} fusion isoforms not in the "
          "count matrix (unquantified) - they drop out of the per-cluster tally.")

rows = []
for iso in present:
    gene_pair = fusion.loc[fusion[iso_col] == iso, "gene_pair"].iloc[0]
    rec = {"isoform": iso, "gene_pair": gene_pair}
    total = 0
    for cl in clusters:
        cl_cells = [c for c in cols if cell2clus[str(c)] == cl]
        v = int(cnt.loc[iso, cl_cells].sum())
        rec[f"clus{cl}"] = v
        total += v
    rec["total"] = total
    rows.append(rec)

if not rows:
    print("\nNo fusion-category transcripts are present in the per-cell count matrix.")
    print("SQANTI fusion models are discovered (pseudobulk) transcripts, not part of the")
    print("per-cell reference quantification, so a per-cluster tally is not available here;")
    print("for per-cell fusion attribution use a dedicated caller (see fusion_callers.md).")
    outl = os.path.join(OUT_DIR, "fusion_category_list.csv")
    fusion[[iso_col, "gene_pair"]].to_csv(outl, index=False)
    print(f"Wrote {len(fusion)} fusion-category transcripts -> {outl}")
    sys.exit(0)

res = pd.DataFrame(rows).sort_values("total", ascending=False)
out = os.path.join(OUT_DIR, "fusion_per_cluster.csv")
res.to_csv(out, index=False)
print(f"\nWrote per-cluster fusion tally -> {out}")

# ---- report the top candidates ----------------------------------------------
print("\n==== TOP FUSION CANDIDATES (by read support) ====")
clus_cols = [f"clus{cl}" for cl in clusters]
for _, r in res.head(15).iterrows():
    tallies = {cl: int(r[f"clus{cl}"]) for cl in clusters}
    top = max(tallies, key=tallies.get)
    frac = tallies[top] / r["total"] if r["total"] else 0.0
    spread = "single-cluster" if frac >= 0.8 else "multi-cluster"
    print(f"{r['gene_pair']} ({r['isoform']}): {r['total']} reads; "
          f"peak in cluster {top} ({tallies[top]} reads, {frac:.0%}) - {spread}.")
print("\nSingle-cluster candidates are the ones to take forward to a dedicated")
print("caller; multi-cluster candidates are more likely library chimeras.")
print("\nDONE.")
