#!/usr/bin/env python3
"""DIE (Differential Isoform Expression, Joglekar 2021) between two clusters,
applied to spl-IsoQuant per-read assignments. Reports genes with isoform switching."""
import gzip, pandas as pd, numpy as np
from scipy.stats import chi2_contingency
from statsmodels.stats.multitest import multipletests

OUT   = "./data/full_run/spl_isoquant/OUT"
DEST  = "./full_run_analysis"
READINFO = f"{OUT}/OUT.read_info.tsv.gz"
LABELS   = f"{DEST}/gene_cluster_labels.csv"
GROUP_A, GROUP_B = "0", "1"      # <-- contrast: gene cluster 0 vs 1
MIN_READS = 25                   # per gene per group (scisorseqR default)
DPI_CUT, FDR_CUT = 0.1, 0.05

# barcode -> cluster
lab = pd.read_csv(LABELS, index_col=0)
lab.index = lab.index.astype(str)
bc2clust = lab["leiden"].astype(str).to_dict()

# stream read_info: need barcode, gene_id, isoform_id (skip '#' comment lines)
# find header
with gzip.open(READINFO, "rt") as f:
    for line in f:
        if line.startswith("#"): continue
        header = line.rstrip("\n").split("\t"); break
ci = {c:i for i,c in enumerate(header)}
need = ["barcode","gene_id","isoform_id"]
for n in need:
    assert n in ci, f"missing column {n}; have {header}"

rows = []
with gzip.open(READINFO, "rt") as f:
    for line in f:
        if line.startswith("#"): continue
        p = line.rstrip("\n").split("\t")
        if p[ci["barcode"]] == "barcode": continue   # skip repeated header
        bc  = p[ci["barcode"]]
        iso = p[ci["isoform_id"]]
        gene= p[ci["gene_id"]]
        cl  = bc2clust.get(bc)
        if cl in (GROUP_A, GROUP_B) and iso not in (".","*","") and gene not in (".","*",""):
            rows.append((gene, iso, cl))
df = pd.DataFrame(rows, columns=["gene","iso","grp"])
print(f"reads in contrast: {len(df):,}  (A={GROUP_A}, B={GROUP_B})")

# per gene: isoform x group counts -> DIE
res = []
for gene, sub in df.groupby("gene"):
    tab = sub.groupby(["iso","grp"]).size().unstack(fill_value=0)
    for g in (GROUP_A, GROUP_B):
        if g not in tab.columns: tab[g] = 0
    tab = tab[[GROUP_A, GROUP_B]]
    nA, nB = tab[GROUP_A].sum(), tab[GROUP_B].sum()
    if nA < MIN_READS or nB < MIN_READS: continue
    if tab.shape[0] < 2: continue                 # need >=2 isoforms
    # proportions
    pA = tab[GROUP_A]/nA; pB = tab[GROUP_B]/nB
    dPi = float((pA - pB).abs().max())            # max isoform proportion change
    try:
        chi2, pval, _, _ = chi2_contingency(tab.values)
    except Exception:
        continue
    res.append((gene, tab.shape[0], int(nA), int(nB), dPi, pval))

r = pd.DataFrame(res, columns=["gene","n_iso","reads_A","reads_B","dPi","pval"])
r["FDR"] = multipletests(r["pval"], method="fdr_bh")[1]
r["significant"] = (r["dPi"] >= DPI_CUT) & (r["FDR"] < FDR_CUT)
r = r.sort_values(["significant","dPi"], ascending=[False, False])
r.to_csv(f"{DEST}/die_clus{GROUP_A}_vs_clus{GROUP_B}.csv", index=False)

print(f"genes tested: {len(r)}")
print(f"significant DIE (dPi>={DPI_CUT}, FDR<{FDR_CUT}): {r.significant.sum()}")
print(r[r.significant].head(20).to_string(index=False))
