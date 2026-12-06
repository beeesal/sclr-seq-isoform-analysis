#!/usr/bin/env python3
# Figure 4 - cell clustering of the full scmixology2 dataset (Seurat, option B).
#   A gene UMAP (clusters 1-5), B isoform UMAP (clusters 1-5), C gene x isoform cross-tab.
# cluster 0 -> 1 ... 4 -> 5; line: 0=A549,1=H1975,2=HCC827,3=H2228,4=H838.
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

DEST = "./full_run_analysis"
PALETTE = list(plt.cm.tab10.colors)
F_TITLE, F_AXIS, F_LABEL, F_LEG, F_TICK, F_CELL = 16, 15, 17, 14, 15, 14

def sup(prefix, k):
    return rf"$\mathrm{{{prefix}}}_{{{k + 1}}}$"

def load_umap(path):
    df = pd.read_csv(path, index_col=0)
    coord = [c for c in df.columns if "umap" in c.lower()]
    if len(coord) < 2:
        coord = df.select_dtypes("number").columns.tolist()[:2]
    df = df.rename(columns={coord[0]: "x", coord[1]: "y"})
    df["cluster"] = df["cluster"].astype(int)
    return df[["x", "y", "cluster"]]

def scatter_panel(ax, df, title):
    for k in sorted(df["cluster"].unique()):
        sub = df[df["cluster"] == k]
        ax.scatter(sub["x"], sub["y"], s=16, color=PALETTE[k],
                   linewidths=0, rasterized=True)
    ax.set_title(title, loc="left", fontsize=F_TITLE, fontweight="bold")
    ax.set_xlabel("UMAP 1", fontsize=F_AXIS); ax.set_ylabel("UMAP 2", fontsize=F_AXIS)
    ax.set_xticks([]); ax.set_yticks([])
    handles = [Line2D([0], [0], marker="o", linestyle="", markersize=9, color=PALETTE[k],
               label=str(k + 1)) for k in sorted(df["cluster"].unique())]
    ax.legend(handles=handles, frameon=False, fontsize=F_LEG,
              loc="upper right", handletextpad=0.1, labelspacing=0.3)

gene = load_umap(os.path.join(DEST, "gene_umap_seurat.csv"))
iso  = load_umap(os.path.join(DEST, "isoform_umap_seurat.csv"))

gl = pd.read_csv(os.path.join(DEST, "gene_cluster_labels.csv"), index_col=0)["leiden"].astype(int)
il = pd.read_csv(os.path.join(DEST, "isoform_cluster_labels.csv"), index_col=0)["leiden"].astype(int)
shared = gl.index.intersection(il.index)
ct = pd.crosstab(gl.loc[shared], il.loc[shared]).sort_index().sort_index(axis=1)

order, cols = [], list(ct.columns)
for r in ct.index:
    remaining = [c for c in cols if c not in order]
    order.append(ct.loc[r, remaining].idxmax())
order += [c for c in cols if c not in order]
ct = ct[order]

fig, axes = plt.subplots(1, 3, figsize=(16, 5.5))
scatter_panel(axes[0], gene, "A  Gene-level clustering")
scatter_panel(axes[1], iso,  "B  Isoform-level clustering")

ax = axes[2]
ax.imshow(ct.values, cmap="Blues", aspect="auto")
ax.set_xticks(range(ct.shape[1])); ax.set_yticks(range(ct.shape[0]))
ax.set_xticklabels([sup("I", int(c)) for c in ct.columns], fontsize=F_TICK)
ax.set_yticklabels([sup("G", int(r)) for r in ct.index], fontsize=F_TICK)
ax.set_xlabel("Isoform-level cluster", fontsize=F_AXIS)
ax.set_ylabel("Gene-level cluster", fontsize=F_AXIS)
ax.set_title(f"C  Cross-tabulation ({len(shared)} shared cells)",
             loc="left", fontsize=F_TITLE, fontweight="bold")
thr = ct.values.max() / 2.0
for i in range(ct.shape[0]):
    for j in range(ct.shape[1]):
        v = ct.values[i, j]
        if v:
            ax.text(j, i, str(v), ha="center", va="center", fontsize=F_CELL,
                    color="white" if v > thr else "black")

fig.tight_layout()
fig.savefig(os.path.join(DEST, "figure4_clustering_seurat.png"), dpi=300, bbox_inches="tight")
fig.savefig(os.path.join(DEST, "figure4_clustering_seurat.pdf"), bbox_inches="tight")
print("wrote figure4_clustering_seurat.png / .pdf to", DEST)
