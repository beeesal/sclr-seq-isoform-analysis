#!/usr/bin/env python3
"""Per-cluster cell support for selected fusions: clonal fusions light up one cluster,
library artefacts spread across all of them.

Inputs
  evidence_long CSVs from fusion_by_cluster.py (FusionName, breakpoint, SpliceType, CB, UMI, cluster);
  pass several (genome-wide + targeted) and cells are counted once per fusion across files.
  cell_clusters.tsv (barcode<TAB>cluster) for cluster sizes.

Each cell shows "cells with >=1 supporting read / cells in cluster"; shading is that percentage.
Writes <out>.png (--dpi, default 600), <out>.pdf and <out>.csv (the plotted numbers).

Example
  plot_fusion_cluster_heatmap.py results/scmixology2.*.evidence_long.csv \
      --cells demux/cells.cell_clusters.tsv --out results/fig_fusion_by_cluster \
      --fusions "RICTOR--FYB1=RICTOR–FYB1" \
      --artefacts "BEST1--FTL=FTH1/BEST1–FTL" \
      --cluster-labels clus0=A549 clus1=H2228 clus2=HCC827 clus3=H1975 clus4=H838
"""
import argparse
import collections
import csv

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

FS = 1.0
INK, MUTED, RULE, SURFACE = "#0b0b0b", "#2f2e2b", "#d9d8d4", "#ffffff"
SEQ = LinearSegmentedColormap.from_list("seq_blue", ["#eaf2fb", "#9cc3ee", "#2a78d6", "#0d3a73"])


def kv(items):
    out = collections.OrderedDict()
    for it in items or []:
        k, _, v = it.partition("=")
        out[k] = v or k
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("evidence", nargs="+")
    ap.add_argument("--cells", required=True)
    ap.add_argument("--fusions", nargs="+", required=True, help="FusionName[=display label], validated set")
    ap.add_argument("--artefacts", nargs="*", default=[], help="FusionName[=display label], artefact set")
    ap.add_argument("--cluster-labels", nargs="*", default=[], help="clusterID=cell line")
    ap.add_argument("--out", required=True)
    ap.add_argument("--dpi", type=int, default=600, help="PNG resolution")
    ap.add_argument("--font-scale", type=float, default=2.6, help="multiply all text sizes")
    ap.add_argument("--regular", action="store_true", help="regular instead of bold text")
    a = ap.parse_args()
    global FS
    FS = a.font_scale
    w = "normal" if a.regular else "bold"
    plt.rcParams.update({"font.weight": w, "axes.labelweight": w, "axes.titleweight": w})

    sizes = collections.Counter()
    with open(a.cells) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            sizes[r["cluster"]] += 1
    clusters = sorted(sizes, key=lambda c: (len(c), c))
    clab = kv(a.cluster_labels)

    good, bad = kv(a.fusions), kv(a.artefacts)
    wanted = list(good) + list(bad)
    cells = {f: collections.defaultdict(set) for f in wanted}
    for fn in a.evidence:
        with open(fn) as fh:
            for r in csv.DictReader(fh):
                if r["FusionName"] in cells and r["cluster"] in sizes:
                    cells[r["FusionName"]][r["cluster"]].add(r["CB"])

    rows = [(f, good[f]) for f in good] + [(f, bad[f]) for f in bad]
    with open(f"{a.out}.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["fusion", "label", "set"] + [f"{c}_cells" for c in clusters] + [f"{c}_size" for c in clusters])
        for f, lab in rows:
            w.writerow([f, lab, "validated" if f in good else "artefact"] +
                       [len(cells[f][c]) for c in clusters] + [sizes[c] for c in clusters])

    n_r, n_c = len(rows), len(clusters)
    gap = 0.5 if bad else 0.0                         # visual break between the two sets
    fig, ax = plt.subplots(figsize=(1.25 * n_c + 2.6, 0.62 * n_r + 1.6 + gap), dpi=a.dpi)
    ax.set_facecolor(SURFACE)
    vmax = 50.0                                       # % cells; fixed so panels are comparable
    for i, (f, lab) in enumerate(rows):
        y = i + (gap if f in bad else 0)
        for j, c in enumerate(clusters):
            n, N = len(cells[f][c]), sizes[c]
            pct = 100 * n / N
            face = SEQ(min(pct, vmax) / vmax) if n else SURFACE
            ax.add_patch(plt.Rectangle((j + 0.03, y + 0.05), 0.94, 0.9, facecolor=face,
                                       edgecolor=RULE if not n else face, linewidth=0.8))
            txt = f"{n}/{N}" if n else "–"
            dark = n and pct / vmax > 0.45
            ax.text(j + 0.5, y + 0.5, txt, ha="center", va="center", fontsize=8 * FS,
                    color="#ffffff" if dark else (INK if n else MUTED))
    ax.set_xlim(0, n_c)
    ax.set_ylim(n_r + gap, 0)
    ax.set_xticks([j + 0.5 for j in range(n_c)])
    ax.set_xticklabels([f"{clab.get(c, c)}" for c in clusters], fontsize=8 * FS, color=INK)
    ax.xaxis.tick_top()
    ax.set_yticks([i + 0.5 + (gap if f in bad else 0) for i, (f, _) in enumerate(rows)])
    ax.set_yticklabels([lab for _, lab in rows], fontsize=8.5 * FS, color=INK)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    if bad:
        ax.text(-0.08, len(good) + gap * 0.55, "artefact", transform=ax.transData, ha="right",
                va="center", fontsize=7.5 * FS, color=MUTED, style="italic")
        ax.text(-0.08, -0.12, "validated", transform=ax.transData, ha="right", va="bottom",
                fontsize=7.5 * FS, color=MUTED, style="italic")
    sm = plt.cm.ScalarMappable(cmap=SEQ, norm=plt.Normalize(0, vmax))
    cb = fig.colorbar(sm, ax=ax, fraction=0.035, pad=0.03)
    cb.set_label("cells with ≥1 fusion read (% of cluster)", fontsize=7.5 * FS, color=MUTED)
    cb.ax.tick_params(labelsize=7 * FS, colors=MUTED, length=2)
    cb.outline.set_visible(False)
    cb.set_ticks([0, 10, 20, 30, 40, 50])
    cb.set_ticklabels(["0", "10", "20", "30", "40", "≥50"])
    fig.tight_layout()
    fig.savefig(f"{a.out}.png", dpi=a.dpi, facecolor=SURFACE)
    fig.savefig(f"{a.out}.pdf", facecolor=SURFACE)
    print(open(f"{a.out}.csv").read())


if __name__ == "__main__":
    main()
