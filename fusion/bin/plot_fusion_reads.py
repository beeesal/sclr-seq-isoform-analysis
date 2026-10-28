#!/usr/bin/env python3
"""Read-level view of one fusion, drawn in transcript orientation.

Left panel = 5' partner, right panel = 3' partner, each oriented 5'->3' (minus-strand genes
are flipped), so a fusion read runs left to right across the junction exactly like the fused
mRNA. The breakpoint is the dashed line at the inner edge of each panel. Fusion-supporting
reads (FS=fusion) are drawn dark, one row per read across both panels; a few wild-type reads
(FS=wt_through) are drawn light grey underneath for contrast. Rows are grouped by cluster.

Input is a *.breakpoint_view.bam from breakpoint_views.py (tags FS, CL).
Writes <out>.png (300 dpi) and <out>.pdf.

Example
  plot_fusion_reads.py RICTOR_FYB1.breakpoint_view.bam ref_annot.gtf \
      --bp5 chr5:39074111:- --bp3 chr5:39141141:- --genes RICTOR FYB1 \
      --cluster-labels clus0=A549 clus1=H2228 clus2=HCC827 clus3=H1975 clus4=H838 \
      --title "RICTOR–FYB1 (A549)" --out fig_RICTOR_FYB1_reads
"""
import argparse
import collections
import random
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pysam  # noqa: E402

INK, MUTED, RULE = "#0b0b0b", "#52514e", "#d9d8d4"
FUS, WT = "#1f5fae", "#b5b4ae"


def parse_bp(s):
    c, p, st = s.rsplit(":", 2)
    return c, int(p), st


def gene_exons(gtf, gene):
    ex = set()
    with open(gtf) as fh:
        for line in fh:
            f = line.split("\t")
            if len(f) > 8 and f[2] == "exon" and f'gene_name "{gene}"' in f[8]:
                ex.add((int(f[3]), int(f[4])))
    merged = []
    for s, e in sorted(ex):
        if merged and s <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    return merged


def blocks(read, min_gap=30):
    """aligned blocks (1-based), merging gaps shorter than min_gap (indels), plus intron gaps"""
    bl = [[s + 1, e] for s, e in read.get_blocks()]
    out = []
    for b in bl:
        if out and b[0] - out[-1][1] <= min_gap:
            out[-1][1] = b[1]
        else:
            out.append(b)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("bam")
    ap.add_argument("gtf")
    ap.add_argument("--bp5", required=True, help="5' partner breakpoint chr:pos:strand (ctat LeftBreakpoint)")
    ap.add_argument("--bp3", required=True, help="3' partner breakpoint chr:pos:strand (ctat RightBreakpoint)")
    ap.add_argument("--genes", nargs=2, required=True, metavar=("GENE5", "GENE3"))
    ap.add_argument("--window", type=int, default=2000, help="nt shown on the transcript side of each breakpoint")
    ap.add_argument("--n-wt", type=int, default=6, help="wild-type reads shown per partner")
    ap.add_argument("--cluster-labels", nargs="*", default=[])
    ap.add_argument("--title", default="")
    ap.add_argument("--out", required=True)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    random.seed(a.seed)
    clab = dict(x.split("=", 1) for x in a.cluster_labels)

    sides = {}
    for key, bp, gene in (("5", a.bp5, a.genes[0]), ("3", a.bp3, a.genes[1])):
        chrom, pos, strand = parse_bp(bp)
        sgn = 1 if strand == "+" else -1
        pad = int(a.window * 0.3)                                     # shown beyond the breakpoint
        lo, hi = (-a.window, pad) if key == "5" else (-pad, a.window)  # transcript coords, bp at 0
        g_lo = pos + (lo if sgn == 1 else -hi)
        g_hi = pos + (hi if sgn == 1 else -lo)
        sides[key] = dict(chrom=chrom, pos=pos, sgn=sgn, lo=lo, hi=hi, g=(g_lo, g_hi), gene=gene,
                          tx=lambda p, pos=pos, sgn=sgn: (p - pos) * sgn)

    bam = pysam.AlignmentFile(a.bam)
    fusion = collections.defaultdict(lambda: {"5": [], "3": [], "CL": "unassigned"})
    wt = {"5": [], "3": []}
    for key, s in sides.items():
        for r in bam.fetch(s["chrom"], max(0, s["g"][0] - 1), s["g"][1]):
            if r.is_unmapped or r.is_secondary:
                continue
            fs, cl = r.get_tag("FS"), r.get_tag("CL")
            if fs == "fusion":
                fusion[r.query_name][key].append(blocks(r))
                fusion[r.query_name]["CL"] = cl
            elif fs == "wt_through" and not r.is_supplementary:
                wt[key].append((cl, blocks(r)))
    for key in wt:
        if len(wt[key]) > a.n_wt:
            wt[key] = random.sample(wt[key], a.n_wt)

    def cl_sort(c):
        m = re.search(r"\d+", c)
        return (c == "unassigned", int(m.group()) if m else 0, c)

    rows = sorted(fusion.items(), key=lambda kv: (cl_sort(kv[1]["CL"]), kv[0]))
    n_rows = len(rows) + (1 + max(len(wt["5"]), len(wt["3"])) if (wt["5"] or wt["3"]) else 0)
    h = max(2.6, 0.075 * n_rows + 1.4)
    fig, axes = plt.subplots(1, 2, figsize=(7.2, h), dpi=300, sharey=True,
                             gridspec_kw={"wspace": 0.04})
    row_h, gene_y = 0.62, -1.6

    for ax, key in zip(axes, ("5", "3")):
        s = sides[key]
        tx = s["tx"]
        ax.set_xlim(s["lo"], s["hi"])
        # gene model
        ax.plot([s["lo"], s["hi"]], [gene_y, gene_y], color=MUTED, lw=0.6, zorder=1)
        for e0, e1 in gene_exons(a.gtf, s["gene"]):
            x0, x1 = sorted((tx(e0), tx(e1)))
            if x1 < s["lo"] or x0 > s["hi"]:
                continue
            ax.add_patch(plt.Rectangle((x0, gene_y - 0.45), x1 - x0, 0.9, color=INK, lw=0, zorder=2))
        ax.text(s["lo"] if key == "5" else s["hi"], gene_y - 1.7,
                f"{'5′' if key == '5' else '3′'} partner {s['gene']}  ·  breakpoint {s['chrom']}:{s['pos']:,} ({'+' if s['sgn'] == 1 else '−'})",
                ha="left" if key == "5" else "right", va="center", fontsize=7, color=INK)
        ax.plot([0, 0], [gene_y - 0.6, n_rows + 0.3], color=INK, lw=0.7, ls=(0, (3, 2)), zorder=5)

        def draw(y, segs, colour):
            for bl in segs:
                xs = [sorted((tx(b0), tx(b1))) for b0, b1 in bl]
                xs.sort()
                for (x0, x1), (n0, _) in zip(xs, xs[1:] + [(None, None)]):
                    ax.add_patch(plt.Rectangle((x0, y - row_h / 2), x1 - x0, row_h,
                                               color=colour, lw=0, zorder=3))
                    if n0 is not None:
                        ax.plot([x1, n0], [y, y], color=colour, lw=0.4, zorder=2)

        y = 0
        prev = None
        for name, d in rows:
            if key == "5" and d["CL"] != prev:
                lab = clab.get(d["CL"], d["CL"])
                n = sum(1 for _, dd in rows if dd["CL"] == d["CL"])
                ax.text(s["lo"] - 0.02 * (s["hi"] - s["lo"]), y, f"{lab} ({d['CL']})  n={n}",
                        ha="right", va="top", fontsize=6.5, color=INK)
            prev = d["CL"]
            draw(y, d[key], FUS)
            y += 1
        if wt["5"] or wt["3"]:
            y += 1
            if key == "5":
                ax.text(s["lo"] - 0.02 * (s["hi"] - s["lo"]), y, "wild-type reads\n(line shown per row)",
                        ha="right", va="top", fontsize=6.5, color=MUTED)
            for cl, bl in wt[key]:
                draw(y, [bl], WT)
                # label each wild-type row with its line, on the outer edge of its own panel
                ax.text(s["lo"] + 0.01 * (s["hi"] - s["lo"]) if key == "5" else s["hi"] - 0.01 * (s["hi"] - s["lo"]),
                        y, clab.get(cl, cl), ha="left" if key == "5" else "right", va="center",
                        fontsize=5.5, color=MUTED)
                y += 1
        ax.set_ylim(n_rows + 0.5, gene_y - 2.6)
        ax.set_yticks([])
        for sp in ("top", "right", "left"):
            ax.spines[sp].set_visible(False)
        ax.spines["bottom"].set_color(RULE)
        ax.tick_params(axis="x", labelsize=6, colors=MUTED, length=2)
        ax.set_xlabel("nt from breakpoint (transcript orientation)" if key == "5" else "", fontsize=6.5,
                      color=MUTED, loc="right")
    if a.title:
        axes[0].set_title(a.title, fontsize=8.5, color=INK, loc="left", pad=14)
    fig.savefig(f"{a.out}.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(f"{a.out}.pdf", bbox_inches="tight", facecolor="white")
    print(f"[plot_fusion_reads] {len(rows)} fusion reads, wild-type shown: "
          f"{len(wt['5'])} ({a.genes[0]}), {len(wt['3'])} ({a.genes[1]}) -> {a.out}.png/.pdf")


if __name__ == "__main__":
    main()
