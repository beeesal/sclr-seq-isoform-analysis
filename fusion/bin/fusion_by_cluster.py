#!/usr/bin/env python3
"""Cross-tabulate ctat-LR-fusion evidence reads against per-cell Leiden clusters.

Reads ctat-LR-fusion.fusion_predictions.tsv, whose LR_accessions column lists the
supporting reads as CB^UMI^readID. For each fusion/breakpoint it reports read support,
UMI-collapsed molecules (exact CB+UMI match), supporting cells, and the distribution of
those cells over clusters, with a one-sided Fisher test for enrichment in the top cluster.

Outputs (prefix given by --out):
  <out>.fusion_by_cluster.csv   one row per fusion breakpoint (tidy; per-cluster cell counts
                                as cells_cl<k>, per-cluster molecule counts as umis_cl<k>)
  <out>.evidence_long.csv       one row per supporting molecule (fusion, breakpoint, CB, UMI, cluster)
  <out>.<target>.summary.txt    numbers for the chapter text, for the target fusion
"""
import argparse
import sys

import pandas as pd
from scipy.stats import fisher_exact


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("predictions", help="ctat-LR-fusion.fusion_predictions.tsv")
    ap.add_argument("cell_clusters", help="barcode<TAB>cluster (from make_whitelist.py)")
    ap.add_argument("--target", default="RICTOR--FYB1")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    pred = pd.read_csv(a.predictions, sep="\t").rename(columns={"#FusionName": "FusionName"})
    need = {"FusionName", "num_LR", "LeftBreakpoint", "RightBreakpoint", "SpliceType", "LR_accessions"}
    missing = need - set(pred.columns)
    if missing:
        sys.exit(f"columns missing from predictions: {sorted(missing)}")

    cells = pd.read_csv(a.cell_clusters, sep="\t", dtype=str)
    cluster_sizes = cells.cluster.value_counts()
    summary = f"{a.out}.{a.target.replace('--', '-')}.summary.txt"
    if pred.empty:                                     # header-only file: nothing passed filters
        with open(summary, "w") as fh:
            fh.write(f"no fusions reported; {a.target}: NOT CALLED\n")
        print(open(summary).read())
        return
    clusters = sorted(cluster_sizes.index, key=lambda c: (len(c), c))
    cb2cl = dict(zip(cells.barcode, cells.cluster))

    # explode reads -> CB, UMI
    ev = pred[["FusionName", "LeftBreakpoint", "RightBreakpoint", "SpliceType", "num_LR", "LR_accessions"]].copy()
    ev["read"] = ev.LR_accessions.str.split(",")
    ev = ev.explode("read").drop(columns="LR_accessions")
    parts = ev.read.str.split("^", n=2, expand=True)
    ev["CB"], ev["UMI"] = parts[0], parts[1]
    ev["cluster"] = ev.CB.map(cb2cl).fillna("unassigned")
    ev["breakpoint"] = ev.LeftBreakpoint + "--" + ev.RightBreakpoint
    keys = ["FusionName", "breakpoint", "SpliceType"]

    n_reads = ev.groupby(keys).size().rename("n_reads")
    mol = ev.drop_duplicates(keys + ["CB", "UMI"])                      # exact-match UMI collapse
    mol[keys + ["CB", "UMI", "cluster"]].to_csv(f"{a.out}.evidence_long.csv", index=False)
    n_umis = mol.groupby(keys).size().rename("n_umis")
    cell_tab = mol.drop_duplicates(keys + ["CB"])
    n_cells = cell_tab.groupby(keys).size().rename("n_cells")

    per_cl_cells = (cell_tab.groupby(keys + ["cluster"]).size().unstack(fill_value=0)
                    .reindex(columns=clusters + ["unassigned"], fill_value=0).add_prefix("cells_cl"))
    per_cl_umis = (mol.groupby(keys + ["cluster"]).size().unstack(fill_value=0)
                   .reindex(columns=clusters + ["unassigned"], fill_value=0).add_prefix("umis_cl"))

    tab = pd.concat([n_reads, n_umis, n_cells, per_cl_cells, per_cl_umis], axis=1).reset_index()
    tab = tab.rename(columns={"FusionName": "fusion"})

    # enrichment of supporting cells in the top cluster vs all other annotated cells
    total = int(cluster_sizes.sum())
    rows = []
    for _, r in tab.iterrows():
        counts = {c: int(r[f"cells_cl{c}"]) for c in clusters}
        top = max(counts, key=counts.get)
        in_top, in_rest = counts[top], sum(counts.values()) - counts[top]
        size_top = int(cluster_sizes[top])
        _, p = fisher_exact([[in_top, size_top - in_top],
                             [in_rest, (total - size_top) - in_rest]], alternative="greater")
        assigned = in_top + in_rest
        rows.append({"top_cluster": top, "frac_cells_in_top_cluster": in_top / assigned if assigned else float("nan"),
                     "top_cluster_size": size_top, "fisher_p_top_cluster": p})
    tab = pd.concat([tab, pd.DataFrame(rows)], axis=1).sort_values("n_umis", ascending=False)
    tab.to_csv(f"{a.out}.fusion_by_cluster.csv", index=False)

    tgt = tab[tab.fusion == a.target]
    with open(f"{a.out}.{a.target.replace('--', '-')}.summary.txt", "w") as fh:
        fh.write(f"cells in cluster table: {total}; cluster sizes: {cluster_sizes.sort_index().to_dict()}\n")
        fh.write(f"fusions called genome-wide: {pred.FusionName.nunique()}\n")
        if tgt.empty:
            fh.write(f"{a.target}: NOT CALLED\n")
        else:
            cols = ["breakpoint", "SpliceType", "n_reads", "n_umis", "n_cells", "top_cluster",
                    "frac_cells_in_top_cluster", "top_cluster_size", "fisher_p_top_cluster"]
            fh.write(tgt[cols + [c for c in tgt.columns if c.startswith("cells_cl")]].to_string(index=False) + "\n")
    print(open(f"{a.out}.{a.target.replace('--', '-')}.summary.txt").read())


if __name__ == "__main__":
    main()
