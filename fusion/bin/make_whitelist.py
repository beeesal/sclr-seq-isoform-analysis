#!/usr/bin/env python3
"""Normalise a barcode -> cluster table into a two-column TSV and a barcode whitelist.

Accepts CSV/TSV (optionally gzipped). Detects the barcode column (16-nt ACGT strings,
optionally with a '-1'-style suffix or a sample prefix) and the cluster column
(first column whose name contains 'leiden' or 'cluster'), unless given explicitly.

Outputs:
  <out_prefix>.cell_clusters.tsv   barcode<TAB>cluster   (barcode = bare 16-mer)
  <out_prefix>.whitelist.txt       one bare 16-mer per line (flexiplex -k input)
"""
import argparse
import re
import sys

import pandas as pd

BC_RE = re.compile(r"([ACGT]{16})")


def bare_barcode(x: str) -> str | None:
    m = BC_RE.search(str(x))
    return m.group(1) if m else None


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("table")
    ap.add_argument("out_prefix")
    ap.add_argument("--barcode-col", help="default: auto-detect (index or column of 16-mers)")
    ap.add_argument("--cluster-col", help="default: first column matching leiden|cluster")
    a = ap.parse_args()

    df = pd.read_csv(a.table, sep=None, engine="python")
    if a.barcode_col:
        bc = df[a.barcode_col]
    else:
        cands = [c for c in df.columns if df[c].astype(str).map(bare_barcode).notna().mean() > 0.95]
        if not cands:  # barcodes may have been written as an unnamed index column
            sys.exit(f"no barcode-like column found in {list(df.columns)}; pass --barcode-col")
        bc = df[cands[0]]
    if a.cluster_col:
        cl = df[a.cluster_col]
    else:
        cands = [c for c in df.columns if re.search("leiden|cluster", str(c), re.I)]
        if not cands:
            sys.exit(f"no cluster column found in {list(df.columns)}; pass --cluster-col")
        cl = df[cands[0]]

    out = pd.DataFrame({"barcode": bc.astype(str).map(bare_barcode), "cluster": cl.astype(str)})
    n_raw = len(out)
    out = out.dropna().drop_duplicates("barcode")
    print(f"[make_whitelist] {n_raw} rows -> {len(out)} unique cells; "
          f"cluster sizes: {out.cluster.value_counts().sort_index().to_dict()}", file=sys.stderr)
    out.to_csv(f"{a.out_prefix}.cell_clusters.tsv", sep="\t", index=False)
    out.barcode.to_csv(f"{a.out_prefix}.whitelist.txt", index=False, header=False)


if __name__ == "__main__":
    main()
