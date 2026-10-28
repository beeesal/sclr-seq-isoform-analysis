#!/usr/bin/env python3
"""Fusion-present vs fusion-absent read views at ctat-LR-fusion breakpoints.

For each requested fusion, takes its breakpoints and supporting reads from one or more
ctat-LR-fusion prediction TSVs, then classifies every genome alignment within --flank nt
of each breakpoint:

  FS=fusion       read listed in LR_accessions for that fusion
  FS=wt_through   other read whose alignment continues >= --min-through nt past the
                  breakpoint into the normal (unfused) direction: the wild-type transcript
  FS=ends_at_bp   other read whose alignment stops within --tol nt of the breakpoint
                  (clipped there): candidate fusion evidence that was not called
  FS=other        other read in the window that does not reach the breakpoint

"Normal direction" follows ctat's breakpoint strand: for the 5' partner it is
transcript-downstream of the donor, for the 3' partner transcript-upstream of the acceptor.

Every output read gets tags CB (cell), UB (UMI), CL (cluster or 'unassigned'), FS (class)
and FN (fusion name), so IGV can group by FS and colour by CL. Writes one coordinate-
sorted, indexed BAM per fusion plus a per-cluster count table.
Runs inside the ctat-LR-fusion container (pysam only).
"""
import argparse
import collections
import csv
import os
import re
import sys

import pysam

FLEXI = re.compile(r"^([ACGTN]{16})_([ACGTN]+)#")


def cb_umi(name):
    if "^" in name:
        p = name.split("^")
        return p[0], p[1]
    m = FLEXI.match(name)
    return (m.group(1), m.group(2)) if m else (None, None)


def load_fusions(pred_files, wanted):
    """-> {fusion: {"reads": set, "bps": set((left, right))}}"""
    out = {f: {"reads": set(), "bps": set()} for f in wanted}
    csv.field_size_limit(sys.maxsize)
    for fn in pred_files:
        if not os.path.exists(fn):
            continue
        with open(fn) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                name = row.get("#FusionName") or row.get("FusionName")
                if name in out:
                    out[name]["bps"].add((row["LeftBreakpoint"], row["RightBreakpoint"]))
                    out[name]["reads"].update(a for a in row["LR_accessions"].split(",") if a)
    return out


def parse_bp(bp):
    chrom, pos, strand = bp.rsplit(":", 2)
    return chrom, int(pos), strand


def classify(r, pos, beyond_right, tol, min_through):
    s, e = r.reference_start + 1, r.reference_end          # 1-based inclusive span
    if beyond_right:
        if s <= pos and e >= pos + min_through:
            return "wt_through"
        if abs(e - pos) <= tol:
            return "ends_at_bp"
    else:
        if e >= pos and s <= pos - min_through:
            return "wt_through"
        if abs(s - pos) <= tol:
            return "ends_at_bp"
    return "other"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("bam", help="coordinate-sorted, indexed genome BAM of all reads")
    ap.add_argument("cell_clusters", help="barcode<TAB>cluster")
    ap.add_argument("outdir")
    ap.add_argument("--pred", nargs="+", required=True, help="ctat-LR-fusion.fusion_predictions.tsv file(s)")
    ap.add_argument("--fusions", nargs="+", required=True)
    ap.add_argument("--flank", type=int, default=3000)
    ap.add_argument("--tol", type=int, default=5)
    ap.add_argument("--min-through", type=int, default=20)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    cb2cl = {}
    with open(a.cell_clusters) as fh:
        next(fh)
        for line in fh:
            bc, cl = line.rstrip("\n").split("\t")[:2]
            cb2cl[bc] = cl
    clusters = sorted(set(cb2cl.values())) + ["unassigned"]

    fus = load_fusions(a.pred, a.fusions)
    bam = pysam.AlignmentFile(a.bam)
    summary = open(os.path.join(a.outdir, "breakpoint_read_classes.tsv"), "w")
    summary.write("fusion\tside\tbreakpoint\tclass\t" + "\t".join(clusters) + "\ttotal\n")

    for fname, d in fus.items():
        if not d["bps"]:
            print(f"[breakpoint_views] {fname}: not in predictions, skipped", file=sys.stderr)
            continue
        tag = fname.replace("--", "_")
        tmp = os.path.join(a.outdir, f"{tag}.unsorted.bam")
        outbam = pysam.AlignmentFile(tmp, "wb", template=bam)
        seen = set()
        # one window per distinct breakpoint coordinate, per side
        sides = collections.OrderedDict()
        for left, right in sorted(d["bps"]):
            sides.setdefault(("5prime", left), None)
            sides.setdefault(("3prime", right), None)
        for side, bp in sides:
            chrom, pos, strand = parse_bp(bp)
            # 5' partner: normal continuation is transcript-downstream of the donor
            # 3' partner: normal continuation is transcript-upstream of the acceptor
            beyond_right = (strand == "+") if side == "5prime" else (strand == "-")
            counts = collections.defaultdict(lambda: collections.defaultdict(set))
            for r in bam.fetch(chrom, max(0, pos - a.flank), pos + a.flank):
                if r.is_unmapped or r.is_secondary:
                    continue
                cls = "fusion" if r.query_name in d["reads"] else classify(r, pos, beyond_right, a.tol, a.min_through)
                cb, umi = cb_umi(r.query_name)
                cl = cb2cl.get(cb, "unassigned")
                # count distinct reads (primary or supplementary) touching pos +/- tol
                if r.reference_start + 1 <= pos + a.tol and r.reference_end >= pos - a.tol:
                    counts[cls][cl].add(r.query_name)
                key = (r.query_name, r.flag, r.reference_name, r.reference_start)
                if key in seen:
                    continue
                seen.add(key)
                if cb:
                    r.set_tag("CB", cb)
                    r.set_tag("UB", umi)
                r.set_tag("CL", cl)
                r.set_tag("FS", cls)
                r.set_tag("FN", fname)
                outbam.write(r)
            for cls in ("fusion", "wt_through", "ends_at_bp", "other"):
                c = counts[cls]
                summary.write("\t".join([fname, side, bp, cls] + [str(len(c[k])) for k in clusters] +
                                        [str(sum(len(v) for v in c.values()))]) + "\n")
        outbam.close()
        final = os.path.join(a.outdir, f"{tag}.breakpoint_view.bam")
        pysam.sort("-o", final, tmp)
        pysam.index(final)
        os.remove(tmp)
        print(f"[breakpoint_views] {fname}: {len(d['reads'])} fusion reads, "
              f"{len(sides)} breakpoint windows -> {final}", file=sys.stderr)
    summary.close()
    print(open(os.path.join(a.outdir, "breakpoint_read_classes.tsv")).read())


if __name__ == "__main__":
    main()
