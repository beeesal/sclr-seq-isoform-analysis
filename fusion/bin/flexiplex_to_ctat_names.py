#!/usr/bin/env python3
"""Rewrite flexiplex read IDs into ctat-LR-fusion's single-cell naming convention.

flexiplex : @<CB>_<UMI>#<readID>_<strand><N>of<M> [comment]
ctat-LR   : @<CB>^<UMI>^<readID>_<strand><N>of<M>

ctat-LR-fusion carries the full read name into LR_accessions, so encoding CB and UMI
in the name is what makes its fusion evidence attributable to individual cells.
The strand/segment suffix is kept so that segments split from one concatenated read
stay uniquely named. Reads stream stdin -> stdout (FASTQ).
"""
import re
import sys

HDR = re.compile(r"^@([ACGTN]+)_([ACGTN]+)#(\S+)")


def main() -> None:
    n = bad = 0
    out = sys.stdout
    it = iter(sys.stdin)
    for header in it:
        seq, plus, qual = next(it), next(it), next(it)
        m = HDR.match(header)
        n += 1
        if m is None or "^" in m.group(3):
            bad += 1
            continue
        out.write(f"@{m.group(1)}^{m.group(2)}^{m.group(3)}\n{seq}+\n{qual}")
    print(f"[flexiplex_to_ctat_names] {n} records, {n - bad} written, {bad} unparseable skipped",
          file=sys.stderr)
    if n == 0 or bad / n > 0.01:
        sys.exit("more than 1% of headers unparseable -- check the flexiplex output format")


if __name__ == "__main__":
    main()
