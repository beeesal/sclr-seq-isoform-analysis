import os
#!/usr/bin/env python3
"""Subset GENCODE GTF to only the transcripts present in the quantification matrix (for ISA2)."""
import pandas as pd, re
DEST=os.path.join(os.environ.get("BOOKCHAPTER_DIR","."),"full_run_analysis")
GTF=os.path.join(os.environ.get("BOOKCHAPTER_DIR","."),"refs/gencode.v48.primary_assembly.annotation.gtf")
OUT=f"{DEST}/gencode.v48.quantified_subset.gtf"

# transcript ids that were quantified
counts = pd.read_csv(f"{DEST}/pseudobulk_counts_clus0_vs_1.tsv", sep="\t", usecols=[0])
keep = set(counts.iloc[:,0].astype(str))
print(f"quantified transcripts to keep: {len(keep)}")

kept=0; written=0
with open(GTF) as f, open(OUT,"w") as o:
    for line in f:
        if line.startswith("#"):
            o.write(line); continue
        m = re.search(r'transcript_id "([^"]+)"', line)
        # keep gene lines (no transcript_id) and transcript/exon lines whose tx is quantified
        feat = line.split("\t")[2] if len(line.split("\t"))>2 else ""
        if feat == "gene":
            o.write(line); continue
        if m and m.group(1) in keep:
            o.write(line); written+=1
print(f"wrote {written} feature lines -> {OUT}")
