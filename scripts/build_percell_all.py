import os
#!/usr/bin/env python3
"""Per-cell isoform counts for ALL clusters -> satuRn multi-group DTU (cells as samples)."""
import numpy as np, pandas as pd, scipy.io as sio
from scipy.sparse import csr_matrix
OUT=os.path.join(os.environ.get("BOOKCHAPTER_DIR","."),"data/full_run/spl_isoquant/OUT")
DEST=os.path.join(os.environ.get("BOOKCHAPTER_DIR","."),"full_run_analysis")
PREF="OUT.transcript_grouped_barcode_counts"
m=sio.mmread(f"{OUT}/{PREF}.matrix.mtx")
feats=pd.read_csv(f"{OUT}/{PREF}.features.tsv",sep="\t",header=None)[0].values
bcs=pd.read_csv(f"{OUT}/{PREF}.barcodes.tsv",sep="\t",header=None)[0].values
X=csr_matrix(m)
if X.shape[0]==len(bcs): X=X.T.tocsr()
lab=pd.read_csv(f"{DEST}/gene_cluster_labels.csv",index_col=0); lab.index=lab.index.astype(str)
bc2c=lab["leiden"].astype(str).to_dict()
bcl=[str(b) for b in bcs]
cols=[i for i,b in enumerate(bcl) if bc2c.get(b) is not None]
conds=[f"clus{bc2c[bcl[i]]}" for i in cols]
mat=pd.DataFrame(X[:,cols].toarray(),index=feats,columns=[bcl[i] for i in cols])
mat.index.name="isoform_id"
mat.to_csv(f"{DEST}/percell_counts_allclusters.tsv",sep="\t")
pd.DataFrame({"sampleID":[bcl[i] for i in cols],"condition":conds}).to_csv(
    f"{DEST}/percell_design_allclusters.tsv",sep="\t",index=False)
from collections import Counter
print("cells per cluster:", dict(Counter(conds)))
print(f"{mat.shape[0]} isoforms x {mat.shape[1]} cells")
