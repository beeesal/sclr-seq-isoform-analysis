#!/usr/bin/env Rscript
# Gene + isoform clustering in Seurat (option B), mirroring full_clustering.py:
#   min.features=50, min.cells=3, LogNormalize(1e4), 2000 HVGs, scale, PCA(30),
#   kNN(k=15, 30 PCs), Louvain clustering, UMAP, Wilcoxon markers.
# Also compares Seurat gene labels to the existing scanpy labels so we know
# whether downstream DTU (which groups by gene clusters) is affected.
#
# Run:  Rscript cluster_seurat.R
suppressPackageStartupMessages({library(Seurat); library(Matrix)})

OUT  <- "./data/full_run/spl_isoquant/OUT"
DEST <- "./full_run_analysis"

read_counts <- function(prefix) {
  m <- readMM(file.path(OUT, paste0(prefix, ".matrix.mtx")))
  feats <- read.table(file.path(OUT, paste0(prefix, ".features.tsv")), sep = "\t",
                      stringsAsFactors = FALSE)[, 1]
  cells <- read.table(file.path(OUT, paste0(prefix, ".barcodes.tsv")), sep = "\t",
                      stringsAsFactors = FALSE)[, 1]
  if (nrow(m) == length(cells)) m <- t(m)          # ensure features x cells
  rownames(m) <- feats; colnames(m) <- cells
  as(m, "CsparseMatrix")
}

prep <- function(mat) {
  so <- CreateSeuratObject(counts = mat, min.cells = 3, min.features = 50)
  so <- NormalizeData(so, normalization.method = "LogNormalize",
                      scale.factor = 1e4, verbose = FALSE)
  so <- FindVariableFeatures(so, nfeatures = 2000, verbose = FALSE)
  so <- ScaleData(so, verbose = FALSE)
  so <- RunPCA(so, npcs = 30, verbose = FALSE)
  so <- FindNeighbors(so, dims = 1:30, k.param = 15, verbose = FALSE)
  so
}

sweep_res <- function(so, tag, grid) {
  cat(sprintf("=== %s resolution sweep ===\n", tag))
  for (r in grid) {
    so <- FindClusters(so, resolution = r, verbose = FALSE)
    cat(sprintf("  res %.2f: %d clusters\n", r, length(unique(Idents(so)))))
  }
  invisible(so)
}

## ---- GENE ----
gene <- prep(read_counts("OUT.gene_grouped_barcode_counts"))
gene <- sweep_res(gene, "GENE", c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8))
GENE_RES <- 0.3
gene <- FindClusters(gene, resolution = GENE_RES, verbose = FALSE)
gene <- RunUMAP(gene, dims = 1:30, verbose = FALSE)
cat(sprintf("GENE: %d clusters at res=%.2f, %d cells\n",
            length(unique(Idents(gene))), GENE_RES, ncol(gene)))
print(table(Idents(gene)))

## ---- ISOFORM ----
iso <- prep(read_counts("OUT.transcript_grouped_barcode_counts"))
iso <- sweep_res(iso, "ISOFORM", c(0.3, 0.4, 0.5, 0.6, 0.8))
ISO_RES <- 0.5
iso <- FindClusters(iso, resolution = ISO_RES, verbose = FALSE)
cat(sprintf("ISOFORM: %d clusters at res=%.2f, %d cells\n",
            length(unique(Idents(iso))), ISO_RES, ncol(iso)))
print(table(Idents(iso)))

## ---- cross-tab gene vs isoform (shared cells) ----
shared <- intersect(colnames(gene), colnames(iso))
cat(sprintf("=== CROSS-TAB (gene rows x isoform cols), shared cells = %d ===\n",
            length(shared)))
print(table(gene = Idents(gene)[shared], isoform = Idents(iso)[shared]))

## ---- compare Seurat gene labels to the scanpy labels (does DTU change?) ----
lab_path <- file.path(DEST, "gene_cluster_labels.csv")
if (file.exists(lab_path)) {
  sc <- read.csv(lab_path, row.names = 1)
  common <- intersect(colnames(gene), rownames(sc))
  cat(sprintf("=== Seurat vs scanpy gene labels (%d shared cells) ===\n", length(common)))
  print(table(seurat = Idents(gene)[common], scanpy = sc[common, "leiden"]))
  cat("A clean block-diagonal here means the two agree -> DTU grouping unchanged.\n")
}

## ---- markers (Wilcoxon) for annotation ----
gene <- NormalizeData(gene, verbose = FALSE)   # ensure data slot for markers
mk <- FindAllMarkers(gene, only.pos = TRUE, test.use = "wilcox",
                     logfc.threshold = 0.25, verbose = FALSE)
top <- do.call(rbind, by(mk, mk$cluster, function(d) head(d[order(-d$avg_log2FC), ], 10)))
write.csv(top, file.path(DEST, "gene_cluster_markers_seurat.csv"), row.names = FALSE)
cat("=== top 10 markers per cluster (Seurat) ===\n")
print(top[, c("cluster", "gene", "avg_log2FC", "p_val_adj")])

saveRDS(gene, file.path(DEST, "gene_seurat.rds"))
saveRDS(iso,  file.path(DEST, "isoform_seurat.rds"))

## ---- export labels + UMAP for the downstream pipeline and Figure 4 ----
# gene labels in the format build_percell_all.py expects (barcode index, 'leiden')
gl <- data.frame(leiden = as.integer(as.character(Idents(gene))))
rownames(gl) <- colnames(gene)
write.csv(gl, file.path(DEST, "gene_cluster_labels.csv"))

il <- data.frame(leiden = as.integer(as.character(Idents(iso))))
rownames(il) <- colnames(iso)
write.csv(il, file.path(DEST, "isoform_cluster_labels.csv"))

# UMAP coordinates for Figure 4 (gene already has UMAP; compute for isoform)
iso <- RunUMAP(iso, dims = 1:30, verbose = FALSE)
write.csv(data.frame(Embeddings(gene, "umap"),
                     cluster = as.integer(as.character(Idents(gene)))),
          file.path(DEST, "gene_umap_seurat.csv"))
write.csv(data.frame(Embeddings(iso, "umap"),
                     cluster = as.integer(as.character(Idents(iso)))),
          file.path(DEST, "isoform_umap_seurat.csv"))

cat("wrote gene/isoform _seurat.rds, cluster_labels.csv, umap_seurat.csv, markers\n")
