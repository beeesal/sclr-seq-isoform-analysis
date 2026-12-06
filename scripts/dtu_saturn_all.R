#!/usr/bin/env Rscript
# Multi-group DTU via IsoformSwitchAnalyzeR/satuRn: all pairwise across the 5 clusters,
# summarised globally. Per-cell input (satuRn's designed use). Reference isoforms.
# Run: /usr/bin/R --vanilla < dtu_saturn_all.R
suppressMessages(library(IsoformSwitchAnalyzeR))
DEST <- "./full_run_analysis"
gtf  <- file.path(DEST, "gencode.v48.quantified_subset.gtf")  # subset matches quantified isoforms

counts <- read.table(file.path(DEST,"percell_counts_allclusters.tsv"),
                     header=TRUE, sep="\t", row.names=1, check.names=FALSE)
counts <- cbind(isoform_id=rownames(counts), counts)
design <- read.table(file.path(DEST,"percell_design_allclusters.tsv"), header=TRUE, sep="\t")
colnames(design) <- c("sampleID","condition")
cat("cells:", nrow(design), "| clusters:", paste(sort(unique(design$condition)),collapse=","), "\n")

sas <- importRdata(isoformCountMatrix=counts, designMatrix=design,
                   isoformExonAnnoation=gtf, removeNonConvensionalChr=TRUE,
                   ignoreAfterPeriod=FALSE, showProgress=FALSE)
sas <- preFilter(sas, geneExpressionCutoff=1, isoformExpressionCutoff=0,
                 removeSingleIsoformGenes=TRUE)
sas <- isoformSwitchTestSatuRn(sas, reduceToSwitchingGenes=TRUE, alpha=0.05, dIFcutoff=0.1)

cat("\n=== per-pairwise switch summary ===\n")
print(extractSwitchSummary(sas))

res <- sas$isoformSwitchAnalysis
res$padj <- as.numeric(res$padj)
write.csv(res, file.path(DEST,"saturn_dtu_allclusters.csv"), row.names=FALSE)
# GLOBAL: unique genes switching in ANY pairwise comparison
sig <- res[!is.na(res$padj) & res$padj < 0.05 & abs(as.numeric(res$estimates)) >= 0.1, ]
cat("\n=== GLOBAL ===\n")
cat("unique genes with DTU across the 5 cell lines (any pairwise):",
    length(unique(sig$gene_ref)), "\n")
cat("total significant isoform-level switches:", nrow(sig), "\n")
