#!/usr/bin/env Rscript
# Multi-group DTU (all 5 clusters) via satuRn, WITH SVA correction for unwanted
# cell-level variation. Per-cell input. Run: /usr/bin/R --vanilla < dtu_saturn_all_sva.R
suppressMessages({library(IsoformSwitchAnalyzeR); library(sva)})
DEST <- file.path(Sys.getenv("BOOKCHAPTER_DIR"), "full_run_analysis")
gtf  <- file.path(DEST, "gencode.v48.quantified_subset.gtf")

counts <- read.table(file.path(DEST,"percell_counts_allclusters.tsv"),
                     header=TRUE, sep="\t", row.names=1, check.names=FALSE)
design <- read.table(file.path(DEST,"percell_design_allclusters.tsv"), header=TRUE, sep="\t")
colnames(design) <- c("sampleID","condition")
stopifnot(all(colnames(counts)==design$sampleID))

# --- SVA: estimate surrogate variables, protecting the condition ---
cm  <- as.matrix(counts)
cm  <- cm[rowSums(cm) > 0, ]                       # drop all-zero isoforms
mod  <- model.matrix(~condition, data=design)
mod0 <- model.matrix(~1, data=design)
cat("running svaseq on", nrow(cm), "isoforms x", ncol(cm), "cells...\n")
svobj <- svaseq(cm, mod, mod0)                     # auto-estimates n.sv
cat("surrogate variables found:", svobj$n.sv, "\n")
if (svobj$n.sv > 0) {
  sv <- as.data.frame(svobj$sv); colnames(sv) <- paste0("SV", seq_len(ncol(sv)))
  design <- cbind(design, sv)
}
write.table(design, file.path(DEST,"percell_design_allclusters_sva.tsv"),
            sep="\t", row.names=FALSE, quote=FALSE)

# --- DTU with SV-augmented design ---
counts2 <- cbind(isoform_id=rownames(counts), counts)
sas <- importRdata(isoformCountMatrix=counts2, designMatrix=design,
                   isoformExonAnnoation=gtf, removeNonConvensionalChr=TRUE,
                   ignoreAfterPeriod=FALSE, showProgress=FALSE)
sas <- preFilter(sas, geneExpressionCutoff=1, isoformExpressionCutoff=0,
                 removeSingleIsoformGenes=TRUE)
sas <- isoformSwitchTestSatuRn(sas, reduceToSwitchingGenes=TRUE, alpha=0.05, dIFcutoff=0.1)

cat("\n=== SVA-corrected per-pairwise switch summary ===\n")
print(extractSwitchSummary(sas))
write.csv(sas$isoformSwitchAnalysis, file.path(DEST,"saturn_dtu_allclusters_sva.csv"), row.names=FALSE)
cat("\nwritten: saturn_dtu_allclusters_sva.csv\n")
saveRDS(sas, file = file.path(Sys.getenv("BOOKCHAPTER_DIR"), "results/switchlist_saturn_sva.rds"))
