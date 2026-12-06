#!/usr/bin/env Rscript
# R packages for clustering, differential transcript usage and switch consequences.
# Run once:  Rscript setup_R.R   (requires R >= 4.4)
repos <- "https://cloud.r-project.org"
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager", repos = repos)
BiocManager::install(c(
  "satuRn", "IsoformSwitchAnalyzeR", "sva", "BSgenome.Hsapiens.UCSC.hg38"
), update = FALSE, ask = FALSE)
install.packages("Seurat", repos = repos)                 # clustering
if (!requireNamespace("remotes", quietly = TRUE))
  install.packages("remotes", repos = repos)
remotes::install_github("noush-joglekar/scisorseqr")      # DIE cross-check
cat("R setup complete.\n")
