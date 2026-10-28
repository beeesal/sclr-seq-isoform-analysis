#!/usr/bin/env Rscript
# =============================================================================
# isa2_switch_consequences.R
#
# Functional consequences of isoform switches + alternative-splicing event
# decomposition, continuing from the satuRn/SVA DTU switchlist.
#
# This is a CONTINUATION of dtu_saturn_all_sva.R. That script builds and tests
# the switchAnalyzeRlist (`sas`) with isoformSwitchTestSatuRn(). Add this one
# line to the END of that script so the tested object is saved for reuse:
#
#     saveRDS(sas, file = file.path(RESULTS, "switchlist_saturn_sva.rds"))
#
# Then run this script. It answers the "so what?" of DTU:
#   (1) By what SPLICING MECHANISM do isoforms differ?  (exon skipping,
#       intron retention, alt 5'/3' splice site, alt TSS/TTS)   -> no external tools
#   (2) What is the FUNCTIONAL COST of each switch?  (NMD sensitivity, loss of
#       coding potential, ORF/sequence change, and - if CPAT/Pfam result files
#       are supplied - coding-potential and protein-domain gain/loss)
#
# The splicing + NMD/ORF layer needs only the genome (a BSgenome). CPAT and
# Pfam are OPTIONAL: if you have run them on the exported FASTA, point the two
# path variables below at the result files and they are folded in automatically;
# if not, the script runs the genome-only consequence set and says so.
#
# Reproducibility notes:
#   * The scmixology2 GTF is GENCODE (UCSC 'chr' chromosome naming), so the
#     matching genome package is BSgenome.Hsapiens.UCSC.hg38. If you built the
#     switchlist from an Ensembl GTF ('1' not 'chr1'), swap to the NCBI build
#     and set GENOME accordingly - a naming mismatch gives zero extracted ORFs.
#   * Install once:
#       BiocManager::install(c("IsoformSwitchAnalyzeR",
#                              "BSgenome.Hsapiens.UCSC.hg38"))
# =============================================================================

suppressMessages({
  library(IsoformSwitchAnalyzeR)
})

# ---- configuration ----------------------------------------------------------
PROJ      <- Sys.getenv("BOOKCHAPTER_DIR",
                        unset = ".")
RESULTS   <- file.path(PROJ, "results")
SWITCHLIST <- file.path(RESULTS, "switchlist_saturn_sva.rds")
SEQ_DIR   <- file.path(RESULTS, "isa2_sequences")   # exported FASTA for CPAT/Pfam
OUT_DIR   <- file.path(RESULTS, "isa2_consequences")
dir.create(SEQ_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# OPTIONAL external coding-potential / domain results. Leave as "" to skip.
CPAT_FILE <- Sys.getenv("CPAT_RESULT", unset = "")   # CPAT output (.ORF_prob.best.tsv / .dat)
CPAT_CUTOFF <- 0.725                                  # human coding cutoff (CPAT docs)
PFAM_FILE <- Sys.getenv("PFAM_RESULT", unset = "")   # pfam_scan.pl / hmmscan domtblout

ALPHA    <- 0.05
DIF      <- 0.10

# ---- load the tested switchlist ---------------------------------------------
if (!file.exists(SWITCHLIST)) {
  stop(sprintf(
    "Switchlist not found at %s\nAdd `saveRDS(sas, \"%s\")` to the end of dtu_saturn_all_sva.R and re-run it.",
    SWITCHLIST, SWITCHLIST))
}
sas <- readRDS(SWITCHLIST)
message(sprintf("Loaded switchlist: %d isoforms, %d genes, %d comparisons.",
                nrow(sas$isoformFeatures),
                length(unique(sas$isoformFeatures$gene_id)),
                nrow(unique(sas$isoformFeatures[, c("condition_1","condition_2")]))))

# ---- genome ------------------------------------------------------------------
suppressMessages(library(BSgenome.Hsapiens.UCSC.hg38))
GENOME <- BSgenome.Hsapiens.UCSC.hg38

# ---- (1) ORF prediction (needed for NMD + ORF-based consequences) -----------
# PTCDistance = 50 applies the 50-nt last-exon-junction rule for NMD calling.
message("Predicting ORFs (annotated-when-possible)...")
sas <- analyzeORF(
  sas,
  genomeObject = GENOME,
  orfMethod    = "longest",
  PTCDistance  = 50,
  showProgress = FALSE
)

# ---- (2) alternative-splicing event decomposition (no external tools) -------
message("Classifying alternative-splicing events...")
sas <- analyzeAlternativeSplicing(
  sas,
  onlySwitchingGenes = TRUE,
  alpha        = ALPHA,
  dIFcutoff    = DIF,
  showProgress = FALSE
)

# ---- export isoform sequences (for optional CPAT / Pfam downstream) ---------
# Writes nucleotide + amino-acid FASTA. Run CPAT / pfam_scan.pl on these, then
# re-run this script with CPAT_RESULT / PFAM_RESULT set to fold the results in.
message("Exporting isoform nt/aa FASTA for external coding-potential/domain tools...")
sas <- extractSequence(
  sas,
  genomeObject = GENOME,
  writeToFile  = TRUE,
  pathToOutput = SEQ_DIR,
  outputPrefix = "scmix_isoforms",
  removeShortAAseq = TRUE,
  removeLongAAseq  = FALSE
)

# ---- optional external analyses (gated on file existence) -------------------
consequences <- c("intron_retention", "NMD_status", "ORF_seq_similarity",
                  "ORF_genomic", "tss", "tts")

if (nzchar(CPAT_FILE) && file.exists(CPAT_FILE)) {
  message("Folding in CPAT coding potential...")
  sas <- analyzeCPAT(sas, pathToCPATresultFile = CPAT_FILE,
                     codingCutoff = CPAT_CUTOFF,
                     removeNoncodinORFs = FALSE)
  consequences <- c(consequences, "coding_potential")
} else {
  message("CPAT result not supplied - skipping coding-potential consequence.")
}

if (nzchar(PFAM_FILE) && file.exists(PFAM_FILE)) {
  message("Folding in Pfam protein domains...")
  sas <- analyzePFAM(sas, pathToPFAMresultFile = PFAM_FILE)
  consequences <- c(consequences, "domains_identified")
} else {
  message("Pfam result not supplied - skipping domain-gain/loss consequence.")
}

# ---- (3) switch consequences -------------------------------------------------
message(sprintf("Scoring switch consequences: %s",
                paste(consequences, collapse = ", ")))
sas <- analyzeSwitchConsequences(
  sas,
  consequencesToAnalyze = consequences,
  dIFcutoff    = DIF,
  alpha        = ALPHA,
  showProgress = FALSE
)

# ---- outputs -----------------------------------------------------------------
saveRDS(sas, file = file.path(OUT_DIR, "switchlist_with_consequences.rds"))

# number of switching genes WITH an annotated functional consequence
switch_consq <- extractSwitchSummary(sas, filterForConsequences = TRUE)
write.csv(switch_consq,
          file.path(OUT_DIR, "switch_summary_with_consequences.csv"),
          row.names = FALSE)

# per-consequence tally (gain vs loss), across all comparisons
consq_summary <- extractConsequenceSummary(
  sas, asFractionTotal = FALSE, plotGenes = FALSE,
  returnResult = TRUE, includeCombined = TRUE)
write.csv(consq_summary,
          file.path(OUT_DIR, "consequence_summary.csv"), row.names = FALSE)

# consequence enrichment: is loss favoured over gain? (binomial test per type)
consq_enrich <- extractConsequenceEnrichment(
  sas, returnResult = TRUE, returnSummary = TRUE,
  alpha = ALPHA, dIFcutoff = DIF)
write.csv(consq_enrich,
          file.path(OUT_DIR, "consequence_enrichment.csv"), row.names = FALSE)

# splicing-event decomposition: which AS types drive the switches
splice_summary <- extractSplicingSummary(
  sas, asFractionTotal = FALSE, plotGenes = FALSE,
  returnResult = TRUE)
write.csv(splice_summary,
          file.path(OUT_DIR, "splicing_summary.csv"), row.names = FALSE)

# splicing enrichment: which AS events are over-used in the gained isoform
splice_enrich <- extractSplicingEnrichment(
  sas, returnResult = TRUE, returnSummary = TRUE,
  alpha = ALPHA, dIFcutoff = DIF)
write.csv(splice_enrich,
          file.path(OUT_DIR, "splicing_enrichment.csv"), row.names = FALSE)

# per-isoform table: switch + AS flags + consequence detail (for the chapter)
if2 <- sas$isoformFeatures
write.csv(if2, file.path(OUT_DIR, "isoform_features_full.csv"), row.names = FALSE)

message("\n==== DONE ====")
message("Switching genes WITH a functional consequence (per comparison + Combined):")
# extractSwitchSummary(filterForConsequences=TRUE) returns columns
# Comparison / nrIsoforms / nrSwitches / nrGenes (nrGenes = genes w/ consequence)
print(switch_consq)
message(sprintf("Outputs written to: %s", OUT_DIR))
message("Key tables: consequence_summary.csv, consequence_enrichment.csv,")
message("            splicing_summary.csv, splicing_enrichment.csv")
