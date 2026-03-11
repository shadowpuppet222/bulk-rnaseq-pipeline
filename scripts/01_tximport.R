# =============================================================================
# 01_tximport.R
# Bulk RNA-seq Pipeline — Transcript-to-Gene Summarization via tximport
#
# Author: Omar Cortez-Toledo
# Description:
#   Imports Salmon quantification output (quant.sf files) and summarizes
#   transcript-level estimates to gene-level counts using tximport.
#   Generates tx2gene mapping from GENCODE GTF and saves RDS objects
#   for downstream DESeq2 analysis.
# =============================================================================

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
for (pkg in c("tximport", "txdbmaker", "AnnotationDbi")) {
  if (!requireNamespace(pkg, quietly = TRUE)) BiocManager::install(pkg)
}
library(tximport)
library(txdbmaker)
library(AnnotationDbi)
library(readr)
library(dplyr)

# =============================================================================
# USER CONFIGURATION
# =============================================================================

GTF_PATH   <- "path/to/gencode.vXX.annotation.gtf.gz"
SALMON_DIR <- "path/to/salmon/output/"
OUT_DIR    <- "results/"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

samples <- data.frame(
  sample    = c("H3_1", "H3_2", "H3_3", "H3_4", "H3_5", "H3_6"),
  condition = c("vehicle", "vehicle", "vehicle",
                "oxaliplatin", "oxaliplatin", "oxaliplatin"),
  stringsAsFactors = FALSE
)

# =============================================================================
# STEP 1: Build tx2gene from GTF
# =============================================================================

message("Building TxDb from GTF...")
txdb    <- txdbmaker::makeTxDbFromGFF(GTF_PATH)
k       <- keys(txdb, keytype = "TXNAME")
tx2gene <- AnnotationDbi::select(txdb, keys = k, keytype = "TXNAME", columns = "GENEID")

write_csv(tx2gene, file.path(OUT_DIR, "tx2gene.csv"))
saveRDS(tx2gene,   file.path(OUT_DIR, "tx2gene.rds"))

# =============================================================================
# STEP 2: Locate quant.sf files
# =============================================================================

files <- file.path(SALMON_DIR, samples$sample, "quant.sf")
names(files) <- samples$sample
missing <- files[!file.exists(files)]
if (length(missing) > 0) stop("Missing quant.sf:\n", paste(missing, collapse = "\n"))
message("All quant.sf files found.")

# =============================================================================
# STEP 3: tximport
# =============================================================================

message("Running tximport...")
txi <- tximport(
  files               = files,
  type                = "salmon",
  tx2gene             = tx2gene,
  ignoreTxVersion     = FALSE,
  txOut               = FALSE,
  countsFromAbundance = "lengthScaledTPM"
)
message("Count matrix: ", paste(dim(txi$counts), collapse = " x "))

saveRDS(txi,     file.path(OUT_DIR, "tximport_txi.rds"))
saveRDS(files,   file.path(OUT_DIR, "files.rds"))
saveRDS(samples, file.path(OUT_DIR, "samples.rds"))

sessionInfo()
message("=== 01_tximport.R complete ===")
