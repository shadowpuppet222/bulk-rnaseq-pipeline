# =============================================================================
# 02_deseq2.R
# Bulk RNA-seq Pipeline — Differential Expression via DESeq2
#
# Author: Omar Cortez-Toledo
# Description:
#   Loads tximport output, runs DESeq2, applies LFC shrinkage (ashr),
#   filters significant genes, exports results for annotation and visualization.
# =============================================================================

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
for (pkg in c("DESeq2", "ashr")) {
  if (!requireNamespace(pkg, quietly = TRUE)) BiocManager::install(pkg)
}
library(DESeq2)

# =============================================================================
# USER CONFIGURATION
# =============================================================================

CONDITION_TEST <- "oxaliplatin"
CONDITION_REF  <- "vehicle"
SHRINK_METHOD  <- "ashr"
COUNT_FILTER   <- 10
PADJ_CUTOFF    <- 0.05
LFC_CUTOFF     <- 1.0
OUT_DIR        <- "results/"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# STEP 1: Load inputs
# =============================================================================

txi     <- readRDS(file.path(OUT_DIR, "tximport_txi.rds"))
samples <- readRDS(file.path(OUT_DIR, "samples.rds"))
samples$condition <- factor(samples$condition, levels = c(CONDITION_REF, CONDITION_TEST))
rownames(samples) <- samples$sample

# =============================================================================
# STEP 2: Build DESeqDataSet
# =============================================================================

dds <- DESeqDataSetFromTximport(txi, colData = samples, design = ~ condition)
dds <- dds[rowSums(counts(dds)) > COUNT_FILTER, ]
message("Genes after filter: ", nrow(dds))

# =============================================================================
# STEP 3: Run DESeq2
# =============================================================================

dds <- DESeq(dds)
saveRDS(dds, file.path(OUT_DIR, "dds.rds"))

# =============================================================================
# STEP 4: Extract + shrink results
# =============================================================================

res        <- results(dds, contrast = c("condition", CONDITION_TEST, CONDITION_REF))
coef_name  <- paste0("condition_", CONDITION_TEST, "_vs_", CONDITION_REF)
res        <- lfcShrink(dds, coef = coef_name, res = res, type = SHRINK_METHOD)
res_df     <- as.data.frame(res)
res_df$gene_id <- gsub("\\..*", "", rownames(res_df))
res_df     <- res_df[order(res_df$padj, na.last = TRUE), ]

write.csv(res_df, file.path(OUT_DIR, "deseq2_results_raw.csv"), row.names = TRUE)

# =============================================================================
# STEP 5: Filter significant DEGs
# =============================================================================

sig_res <- subset(res_df, padj < PADJ_CUTOFF & abs(log2FoldChange) > LFC_CUTOFF)
message("Significant DEGs: ", nrow(sig_res))
write.csv(sig_res, file.path(OUT_DIR, "deseq2_significant_genes.csv"), row.names = TRUE)

saveRDS(res_df,  file.path(OUT_DIR, "res_df.rds"))
saveRDS(sig_res, file.path(OUT_DIR, "sig_res.rds"))

sessionInfo()
message("=== 02_deseq2.R complete ===")
