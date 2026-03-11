# =============================================================================
# 03_annotation.R
# Bulk RNA-seq Pipeline — BioMart Gene Annotation & Entrez ID Mapping
#
# Author: Omar Cortez-Toledo
# Description:
#   Annotates DESeq2 results with HGNC symbols, gene biotype, and Entrez IDs
#   via Ensembl BioMart. Entrez mapping required for GSEA (clusterProfiler).
# =============================================================================

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("biomaRt", quietly = TRUE)) BiocManager::install("biomaRt")
library(biomaRt)
library(dplyr)
library(readr)

# =============================================================================
# USER CONFIGURATION
# =============================================================================

BIOMART_DATASET <- "hsapiens_gene_ensembl"  # or "mmusculus_gene_ensembl"
OUT_DIR <- "results/"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# STEP 1: Load DESeq2 results
# =============================================================================

res_df      <- readRDS(file.path(OUT_DIR, "res_df.rds"))
sig_res     <- readRDS(file.path(OUT_DIR, "sig_res.rds"))
ensembl_ids <- gsub("\\..*", "", res_df$gene_id)

# =============================================================================
# STEP 2: BioMart queries
# =============================================================================

message("Connecting to Ensembl BioMart...")
ensembl <- useEnsembl(biomart = "genes", dataset = BIOMART_DATASET)

annot <- getBM(
  attributes = c("ensembl_gene_id", "hgnc_symbol", "gene_biotype", "description"),
  filters    = "ensembl_gene_id",
  values     = ensembl_ids,
  mart       = ensembl
)

gene_map_all <- getBM(
  attributes = c("ensembl_gene_id", "entrezgene_id"),
  filters    = "ensembl_gene_id",
  values     = ensembl_ids,
  mart       = ensembl
)

gene_map    <- gene_map_all[!is.na(gene_map_all$entrezgene_id), ]
gene_map_na <- gene_map_all[is.na(gene_map_all$entrezgene_id), ]
message("Genes with Entrez: ", nrow(gene_map), " | Missing: ", nrow(gene_map_na))

write.csv(gene_map,    file.path(OUT_DIR, "gene_map_entrez.csv"),         row.names = FALSE)
write.csv(gene_map_na, file.path(OUT_DIR, "gene_map_entrez_missing.csv"), row.names = FALSE)

# =============================================================================
# STEP 3: Merge and deduplicate
# =============================================================================

res_df$gene_id_clean <- gsub("\\..*", "", res_df$gene_id)
res_annot <- merge(res_df, annot, by.x = "gene_id_clean", by.y = "ensembl_gene_id", all.x = TRUE)
res_annot <- res_annot[order(res_annot$padj, na.last = TRUE), ]
res_annot <- res_annot[!duplicated(res_annot$gene_id_clean), ]

write.csv(res_annot, file.path(OUT_DIR, "deseq2_results_annotated.csv"), row.names = FALSE)

sig_annot <- res_annot[res_annot$gene_id_clean %in% gsub("\\..*", "", sig_res$gene_id), ]
write.csv(sig_annot, file.path(OUT_DIR, "deseq2_significant_annotated.csv"), row.names = FALSE)

saveRDS(res_annot, file.path(OUT_DIR, "res_annot.rds"))
saveRDS(gene_map,  file.path(OUT_DIR, "gene_map_entrez.rds"))

sessionInfo()
message("=== 03_annotation.R complete ===")
