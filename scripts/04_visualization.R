# =============================================================================
# 04_visualization.R
# Bulk RNA-seq Pipeline — PCA, Heatmaps, Volcano Plot
#
# Author: Omar Cortez-Toledo
# Description:
#   Generates publication-quality figures: PCA, sample distance heatmap,
#   top DEG heatmap (ComplexHeatmap), and volcano plot (EnhancedVolcano).
# =============================================================================

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
for (pkg in c("DESeq2", "EnhancedVolcano", "ComplexHeatmap", "circlize")) {
  if (!requireNamespace(pkg, quietly = TRUE)) BiocManager::install(pkg)
}
library(DESeq2); library(ggplot2); library(pheatmap)
library(RColorBrewer); library(EnhancedVolcano)
library(ComplexHeatmap); library(circlize)

# =============================================================================
# USER CONFIGURATION
# =============================================================================

PADJ_CUTOFF     <- 0.05
LFC_CUTOFF      <- 1.0
TOP_N_GENES     <- 50
HIGHLIGHT_GENES <- c("TIMP1", "VEGFA")
OUT_DIR         <- "results/"
FIGURES_DIR     <- "figures/"
dir.create(FIGURES_DIR, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# STEP 1: Load inputs
# =============================================================================

dds       <- readRDS(file.path(OUT_DIR, "dds.rds"))
res_annot <- readRDS(file.path(OUT_DIR, "res_annot.rds"))
txi       <- readRDS(file.path(OUT_DIR, "tximport_txi.rds"))
vsd       <- vst(dds, blind = TRUE)

# =============================================================================
# STEP 2: PCA Plot
# =============================================================================

pcaData    <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))

pca_plot <- ggplot(pcaData, aes(PC1, PC2, color = condition, label = name)) +
  geom_point(size = 4) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  coord_fixed() + theme_minimal(base_size = 12) +
  ggtitle("PCA — VST-Normalized Counts")

ggsave(file.path(FIGURES_DIR, "pca_plot.pdf"), plot = pca_plot, width = 7, height = 5)
write.csv(pcaData, file.path(OUT_DIR, "pca_coordinates.csv"), row.names = FALSE)

# =============================================================================
# STEP 3: Sample Distance Heatmap
# =============================================================================

sampleDists      <- dist(t(assay(vsd)))
sampleDistMatrix <- as.matrix(sampleDists)
annotation_col   <- as.data.frame(colData(vsd)[, "condition", drop = FALSE])

pdf(file.path(FIGURES_DIR, "sample_distance_heatmap.pdf"), width = 7, height = 6)
pheatmap(sampleDistMatrix,
         clustering_distance_rows = sampleDists,
         clustering_distance_cols = sampleDists,
         col            = colorRampPalette(rev(brewer.pal(9, "Blues")))(255),
         annotation_col = annotation_col,
         main           = "Sample-to-Sample Distance Heatmap")
dev.off()

# =============================================================================
# STEP 4: Top DEG Heatmap (ComplexHeatmap)
# =============================================================================

sig_res   <- subset(res_annot, padj < PADJ_CUTOFF & abs(log2FoldChange) > LFC_CUTOFF)
top_genes <- head(sig_res[order(sig_res$padj), ], TOP_N_GENES)
vst_mat   <- assay(vsd)
top_mat   <- vst_mat[rownames(vst_mat) %in% top_genes$gene_id_clean, ]
sym_map   <- setNames(top_genes$hgnc_symbol, top_genes$gene_id_clean)
rownames(top_mat) <- ifelse(
  sym_map[rownames(top_mat)] != "" & !is.na(sym_map[rownames(top_mat)]),
  sym_map[rownames(top_mat)], rownames(top_mat)
)
top_mat_z <- t(scale(t(top_mat)))
col_fun   <- colorRamp2(c(-2, 0, 2), c("navy", "white", "firebrick"))
ha <- HeatmapAnnotation(
  Condition = colData(vsd)$condition,
  col = list(Condition = c(vehicle = "steelblue", oxaliplatin = "tomato"))
)
ht <- Heatmap(top_mat_z, name = "Z-score", col = col_fun, top_annotation = ha,
              row_names_gp = gpar(fontsize = 7), column_names_gp = gpar(fontsize = 9),
              column_title = paste0("Top ", TOP_N_GENES, " DEGs"))

pdf(file.path(FIGURES_DIR, "top_deg_heatmap.pdf"), width = 9, height = 11)
draw(ht)
dev.off()

# =============================================================================
# STEP 5: Volcano Plot
# =============================================================================

pdf(file.path(FIGURES_DIR, "volcano_plot.pdf"), width = 9, height = 7)
EnhancedVolcano(res_annot, lab = res_annot$hgnc_symbol,
                x = "log2FoldChange", y = "padj",
                selectLab = HIGHLIGHT_GENES,
                pCutoff = PADJ_CUTOFF, FCcutoff = LFC_CUTOFF,
                title = "Oxaliplatin vs Vehicle",
                subtitle = "DESeq2 + LFC shrinkage (ashr)")
dev.off()

sessionInfo()
message("=== 04_visualization.R complete ===")
