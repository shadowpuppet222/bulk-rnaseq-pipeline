# =============================================================================
# 05_gsea.R
# Bulk RNA-seq Pipeline — Gene Set Enrichment Analysis
#
# Author: Omar Cortez-Toledo
# Description:
#   GSEA using pre-ranked log2FC gene lists. Runs GO (BP), KEGG, and Reactome
#   via clusterProfiler and ReactomePA. Generates dotplots, emapplots, cnetplots.
# =============================================================================

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
for (pkg in c("clusterProfiler", "enrichplot", "ReactomePA", "org.Hs.eg.db", "DOSE")) {
  if (!requireNamespace(pkg, quietly = TRUE)) BiocManager::install(pkg)
}
library(clusterProfiler); library(enrichplot)
library(ReactomePA); library(org.Hs.eg.db); library(ggplot2)

# =============================================================================
# USER CONFIGURATION
# =============================================================================

KEGG_ORGANISM     <- "hsa"      # "hsa" human, "mmu" mouse
REACTOME_ORGANISM <- "human"    # "human" or "mouse"
ORG_DB            <- org.Hs.eg.db
GSEA_PVAL         <- 0.05
GSEA_MINSIZE      <- 10
GSEA_MAXSIZE      <- 500
OUT_DIR           <- "results/"
FIGURES_DIR       <- "figures/"
dir.create(FIGURES_DIR, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# STEP 1: Build ranked gene list (Entrez IDs)
# =============================================================================

res_annot <- readRDS(file.path(OUT_DIR, "res_annot.rds"))
gene_map  <- readRDS(file.path(OUT_DIR, "gene_map_entrez.rds"))

gene_ranks <- res_annot$log2FoldChange
names(gene_ranks) <- res_annot$gene_id_clean
gene_ranks <- gene_ranks[names(gene_ranks) %in% gene_map$ensembl_gene_id]
names(gene_ranks) <- gene_map$entrezgene_id[match(names(gene_ranks), gene_map$ensembl_gene_id)]
gene_ranks <- sort(gene_ranks, decreasing = TRUE)
gene_ranks <- gene_ranks[!is.na(names(gene_ranks))]
gene_ranks <- gene_ranks[!duplicated(names(gene_ranks))]
message("Ranked genes: ", length(gene_ranks))

# =============================================================================
# STEP 2: GO GSEA
# =============================================================================

ego <- gseGO(geneList = gene_ranks, OrgDb = ORG_DB, keyType = "ENTREZID",
             ont = "BP", minGSSize = GSEA_MINSIZE, maxGSSize = GSEA_MAXSIZE,
             pvalueCutoff = GSEA_PVAL, verbose = FALSE)
write.csv(as.data.frame(ego), file.path(OUT_DIR, "gsea_go_results.csv"), row.names = FALSE)
saveRDS(ego, file.path(OUT_DIR, "gsea_go.rds"))

pdf(file.path(FIGURES_DIR, "gsea_go_dotplot.pdf"), width = 10, height = 7)
print(dotplot(ego, showCategory = 30, title = "GO BP — Top 30 Terms"))
dev.off()

pdf(file.path(FIGURES_DIR, "gsea_go_emapplot.pdf"), width = 10, height = 8)
print(emapplot(ego, showCategory = 40, layout = "kk"))
dev.off()

pdf(file.path(FIGURES_DIR, "gsea_go_cnetplot.pdf"), width = 12, height = 10)
print(cnetplot(ego, showCategory = 10, foldChange = gene_ranks, colorEdge = TRUE))
dev.off()

# =============================================================================
# STEP 3: KEGG GSEA
# =============================================================================

ekegg <- gseKEGG(geneList = gene_ranks, organism = KEGG_ORGANISM,
                 keyType = "ncbi-geneid", minGSSize = GSEA_MINSIZE,
                 maxGSSize = GSEA_MAXSIZE, pvalueCutoff = GSEA_PVAL, verbose = FALSE)
write.csv(as.data.frame(ekegg), file.path(OUT_DIR, "gsea_kegg_results.csv"), row.names = FALSE)
saveRDS(ekegg, file.path(OUT_DIR, "gsea_kegg.rds"))

pdf(file.path(FIGURES_DIR, "gsea_kegg_dotplot.pdf"), width = 10, height = 7)
print(dotplot(ekegg, showCategory = 25, title = "KEGG — Top 25 Pathways"))
dev.off()

# =============================================================================
# STEP 4: Reactome GSEA
# =============================================================================

ereactome <- gsePathway(geneList = gene_ranks, organism = REACTOME_ORGANISM,
                        minGSSize = GSEA_MINSIZE, maxGSSize = GSEA_MAXSIZE,
                        pvalueCutoff = GSEA_PVAL, verbose = FALSE)
write.csv(as.data.frame(ereactome), file.path(OUT_DIR, "gsea_reactome_results.csv"), row.names = FALSE)
saveRDS(ereactome, file.path(OUT_DIR, "gsea_reactome.rds"))

pdf(file.path(FIGURES_DIR, "gsea_reactome_dotplot.pdf"), width = 10, height = 7)
print(dotplot(ereactome, showCategory = 25, title = "Reactome — Top 25 Pathways"))
dev.off()

sessionInfo()
message("=== 05_gsea.R complete ===")
