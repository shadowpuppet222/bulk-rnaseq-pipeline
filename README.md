# Bulk RNA-seq Analysis Pipeline

**Author:** Omar Cortez-Toledo  
**Affiliation:** Lytle Lab, Medical College of Wisconsin  
**Context:** Developed to characterize oxaliplatin-induced transcriptional changes in liver microenvironmental cells (HUVECs, AFT024 fibroblasts, C166 endothelial cells) in the context of PDAC chemotherapy-associated metastasis.

---

## Overview

End-to-end bulk RNA-seq analysis pipeline built from scratch, covering raw FASTQ processing through publication-quality differential expression and pathway enrichment. Validated against established benchmarks and applied to a 3-cell-line, 2-condition experimental design (oxaliplatin vs. vehicle).

**Key findings:** Oxaliplatin treatment upregulates TIMP1 transcription in liver endothelial cells and fibroblasts — but not hepatocytes — establishing a pro-metastatic niche in PDAC. Results contributed to thesis work and a 2025 AACR conference abstract.

---

## Pipeline Architecture

```
Raw FASTQ
    │
    ▼
[bash/sortmerna_pipeline.sh]
    ├── fastp          (adapter trimming, QC)
    ├── SortMeRNA      (rRNA depletion)
    └── MultiQC        (QC summary report)
    │
    ▼
Salmon quant.sf files
    │
    ▼
[scripts/01_tximport.R]
    └── tximport       (transcript → gene summarization, lengthScaledTPM)
    │
    ▼
[scripts/02_deseq2.R]
    └── DESeq2         (DE analysis, LFC shrinkage via ashr)
    │
    ▼
[scripts/03_annotation.R]
    └── BioMart        (HGNC symbols, Entrez IDs, gene biotype)
    │
    ▼
[scripts/04_visualization.R]
    ├── PCA plot       (VST-normalized)
    ├── Sample distance heatmap
    ├── Top DEG heatmap (ComplexHeatmap, Z-score)
    └── Volcano plot   (EnhancedVolcano)
    │
    ▼
[scripts/05_gsea.R]
    ├── GO GSEA        (Biological Process)
    ├── KEGG GSEA
    └── Reactome GSEA
```

---

## Requirements

### R packages
```r
install.packages(c("tidyverse", "ggplot2", "pheatmap", "RColorBrewer"))
BiocManager::install(c(
  "tximport", "txdbmaker", "AnnotationDbi",
  "DESeq2", "ashr", "biomaRt",
  "EnhancedVolcano", "ComplexHeatmap", "circlize",
  "clusterProfiler", "enrichplot", "ReactomePA",
  "org.Hs.eg.db", "org.Mm.eg.db"
))
```

### Command-line tools
```bash
conda install -c bioconda fastp sortmerna multiqc salmon
```

---

## Usage

### 1. Preprocessing
```bash
bash bash/sortmerna_pipeline.sh
```

### 2. Salmon quantification (per sample)
```bash
salmon quant -i path/to/salmon_index -l A \
  -1 results/sortmerna/SAMPLE_clean_fwd.fastq.gz \
  -2 results/sortmerna/SAMPLE_clean_rev.fastq.gz \
  -p 8 --validateMappings -o results/salmon/SAMPLE
```

### 3. R pipeline
```bash
Rscript scripts/01_tximport.R
Rscript scripts/02_deseq2.R
Rscript scripts/03_annotation.R
Rscript scripts/04_visualization.R
Rscript scripts/05_gsea.R
```

> Edit the `USER CONFIGURATION` block at the top of each script for your environment.

---

## Biological Context

**Cell lines:** HUVECs (human endothelial), AFT024 (mouse fibroblast), C166 (mouse endothelial)  
**Design:** Oxaliplatin vs. vehicle (DMSO), n=6 replicates, paired-end sequencing  
**Genome:** GENCODE v45 (human), GENCODE vM35 (mouse)

---

## Citation

> Cortez-Toledo, O. (2025). *A PARADOX IN PLATINUM: Oxaliplatin Treatment Accelerates Metastasis by Triggering Timp-1 Secretion* [M.Sc. thesis]. Medical College of Wisconsin.

> Cortez-Toledo O, et al. Abstract A010: Chemotherapy-associated liver damage accelerates pancreatic cancer liver metastasis. *Cancer Research*. 2025;85(18_Supplement_3):A010.

---

## License

MIT License — free to use and adapt with attribution.
