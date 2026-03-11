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
  -p 8 --validateMappings --gcBias -o results/salmon/SAMPLE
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

## Tool Citations

If you use this pipeline, please cite the following tools:

**fastp**
> Chen S, Zhou Y, Chen Y, Gu J. fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics*. 2018;34(17):i884–i890. https://doi.org/10.1093/bioinformatics/bty560

**SortMeRNA**
> Kopylova E, Noé L, Touzet H. SortMeRNA: fast and accurate filtering of ribosomal RNAs in metatranscriptomic data. *Bioinformatics*. 2012;28(24):3211–3217. https://doi.org/10.1093/bioinformatics/bts611

**MultiQC**
> Ewels P, Magnusson M, Lundin S, Käller M. MultiQC: summarize analysis results for multiple tools and samples in a single report. *Bioinformatics*. 2016;32(19):3047–3048. https://doi.org/10.1093/bioinformatics/btw354

**Salmon**
> Patro R, Duggal G, Love MI, Irizarry RA, Kingsford C. Salmon provides fast and bias-aware quantification of transcript expression. *Nature Methods*. 2017;14:417–419. https://doi.org/10.1038/nmeth.4197

**tximport**
> Soneson C, Love MI, Robinson MD. Differential analyses for RNA-seq: transcript-level estimates improve gene-level inferences. *F1000Research*. 2015;4:1521. https://doi.org/10.12688/f1000research.7563.2

**DESeq2**
> Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*. 2014;15:550. https://doi.org/10.1186/s13059-014-0550-8

**ashr (LFC shrinkage)**
> Stephens M. False discovery rates: a new deal. *Biostatistics*. 2017;18(2):275–294. https://doi.org/10.1093/biostatistics/kxw041

**biomaRt**
> Durinck S, Spellman PT, Birney E, Huber W. Mapping identifiers for the integration of genomic datasets with the R/Bioconductor package biomaRt. *Nature Protocols*. 2009;4:1184–1191. https://doi.org/10.1038/nprot.2009.97

**EnhancedVolcano**
> Blighe K, Rana S, Lewis M. EnhancedVolcano: publication-ready volcano plots with enhanced colouring and labeling. *Bioconductor*. 2018. https://github.com/kevinblighe/EnhancedVolcano

**ComplexHeatmap**
> Gu Z, Eils R, Schlesner M. Complex heatmaps reveal patterns and correlations in multidimensional genomic data. *Bioinformatics*. 2016;32(18):2847–2849. https://doi.org/10.1093/bioinformatics/btw313

**clusterProfiler**
> Wu T, Hu E, Xu S, et al. clusterProfiler 4.0: A universal enrichment tool for interpreting omics data. *Innovation*. 2021;2(3):100141. https://doi.org/10.1016/j.xinn.2021.100141

**ReactomePA**
> Yu G, He QY. ReactomePA: an R/Bioconductor package for reactome pathway analysis and visualization. *Molecular BioSystems*. 2016;12(2):477–479. https://doi.org/10.1039/C5MB00663E

**GENCODE reference genome**
> Frankish A, et al. GENCODE reference annotation for the human and mouse genomes. *Nucleic Acids Research*. 2019;47(D1):D766–D773. https://doi.org/10.1093/nar/gky955

---

## Pipeline Citation

> Cortez-Toledo, O. (2025). *A PARADOX IN PLATINUM: Oxaliplatin Treatment Accelerates Metastasis by Triggering Timp-1 Secretion* [M.Sc. thesis]. Medical College of Wisconsin.

> Cortez-Toledo O, et al. Abstract A010: Chemotherapy-associated liver damage accelerates pancreatic cancer liver metastasis. *Cancer Research*. 2025;85(18_Supplement_3):A010. https://doi.org/10.1158/1538-7445.Pancreatic25-a010

---

## License

MIT License — free to use and adapt with attribution.
