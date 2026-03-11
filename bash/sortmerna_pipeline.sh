#!/usr/bin/env bash
# =============================================================================
# sortmerna_pipeline.sh
# Bulk RNA-seq Pipeline — rRNA Depletion via fastp + SortMeRNA
#
# Author: Omar Cortez-Toledo
# Requirements: fastp, sortmerna, multiqc (conda: bioconda channel)
# Usage: bash bash/sortmerna_pipeline.sh
# =============================================================================

set -euo pipefail

# =============================================================================
# USER CONFIGURATION
# =============================================================================

FASTQ_DIR="path/to/fastq"
FASTP_OUT="results/fastp"
SMR_OUT="results/sortmerna"
QC_OUT="results/qc_reports"
SMR_INDEX="path/to/smr_v4.3_index"
SMR_REFS="path/to/sortmerna/data/rRNA_databases_v4/smr_v4.3_sensitive_db.fasta"
THREADS=8

mkdir -p "$FASTP_OUT" "$SMR_OUT" "$QC_OUT"

echo "========================================"
echo " SortMeRNA rRNA Depletion Pipeline"
echo " $(date)"
echo "========================================"

# =============================================================================
# STEP 1: fastp — adapter trimming + QC
# =============================================================================

for R1 in "${FASTQ_DIR}"/*_R1*.fastq.gz; do
    SAMPLE=$(basename "$R1" | sed 's/_R1.*//')
    R2="${FASTQ_DIR}/${SAMPLE}_R2_001.fastq.gz"
    [[ ! -f "$R2" ]] && echo "WARNING: R2 not found for ${SAMPLE}" && continue

    fastp \
        --in1  "$R1" --in2  "$R2" \
        --out1 "${FASTP_OUT}/${SAMPLE}_R1_trimmed.fastq.gz" \
        --out2 "${FASTP_OUT}/${SAMPLE}_R2_trimmed.fastq.gz" \
        --json "${QC_OUT}/${SAMPLE}_fastp.json" \
        --html "${QC_OUT}/${SAMPLE}_fastp.html" \
        --thread "$THREADS" \
        --detect_adapter_for_pe --correction --overrepresentation_analysis \
        2>> "${QC_OUT}/${SAMPLE}_fastp.log"

    echo "  fastp complete: ${SAMPLE}"
done

# =============================================================================
# STEP 2: SortMeRNA — rRNA depletion
# =============================================================================

for R1 in "${FASTP_OUT}"/*_R1_trimmed.fastq.gz; do
    SAMPLE=$(basename "$R1" | sed 's/_R1_trimmed.*//')
    R2="${FASTP_OUT}/${SAMPLE}_R2_trimmed.fastq.gz"
    SMR_SAMPLE_OUT="${SMR_OUT}/${SAMPLE}"
    WORKDIR="${SMR_SAMPLE_OUT}/workdir"
    mkdir -p "$SMR_SAMPLE_OUT" "$WORKDIR"

    sortmerna \
        --ref     "$SMR_REFS" \
        --reads   "$R1" --reads "$R2" \
        --workdir "$WORKDIR" \
        --kvdb    "${WORKDIR}/kvdb" \
        --idx-dir "$SMR_INDEX" \
        --fastx --other "${SMR_SAMPLE_OUT}/${SAMPLE}_clean" \
        --aligned "${SMR_SAMPLE_OUT}/${SAMPLE}_rRNA" \
        --paired-in --out2 \
        --threads "$THREADS" --num_alignments 1 \
        2>> "${SMR_SAMPLE_OUT}/${SAMPLE}_sortmerna.log"

    echo "  SortMeRNA complete: ${SAMPLE}"
done

# =============================================================================
# STEP 3: MultiQC summary
# =============================================================================

if command -v multiqc &> /dev/null; then
    multiqc "$QC_OUT" -o "$QC_OUT" --filename multiqc_report
else
    echo "MultiQC not found. Install: pip install multiqc"
fi

echo "========================================"
echo " Pipeline complete: $(date)"
echo "========================================"
