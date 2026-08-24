#!/usr/bin/env bash
# ==============================================================================
# Script      : read_mapping_bwa_samtools.sh
# Purpose     : Align trimmed reads to a reference genome, then sort, index
#               and QC the resulting alignment, ready for variant calling.
# Module      : Module 3 - Reference-Based Mapping & Variant Calling (Class 07)
# Tools       : BWA-MEM, SAMtools, IGV
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. Create and activate a dedicated Conda environment
# ------------------------------------------------------------------------------
conda create --name mapping_vcf
conda activate mapping_vcf
sudo apt-get update && sudo apt-get install -y bwa samtools

# ------------------------------------------------------------------------------
# 2. Index the reference genome
# ------------------------------------------------------------------------------
bwa index reference.fasta
samtools faidx reference.fasta

# ------------------------------------------------------------------------------
# 3. Align paired-end reads with BWA-MEM
# ------------------------------------------------------------------------------
bwa mem reference.fasta R1.fastq R2.fastq > aligned_reads.sam

# ------------------------------------------------------------------------------
# 4. Convert, sort and index the alignment
# ------------------------------------------------------------------------------
samtools view -S -b aligned_reads.sam > aligned_reads.bam
samtools sort aligned_reads.bam -o aligned_reads_sorted.bam
samtools index aligned_reads_sorted.bam

# ------------------------------------------------------------------------------
# 5. Generate an alignment summary report
# ------------------------------------------------------------------------------
samtools flagstat aligned_reads_sorted.bam > report_aligned_reads_sorted.txt

conda deactivate

# ------------------------------------------------------------------------------
# 6. (Optional) Visual inspection of the alignment in IGV
# ------------------------------------------------------------------------------
conda create -n igv_env python=3.9 -y
conda activate igv_env
conda install -c bioconda igv
igv
# In the IGV GUI:
#   Genomes -> Load Genome from File  -> reference.fasta
#   File    -> Load from File         -> aligned_reads_sorted.bam
conda deactivate
