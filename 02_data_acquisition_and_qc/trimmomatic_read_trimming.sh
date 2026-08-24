#!/usr/bin/env bash
# ==============================================================================
# Script      : trimmomatic_read_trimming.sh
# Purpose     : Adapter removal and quality trimming of raw Illumina reads.
#               Re-run FastQC afterwards (see fastqc_quality_check.sh) to
#               confirm the trimming improved read quality.
# Module      : Module 2 - Quality Control & Pre-processing (Class 06)
# Tools       : Trimmomatic
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. Create and activate a dedicated Conda environment
# ------------------------------------------------------------------------------
conda create --name trimmomatic_env
conda activate trimmomatic_env
conda config --add channels bioconda
conda install trimmomatic

# ------------------------------------------------------------------------------
# 2. Basic quality trimming
# ------------------------------------------------------------------------------
# Single-end reads
trimmomatic SE input_file.fastq output_file_trimmed.fastq \
  LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:36

# Paired-end reads
trimmomatic PE input_file_1.fastq input_file_2.fastq \
  output_file_1_paired.fastq output_file_1_unpaired.fastq \
  output_file_2_paired.fastq output_file_2_unpaired.fastq \
  LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:36

# ------------------------------------------------------------------------------
# 3. Paired-end reads with Illumina adapter clipping
# ------------------------------------------------------------------------------
trimmomatic PE SRR25120370_1.fastq SRR25120370_2.fastq \
  output_file_1_paired.fastq output_file_1_unpaired.fastq \
  output_file_2_paired.fastq output_file_2_unpaired.fastq \
  ILLUMINACLIP:TruSeq3-PE.fa:2:30:10:2:TRUE \
  LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:36

# ------------------------------------------------------------------------------
# 4. Same as above, additionally trimming a fixed number of bases from the
#    start of each read (useful when FastQC shows biased base composition
#    in the first few cycles)
# ------------------------------------------------------------------------------
trimmomatic PE SRR25120370_1.fastq SRR25120370_2.fastq \
  output_file_1_paired.fastq output_file_1_unpaired.fastq \
  output_file_2_paired.fastq output_file_2_unpaired.fastq \
  ILLUMINACLIP:TruSeq3-PE.fa:2:30:10:2:TRUE HEADCROP:10 \
  LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:36

conda deactivate
