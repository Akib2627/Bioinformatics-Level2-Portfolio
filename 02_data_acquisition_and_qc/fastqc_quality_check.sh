#!/usr/bin/env bash
# ==============================================================================
# Script      : fastqc_quality_check.sh
# Purpose     : Run FastQC on raw (or trimmed) FASTQ files for a visual
#               quality inspection - per-base quality, GC content, adapter
#               content, duplication levels, etc.
# Module      : Module 2 - Quality Control & Pre-processing (Class 05)
# Tools       : FastQC (aggregate many reports afterwards with MultiQC)
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. Create and activate a dedicated Conda environment
# ------------------------------------------------------------------------------
conda create -n fastqc_env
conda activate fastqc_env
conda config --add channels bioconda
conda install fastqc

# ------------------------------------------------------------------------------
# 2. Run FastQC
# ------------------------------------------------------------------------------
# Single-end file
fastqc your_file.fastq

# Paired-end files
fastqc your_file_1.fastq your_file_2.fastq

# Every FASTQ file in the current directory at once
fastqc *.fastq

conda deactivate

# ------------------------------------------------------------------------------
# Tip: aggregate many FastQC reports into one interactive summary
# ------------------------------------------------------------------------------
# conda create -n multiqc_env
# conda activate multiqc_env
# conda install -c bioconda multiqc
# multiqc .
