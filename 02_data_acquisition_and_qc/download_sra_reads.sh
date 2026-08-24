#!/usr/bin/env bash
# ==============================================================================
# Script      : download_sra_reads.sh
# Purpose     : Download raw sequencing reads from NCBI's Sequence Read
#               Archive (SRA) and convert them to FASTQ format.
# Module      : Module 1 - Data Acquisition & Formats (Class 02)
# Tools       : SRA Toolkit (prefetch, fastq-dump)
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. Create and activate a dedicated Conda environment
# ------------------------------------------------------------------------------
conda create -n sra-tools
conda activate sra-tools
conda install bioconda::sra-tools

# ------------------------------------------------------------------------------
# 2. Download the raw .sra file for a given accession
# ------------------------------------------------------------------------------
# prefetch <SRR_accession>
prefetch SRR31793779

# ------------------------------------------------------------------------------
# 3. Convert the .sra file to paired-end FASTQ
# ------------------------------------------------------------------------------
# fastq-dump --split-files <SRR_accession>
fastq-dump --split-files SRR31793779

conda deactivate
