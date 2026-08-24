#!/usr/bin/env bash
# ==============================================================================
# Script      : genome_assembly_spades.sh
# Purpose     : De novo assemble a bacterial genome from short (and
#               optionally long) reads with SPAdes.
# Module      : Module 4 - Bacterial Genome Assembly & Annotation (Class 09)
# Tools       : SPAdes
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. Create and activate a dedicated Conda environment
# ------------------------------------------------------------------------------
conda create -n spades_env python=3.8 -y
conda activate spades_env
conda config --add channels bioconda
conda install -c bioconda spades

# ------------------------------------------------------------------------------
# 2. Assembly
# ------------------------------------------------------------------------------
# Paired-end reads
spades.py -1 R1.fastq -2 R2.fastq -o spades_output

# Single-end reads
spades.py -s reads.fastq -o spades_output

# Hybrid assembly (Illumina paired-end + Oxford Nanopore long reads)
spades.py -1 reads_1.fastq -2 reads_2.fastq \
  --nanopore nanopore_reads.fastq -o spades_output

# With more CPU threads and a memory cap (useful on shared servers)
spades.py -1 reads_1.fastq -2 reads_2.fastq -o spades_output \
  --threads 8 --memory 16

conda deactivate
