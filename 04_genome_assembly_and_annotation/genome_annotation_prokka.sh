#!/usr/bin/env bash
# ==============================================================================
# Script      : genome_annotation_prokka.sh
# Purpose     : Annotate a bacterial genome assembly (genes, CDS, tRNAs,
#               rRNAs) with Prokka.
# Module      : Module 4 - Bacterial Genome Assembly & Annotation (Class 09)
# Tools       : Prokka
# Input       : contigs.fasta (SPAdes output)
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. Create and activate a dedicated Conda environment
# ------------------------------------------------------------------------------
conda create -n prokka_env
conda activate prokka_env
conda install -c bioconda prokka
prokka --version

# ------------------------------------------------------------------------------
# 2. Run Prokka
# ------------------------------------------------------------------------------
prokka --outdir annotation_output --prefix genome contigs.fasta

# Customised run specifying the kingdom explicitly
prokka --kingdom Bacteria --outdir annotation_output --prefix genome contigs.fasta

# ------------------------------------------------------------------------------
# Parameter reference
# ------------------------------------------------------------------------------
# --outdir annotation_output : directory to save annotation results
# --prefix genome             : prefix for output files (genome.gff, genome.faa, ...)
# --kingdom Bacteria          : taxonomic kingdom (Bacteria, Archaea, Mitochondria, Viruses)
# --cpus 8                    : number of CPU threads
# contigs.fasta                : input assembly, typically the SPAdes output

conda deactivate

# ------------------------------------------------------------------------------
# Troubleshooting: Prokka can fail if it pulls an incompatible BLAST version
# ------------------------------------------------------------------------------
# conda remove blast
# conda install -c bioconda blast=2.2.31
# conda install -c bioconda prokka
