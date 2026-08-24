#!/usr/bin/env bash
# ==============================================================================
# Script      : assembly_quality_quast_checkm.sh
# Purpose     : Evaluate assembly quality (N50, L50, contig/scaffold counts,
#               misassemblies vs. a reference) with QUAST.
# Module      : Module 4 - Bacterial Genome Assembly & Annotation (Class 09)
# Tools       : QUAST
# Input       : contigs.fasta (SPAdes output)
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. Create and activate a dedicated Conda environment
# ------------------------------------------------------------------------------
conda create -n quast_env
conda activate quast_env
conda install -c bioconda quast

# ------------------------------------------------------------------------------
# 2. Run QUAST
# ------------------------------------------------------------------------------
# Basic report for a single assembly
quast contigs.fasta -o quast_output

# Compare several assemblies side by side
quast assembly1.fasta assembly2.fasta -o quast_output

# With a reference genome and multi-threading
quast contigs.fasta -o quast_output --threads 8 --reference reference_genome.fasta

conda deactivate

# ------------------------------------------------------------------------------
# See also: 02_data_acquisition_and_qc/download_ncbi_genome_assemblies.sh
# for the CheckM completeness/contamination workflow, which is run on the
# same assemblies to confirm they are suitable for downstream analysis.
# ------------------------------------------------------------------------------
