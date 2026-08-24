#!/usr/bin/env bash
# ==============================================================================
# Script      : plasmid_analysis_mobsuite.sh
# Purpose     : Reconstruct and classify plasmids from a bacterial genome
#               assembly.
# Module      : Module 4 - Basic Genome Analysis (Mobile Genetic Elements)
# Tools       : MOB-suite (mob_recon)
# ==============================================================================

conda create -n mob_suite_env
conda activate mob_suite_env
conda install -c bioconda -c conda-forge mob_suite -y

# Download/build the MOB-suite reference databases (first run only)
mob_init

# Reconstruct plasmids from an assembly
mob_recon --infile <input_assembly.fasta> --outdir <output_folder> --num_threads 4

conda deactivate
