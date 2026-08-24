#!/usr/bin/env bash
# ==============================================================================
# Script      : cazyme_annotation_dbcan.sh
# Purpose     : Identify Carbohydrate-Active enZYmes (CAZymes) in a genome
#               assembly - relevant to carbon cycling / bioremediation
#               potential (Module 9 - Environmental Microbiomes).
# Module      : Module 8/9 - Functional & Environmental Metagenomics
# Tools       : run_dbcan (dbCAN3), web tool alternative
# ==============================================================================

# ------------------------------------------------------------------------------
# Option A: Web-based analysis
# ------------------------------------------------------------------------------
# Visit dbCAN3: https://pro.unl.edu/dbCAN2/blast.php

# ------------------------------------------------------------------------------
# Option B: Command-line analysis
# ------------------------------------------------------------------------------
conda create -n dbcan_env
conda activate dbcan_env
conda install -c bioconda -c conda-forge dbcan

run_dbcan CAZyme_annotation \
  --input_raw_data genome_assembly.fna \
  --output_dir ./output_folder/DBCAN_out/SAMPLE_NAME \
  --db_dir ./dbcan_db \
  --threads 8 \
  --mode prok \
  --verbose

conda deactivate

# ------------------------------------------------------------------------------
# Repeat for every genome of interest (one output subfolder per genome),
# then combine the overview.tsv files with cazyme_visualization.R
# ------------------------------------------------------------------------------
