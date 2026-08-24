#!/usr/bin/env bash
# ==============================================================================
# Script      : amr_gene_detection_abricate_rgi.sh
# Purpose     : Screen bacterial genome assemblies for Antimicrobial
#               Resistance (AMR) genes.
# Module      : Module 4 - Basic Genome Analysis (Antibiotic Resistance
#               Gene Detection) / Module 9 - Resistome surveillance
# Tools       : abricate (terminal, CARD database), RGI (web, CARD database)
# ==============================================================================

# ------------------------------------------------------------------------------
# Option A: Web-based analysis with RGI
# ------------------------------------------------------------------------------
# 1. Visit the RGI web tool: https://card.mcmaster.ca/analyze/rgi
# 2. Upload your assembly (.fna) file.

# ------------------------------------------------------------------------------
# Option B: Command-line screening with abricate
# ------------------------------------------------------------------------------
conda create -n abricate_env python=3.10
conda activate abricate_env
conda install -c bioconda -c conda-forge abricate

# List the AMR/virulence databases bundled with abricate
abricate --list

# Screen a genome against the CARD database
abricate --db card Pseudomonas_PAC1.fna > amr_results.txt

conda deactivate
