#!/usr/bin/env bash
# ==============================================================================
# Script      : functional_annotation_eggnog_mapper.sh
# Purpose     : Functionally annotate pan-genome/metagenome gene sets
#               (orthology, GO terms, KEGG pathways, COG categories) using
#               eggNOG-mapper.
# Module      : Module 8 - Functional Annotation & Pathway Analysis (Class 22)
# Tools       : eggNOG-mapper (terminal or web)
# Input       : panaroo_results/pan_genome_reference.fa
#               (from pangenome_analysis_panaroo.sh)
# ==============================================================================

# ------------------------------------------------------------------------------
# Option A: Web-based analysis
# ------------------------------------------------------------------------------
# Visit eggNOG-mapper: https://eggnog-mapper.cgmlab.org/submit/

# ------------------------------------------------------------------------------
# Option B: Command-line analysis
# ------------------------------------------------------------------------------
conda create -n function_env
conda activate function_env
conda install -c bioconda -c conda-forge pyseer eggnog-mapper

emapper.py -i panaroo_results/pan_genome_reference.fa \
  --itype CDS \
  -o eggnog_pangenome \
  --data_dir ./eggnog_db/ \
  --cpu 16 \
  --go_evidence experimental \
  --target_orthologs all \
  --seed_ortholog_evalue 0.001 \
  --tax_scope Bacteria

conda deactivate

# ------------------------------------------------------------------------------
# The resulting *.emapper.annotations file feeds directly into:
# ------------------------------------------------------------------------------
#   cog_category_visualization.R
#   go_term_visualization.R
#   kegg_pathway_visualization.R
