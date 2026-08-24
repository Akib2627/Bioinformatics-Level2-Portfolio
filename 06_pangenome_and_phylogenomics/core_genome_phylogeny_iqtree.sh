#!/usr/bin/env bash
# ==============================================================================
# Script      : core_genome_phylogeny_iqtree.sh
# Purpose     : Build a maximum-likelihood core-genome phylogenetic tree from
#               the Panaroo core-gene alignment.
# Module      : Module 4 - Pan-Genome Analysis / Core Genome Phylogenomics
# Tools       : IQ-TREE 2, MAFFT
# Input       : panaroo_results/core_gene_alignment.aln
# ==============================================================================

conda create -n phylogeny_env
conda activate phylogeny_env
conda install -c bioconda -c conda-forge iqtree mafft

mkdir -p phylogeny_output

# -m MFP     : automatically select the best-fit substitution model
# -bb 1000   : 1000 ultrafast bootstrap replicates for branch support
# -nt AUTO   : automatically choose the number of threads
iqtree2 -s panaroo_results/core_gene_alignment.aln \
  -m MFP -bb 1000 -nt AUTO \
  -pre phylogeny_output/core_genome_tree

conda deactivate

# ------------------------------------------------------------------------------
# Visualization
# ------------------------------------------------------------------------------
# Upload phylogeny_output/core_genome_tree.treefile to the iTOL web server
# (https://itol.embl.de/) and layer on the annotation datasets in
# ./itol_annotation_templates/ (strain colour strips, isolation-source
# strips, simple-bar metrics, etc.) to build a publication-style figure.
