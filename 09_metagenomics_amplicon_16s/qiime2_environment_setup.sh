#!/usr/bin/env bash
# ==============================================================================
# Script      : qiime2_environment_setup.sh
# Purpose     : Install the QIIME 2 amplicon distribution and download the
#               SILVA 138.2 reference database used for taxonomy assignment.
# Module      : Module 6 - Metagenomics Part 1: Amplicon (16S rRNA), Class 14
#               (Intro to Metagenomics & QIIME2)
# Tools       : Conda, QIIME 2 (amplicon distribution)
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. Create the QIIME 2 amplicon environment
# ------------------------------------------------------------------------------
conda config --set channel_priority flexible
conda clean --all -y

wget https://raw.githubusercontent.com/qiime2/distributions/refs/heads/dev/2026.7/qiime2/released/rachis-qiime2-linux-64-conda.yml
conda env create -n qiime2_env --file rachis-qiime2-linux-64-conda.yml
rm rachis-qiime2-linux-64-conda.yml

conda activate qiime2_env
qiime info

# ------------------------------------------------------------------------------
# 2. Download the SILVA 138.2 reference database (for taxonomy assignment)
# ------------------------------------------------------------------------------
# Genus-level classifier training set
wget -O silva_nr99_v138.2_toGenus_trainset.fa.gz \
  "https://zenodo.org/records/14169026/files/silva_nr99_v138.2_toGenus_trainset.fa.gz?download=1"

# Species-level exact-match assignment set
wget -O silva_v138.2_assignSpecies.fa.gz \
  "https://zenodo.org/records/14169026/files/silva_v138.2_assignSpecies.fa.gz?download=1"

# ------------------------------------------------------------------------------
# These two files are consumed directly by
# ../09_metagenomics_amplicon_16s/phyloseq_taxonomy_tree_and_barplots.R
# (assignTaxonomy() / addSpecies() via the DADA2/DECIPHER R packages).
# ------------------------------------------------------------------------------
