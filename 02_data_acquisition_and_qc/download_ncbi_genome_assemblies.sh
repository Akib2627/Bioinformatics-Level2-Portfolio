#!/usr/bin/env bash
# ==============================================================================
# Script      : download_ncbi_genome_assemblies.sh
# Purpose     : Retrieve reference/assembly genomes from the NCBI Genome
#               database, either via the browser or the NCBI datasets CLI,
#               then run a completeness/contamination check with CheckM.
# Module      : Module 1 - Data Acquisition & Formats (Class 02)
# Tools       : ncbi-datasets-cli, CheckM
# ==============================================================================

# ------------------------------------------------------------------------------
# Option A: Manual download via the NCBI website
# ------------------------------------------------------------------------------
# 1. Visit the NCBI Genome database: https://www.ncbi.nlm.nih.gov/datasets/genome/
# 2. Search for the organism of interest (e.g. "Pseudomonas aeruginosa").
# 3. Open the strain you want, click "Download".
# 4. Tick "RefSeq only" if you want curated assemblies, then confirm.

# ------------------------------------------------------------------------------
# Option B: Command-line download with the NCBI datasets CLI
# ------------------------------------------------------------------------------
conda create -n ncbi_download -c conda-forge
conda activate ncbi_download
conda install -c conda-forge ncbi-datasets-cli

# Download a genome by its RefSeq/GenBank accession number
datasets download genome accession GCF_033615795.1 --filename genome_assembly.zip

conda deactivate

# ------------------------------------------------------------------------------
# Genome quality assessment with CheckM (completeness / contamination)
# ------------------------------------------------------------------------------
conda create -n checkm_env
conda activate checkm_env
conda install -c bioconda -c conda-forge checkm-genome blast

# Run the taxonomy-specific CheckM workflow against a folder of *.fna genomes
# checkm taxonomy_wf <rank> "<taxon>" <input_folder> <output_folder> -t 8 -x fna
checkm taxonomy_wf genus "Klebsiella" ./raw_data ./output_folder -t 8 -x fna

conda deactivate

# ------------------------------------------------------------------------------
# Troubleshooting: CheckM / pplacer can fill up a small /tmp partition
# ------------------------------------------------------------------------------
# 1. Clear /tmp if it is full:
#      sudo rm -rf /tmp/*
# 2. Or point temporary files at a disk with more free space instead:
#      mkdir -p ~/tmp_checkm
#      export TMPDIR=~/tmp_checkm   # run this in the same session before CheckM
