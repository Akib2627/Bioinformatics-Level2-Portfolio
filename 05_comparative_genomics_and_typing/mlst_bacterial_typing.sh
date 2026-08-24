#!/usr/bin/env bash
# ==============================================================================
# Script      : mlst_bacterial_typing.sh
# Purpose     : Multi-Locus Sequence Typing (MLST) of a bacterial genome
#               assembly against curated PubMLST allele schemes.
# Module      : Module 4 - Basic Genome Analysis (Whole Genome Identification)
# Tools       : mlst (T. Seemann)
# Reference   : PubMLST database - https://pubmlst.org/
# ==============================================================================

conda create -n mlst_env python=3.10
conda activate mlst_env
conda install -c bioconda -c conda-forge mlst

# Type a single assembly
mlst Pseudomonas_PAC1.fna

# Type every assembly in a folder at once
# mlst ./raw_data/*.fna > mlst_results.tsv

conda deactivate
