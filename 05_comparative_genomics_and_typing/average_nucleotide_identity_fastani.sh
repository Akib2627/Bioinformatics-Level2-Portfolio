#!/usr/bin/env bash
# ==============================================================================
# Script      : average_nucleotide_identity_fastani.sh
# Purpose     : Compute pairwise Average Nucleotide Identity (ANI) between a
#               set of genomes to assess species-level relatedness.
# Module      : Module 4 - Basic Genome Analysis / Comparative Genomics
# Tools       : FastANI
# ==============================================================================

conda create -n fastani_env
conda activate fastani_env
conda install -c conda-forge -c bioconda fastani

# Build a list of genome FASTA files to compare
ls ./raw_data/*.fna > genome_list.txt

# All-vs-all ANI, with a full identity matrix output
fastANI --ql genome_list.txt --rl genome_list.txt \
  -o fastani_output.txt -t 4 --matrix

conda deactivate
