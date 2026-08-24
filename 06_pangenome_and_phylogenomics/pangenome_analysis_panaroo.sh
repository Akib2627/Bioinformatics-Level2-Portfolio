#!/usr/bin/env bash
# ==============================================================================
# Script      : pangenome_analysis_panaroo.sh
# Purpose     : Build a bacterial pan-genome (core + accessory genes) from a
#               collection of annotated genomes.
# Module      : Module 4 - Pan-Genome Analysis (Class 11)
# Tools       : Panaroo, MAFFT
# Input       : a folder of Prokka .gff annotation files (one per genome)
# ==============================================================================

conda create -n panaroo_env python=3.9 -y
conda activate panaroo_env
conda install -c conda-forge -c bioconda panaroo mafft -y

mkdir -p panaroo_results

# --clean-mode moderate strikes a good balance between error-correction and
# retaining true accessory genes; -a core also produces a core-gene alignment
# (used downstream for phylogenomics).
panaroo -i *.gff -o panaroo_results --clean-mode moderate -a core --aligner mafft -t 8

conda deactivate

# ------------------------------------------------------------------------------
# Key Panaroo outputs used elsewhere in this repository
# ------------------------------------------------------------------------------
# panaroo_results/gene_presence_absence.csv  -> genome_openness_heaps_law.R,
#                                                pangenome_accumulation_curve.R,
#                                                pangenome_presence_absence_heatmap.R,
#                                                pangenome_flower_plot.R
# panaroo_results/core_gene_alignment.aln    -> core_genome_phylogeny_iqtree.sh
# panaroo_results/pan_genome_reference.fa    -> ../07_functional_annotation_and_metabolic_analysis/functional_annotation_eggnog_mapper.sh
