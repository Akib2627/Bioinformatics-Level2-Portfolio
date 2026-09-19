#!/usr/bin/env bash
# ==============================================================================
# Script      : asv_table_filtering_and_export.sh
# Purpose     : Filter low-frequency ASVs out of the feature table, then
#               export the table and representative sequences to formats R
#               can read (TSV + FASTA) for downstream phyloseq analysis.
# Module      : Module 6 - Metagenomics Part 1: Amplicon (16S rRNA), Class 15
# Tools       : QIIME 2 (qiime2_env), biom-format
# Input       : qiime2_output/asv-table.qza, qiime2_output/asv-rep-seqs.qza
#               (from qiime2_amplicon_workflow_dada2.sh)
# ==============================================================================

conda activate qiime2_env

# ------------------------------------------------------------------------------
# 1. Filter the ASV table (drop ASVs with fewer than 10 total reads)
# ------------------------------------------------------------------------------
qiime feature-table filter-features \
  --i-table qiime2_output/asv-table.qza \
  --p-min-frequency 10 \
  --o-filtered-table qiime2_output/asv-table-filtered.qza

# ------------------------------------------------------------------------------
# 2. Filter the representative sequences to match the filtered table
# ------------------------------------------------------------------------------
qiime feature-table filter-seqs \
  --i-data qiime2_output/asv-rep-seqs.qza \
  --i-table qiime2_output/asv-table-filtered.qza \
  --o-filtered-data qiime2_output/asv-rep-seqs-filtered.qza

# ------------------------------------------------------------------------------
# 3. Summarize the filtered table
# ------------------------------------------------------------------------------
qiime feature-table summarize \
  --i-table qiime2_output/asv-table-filtered.qza \
  --m-sample-metadata-file metadata.tsv \
  --o-feature-frequencies qiime2_output/asv-filtered-feature-freqs.qza \
  --o-sample-frequencies qiime2_output/asv-filtered-sample-freqs.qza \
  --o-visualization qiime2_output/asv-table-filtered-summ.qzv

# View the filtered ASV sequences
qiime feature-table tabulate-seqs \
  --i-data qiime2_output/asv-rep-seqs-filtered.qza \
  --o-visualization qiime2_output/asv-rep-seqs-summ.qzv

# ------------------------------------------------------------------------------
# 4. Export the filtered ASV table (creates feature-table.biom)
# ------------------------------------------------------------------------------
qiime tools export \
  --input-path qiime2_output/asv-table-filtered.qza \
  --output-path qiime2_output/exported-table

# ------------------------------------------------------------------------------
# 5. Export the filtered ASV sequences (creates dna-sequences.fasta)
# ------------------------------------------------------------------------------
qiime tools export \
  --input-path qiime2_output/asv-rep-seqs-filtered.qza \
  --output-path qiime2_output/exported-seqs

# ------------------------------------------------------------------------------
# 6. Convert the BIOM table to a TSV text file that R can read
# ------------------------------------------------------------------------------
biom convert \
  -i qiime2_output/exported-table/feature-table.biom \
  -o qiime2_output/exported-table/feature-table.tsv \
  --to-tsv

# ------------------------------------------------------------------------------
# 7. Sanity check - these two counts must match
# ------------------------------------------------------------------------------
# Number of ASV sequences
grep -c ">" qiime2_output/exported-seqs/dna-sequences.fasta

# Number of ASVs in the table (skip the 2 header lines)
tail -n +3 qiime2_output/exported-table/feature-table.tsv | grep -c ""

# ------------------------------------------------------------------------------
# Files consumed downstream in R:
#   qiime2_output/exported-table/feature-table.tsv   -> ASV table
#   qiime2_output/exported-seqs/dna-sequences.fasta  -> ASV sequences
#   metadata.tsv                                      -> sample information
# See: phyloseq_taxonomy_tree_and_barplots.R
# ------------------------------------------------------------------------------
