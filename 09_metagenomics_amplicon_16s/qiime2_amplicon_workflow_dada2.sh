#!/usr/bin/env bash
# ==============================================================================
# Script      : qiime2_amplicon_workflow_dada2.sh
# Purpose     : Import demultiplexed paired-end 16S rRNA reads into QIIME 2,
#               remove primers, and denoise them into Amplicon Sequence
#               Variants (ASVs) with DADA2.
# Module      : Module 6 - Metagenomics Part 1: Amplicon (16S rRNA),
#               Classes 14-15 (Intro to Metagenomics & QIIME2 / Denoising &
#               ASV Generation)
# Tools       : QIIME 2 (qiime2_env), cutadapt, DADA2
# Input       : a `raw_fastq/` directory of Casava-format demultiplexed
#               paired-end FASTQ files, and metadata.tsv
# ==============================================================================
#
# General QIIME 2 command shape (kept here as a quick reference):
#   qiime <plugin> <action> --i-<input> --p-<parameter> --o-<output>

# ------------------------------------------------------------------------------
# 1. Activate the environment and set up an output directory
# ------------------------------------------------------------------------------
conda activate qiime2_env
mkdir -p qiime2_output

# ------------------------------------------------------------------------------
# 2. Import paired-end reads
# ------------------------------------------------------------------------------
qiime tools import \
  --type 'SampleData[PairedEndSequencesWithQuality]' \
  --input-path raw_fastq \
  --input-format CasavaOneEightSingleLanePerSampleDirFmt \
  --output-path qiime2_output/demux-paired-end.qza

# Confirm the sample IDs QIIME 2 parsed - these MUST match column 1 of metadata.tsv
qiime tools peek qiime2_output/demux-paired-end.qza

# Quality visualization (view at https://view.qiime2.org)
qiime demux summarize \
  --i-data qiime2_output/demux-paired-end.qza \
  --o-visualization qiime2_output/demux-paired-end-summary.qzv

# ------------------------------------------------------------------------------
# 3. Remove V3-V4 primers with cutadapt (341F / 805R)
# ------------------------------------------------------------------------------
qiime cutadapt trim-paired \
  --i-demultiplexed-sequences qiime2_output/demux-paired-end.qza \
  --p-front-f CCTACGGGNGGCWGCAG \
  --p-front-r GACTACHVGGGTATCTAATCC \
  --o-trimmed-sequences qiime2_output/trimmed-seqs.qza \
  --o-stats qiime2_output/cutadapt-stats.qza \
  --p-discard-untrimmed \
  --p-cores 2 \
  --verbose

# Quality visualization after primer trimming
qiime demux summarize \
  --i-data qiime2_output/trimmed-seqs.qza \
  --o-visualization qiime2_output/trimmed-seqs-summary.qzv

# ------------------------------------------------------------------------------
# 4. Quality trimming, denoising, and ASV construction (DADA2)
# ------------------------------------------------------------------------------
# EDIT ME: set --p-trunc-len-f / --p-trunc-len-r from the quality plots in
# trimmed-seqs-summary.qzv (truncate where per-base quality drops off).
qiime dada2 denoise-paired \
  --i-demultiplexed-seqs qiime2_output/trimmed-seqs.qza \
  --p-trunc-len-f 280 \
  --p-trunc-len-r 250 \
  --o-representative-sequences qiime2_output/asv-rep-seqs.qza \
  --o-table qiime2_output/asv-table.qza \
  --o-denoising-stats qiime2_output/denoising-stats.qza \
  --o-base-transition-stats qiime2_output/base-transition-stats.qza \
  --p-n-threads 2

# ------------------------------------------------------------------------------
# 5. Check denoising statistics
# ------------------------------------------------------------------------------
qiime metadata tabulate \
  --m-input-file qiime2_output/denoising-stats.qza \
  --o-visualization qiime2_output/denoising-stats.qzv

qiime metadata tabulate \
  --m-input-file qiime2_output/base-transition-stats.qza \
  --o-visualization qiime2_output/base-transition-stats.qzv

# Unfiltered ASV table summary
qiime feature-table summarize \
  --i-table qiime2_output/asv-table.qza \
  --m-sample-metadata-file metadata.tsv \
  --o-feature-frequencies qiime2_output/asv-table-feature-freqs.qza \
  --o-sample-frequencies qiime2_output/asv-table-sample-freqs.qza \
  --o-visualization qiime2_output/asv-table.qzv

qiime feature-table tabulate-seqs \
  --i-data qiime2_output/asv-rep-seqs.qza \
  --o-visualization qiime2_output/asv-rep-seqs.qzv

# ------------------------------------------------------------------------------
# Optional: OTU clustering (97% identity) instead of/alongside ASVs
# ------------------------------------------------------------------------------
# Class 15 draws the OTU-vs-ASV distinction explicitly. ASVs (above) resolve
# single-nucleotide differences; de novo OTU clustering instead groups reads
# at a fixed similarity threshold. Uncomment to generate OTUs for comparison:
#
# qiime vsearch cluster-features-de-novo \
#   --i-table qiime2_output/asv-table.qza \
#   --i-sequences qiime2_output/asv-rep-seqs.qza \
#   --p-perc-identity 0.97 \
#   --o-clustered-table qiime2_output/otu-table.qza \
#   --o-clustered-sequences qiime2_output/otu-rep-seqs.qza \
#   --p-threads 4
