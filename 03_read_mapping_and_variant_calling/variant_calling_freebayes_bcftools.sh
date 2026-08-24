#!/usr/bin/env bash
# ==============================================================================
# Script      : variant_calling_freebayes_bcftools.sh
# Purpose     : Call SNPs/indels from a sorted BAM alignment with FreeBayes,
#               then filter, annotate and summarise the resulting VCF with
#               bcftools.
# Module      : Module 3 - Reference-Based Mapping & Variant Calling (Class 08)
# Tools       : FreeBayes, bcftools
# Input       : reference.fasta, aligned_reads_sorted.bam
#               (produced by read_mapping_bwa_samtools.sh)
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. Variant calling with FreeBayes
# ------------------------------------------------------------------------------
conda create -n freebayes_env python=3.9 -y
conda activate freebayes_env
conda install -c bioconda freebayes

freebayes -f reference.fasta aligned_reads_sorted.bam > variants.vcf

conda deactivate

# ------------------------------------------------------------------------------
# 2. Downstream processing with bcftools
# ------------------------------------------------------------------------------
conda create -n bcftools_env
conda activate bcftools_env
conda install -c bioconda bcftools
bcftools --version

# Compress and index the VCF
bgzip variants.vcf
bcftools index variants.vcf.gz

# Keep only high-confidence variants (Phred quality > 30)
bcftools filter -i 'QUAL>30' variants.vcf.gz -o high_quality.vcf

# Annotate variants against a known-variant database (e.g. dbSNP)
bcftools annotate -a dbsnp.vcf.gz -c ID variants.vcf.gz -o annotated_output.vcf

# Extract specific fields for downstream analysis
bcftools query -f '%CHROM\t%POS\n' variants.vcf.gz > positions.txt
bcftools query -f '%POS,%ID,%REF,%ALT\n' variants.vcf.gz > variants_summary.csv

# Summary statistics (Ts/Tv ratio, counts by type, etc.)
bcftools stats variants.vcf.gz > stats.txt

conda deactivate
