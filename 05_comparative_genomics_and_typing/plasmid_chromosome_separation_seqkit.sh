#!/usr/bin/env bash
# ==============================================================================
# Script      : plasmid_chromosome_separation_seqkit.sh
# Purpose     : Split a hybrid-assembled genome into its chromosome and
#               plasmid sequences, then rebuild a single clean, properly
#               headered FASTA file ready for annotation/submission.
# Module      : Module 4 - Basic Genome Analysis (Mobile Genetic Elements)
# Tools       : awk, seqkit
# Input       : contig_report.txt (from your assembler/typing tool),
#               a raw multi-contig FASTA, and a separate plasmid FASTA
# ==============================================================================

conda create -n seqkit_env -y
conda activate seqkit_env
conda install -c bioconda -c conda-forge seqkit -y

# 1. Pull out the sequence IDs flagged as "chromosome" in the contig report
awk '$2 == "chromosome" {print $5}' contig_report.txt > chromosome_id.txt

# 2. Extract just the chromosomal sequence(s) from the raw multi-contig FASTA
seqkit grep -f chromosome_id.txt raw_assembly.fna > chromosome_only.fna

# 3. Rewrite the chromosome under a single clean, NCBI-style header
awk 'BEGIN {print ">chromosome_1 Example organism strain X, complete genome"; ORS=""} !/^>/' \
  chromosome_only.fna > complete_genome.fna

# 4. Rewrite the plasmid sequence under its own descriptive header
awk 'BEGIN {print ">plasmid_1 Example organism strain X, plasmid 1"; ORS=""} !/^>/' \
  plasmid_raw.fasta > plasmid_1.fna

# 5. Merge the chromosome and plasmid(s) back into one submission-ready FASTA
awk '1; END {print ""}' complete_genome.fna plasmid_1.fna > final_genome_assembly.fna

conda deactivate
