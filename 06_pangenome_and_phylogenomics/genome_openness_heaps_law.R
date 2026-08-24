# ==============================================================================
# Script  : genome_openness_heaps_law.R
# Purpose : Estimate whether the pan-genome is "open" or "closed" by fitting
#           Heap's Law (gene-discovery rate) via random genome-addition
#           permutations of the Panaroo gene presence/absence matrix.
# Module  : Module 4 - Pan-Genome Analysis (Class 11)
# Input   : Panaroo gene_presence_absence.csv
# ==============================================================================

# install.packages(c("micropan", "minpack.lm"))
library(tidyverse)
library(micropan)

# ------------------------------------------------------------------------------
# EDIT ME: point this at your own Panaroo output
# ------------------------------------------------------------------------------
GENE_PRESENCE_ABSENCE_CSV <- "data/panaroo_results/gene_presence_absence.csv"

# 1. Load data without forcing row names immediately
pa_matrix <- read.csv(GENE_PRESENCE_ABSENCE_CSV,
                      check.names = FALSE, stringsAsFactors = FALSE)

# 2. Match the standard Panaroo metadata columns to isolate genome tracks
metadata_fields <- c("Gene", "Non-unique Gene name", "Annotation")
genome_names <- setdiff(colnames(pa_matrix), metadata_fields)

cat("=== Dataset Verification ===\n")
cat("Detected Genomes:", length(genome_names), "\n")
cat("Genome Names Identified:\n")
print(genome_names)

# 3. Create a strict binary presence/absence matrix
pa_subset <- pa_matrix[, genome_names, drop = FALSE]
pa_binary <- matrix(ifelse(as.matrix(pa_subset) != "" & !is.na(as.matrix(pa_subset)), 1, 0),
                    nrow = nrow(pa_subset), ncol = ncol(pa_subset))
rownames(pa_binary) <- pa_matrix$Gene
colnames(pa_binary) <- genome_names

n_genomes <- ncol(pa_binary)
n_perm <- 500
set.seed(42)

# High-performance matrix sampling tracking array
new_genes_matrix <- matrix(0, nrow = n_perm, ncol = n_genomes - 1)

for (i in 1:n_perm) {
  # Shuffle column indices efficiently
  shuffled_matrix <- pa_binary[, sample(1:n_genomes), drop = FALSE]

  # Compute the genome-addition step at which each gene first appears
  first_discovery_step <- max.col(shuffled_matrix == 1, ties.method = "first")

  # Filter out genes completely absent across all samples
  total_gene_presence <- rowSums(shuffled_matrix)
  valid_discoveries <- first_discovery_step[total_gene_presence > 0]

  # Tabulate counts per step and calculate step-by-step diffs
  step_counts <- tabulate(valid_discoveries, nbins = n_genomes)
  new_genes_matrix[i, ] <- step_counts[2:n_genomes]
}

# 4. Format data for fitting Heap's Law
heaps_df <- data.frame(
  N = 2:n_genomes,
  new_genes = colMeans(new_genes_matrix)
) %>% filter(new_genes > 0)

# 5. Linear regression fit of log(new genes) ~ log(N)
heaps_fit <- lm(log(new_genes) ~ log(N), data = heaps_df)

alpha <- -as.numeric(coef(heaps_fit)["log(N)"])
kappa <- as.numeric(exp(coef(heaps_fit)["(Intercept)"]))
r_sq  <- summary(heaps_fit)$r.squared

cat("\n=== Final Heaps' Law Metrics ===\n")
cat(sprintf("Alpha (a) = %.4f\n", alpha))
cat(sprintf("Kappa (k) = %.2f\n", kappa))
cat(sprintf("R2        = %.4f\n", r_sq))
cat("Pangenome State:", ifelse(alpha <= 1.0, "OPEN\n", "CLOSED\n"))

# Interpretation: alpha <= 1.0 indicates an OPEN pan-genome (new genes keep
# being discovered as genomes are added); alpha > 1.0 indicates a CLOSED
# pan-genome (gene discovery saturates).
