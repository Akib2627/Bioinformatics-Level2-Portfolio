# ==============================================================================
# Script  : pangenome_accumulation_curve.R
# Purpose : Visualize the pan-genome accumulation curve (total unique genes
#           discovered) alongside the core-genome decay curve (genes shared
#           by all genomes) as genomes are added in random order.
# Module  : Module 4 - Pan-Genome Analysis (Class 11)
# Input   : Panaroo gene_presence_absence.csv
# Output  : Pangenome_Open_vs_Closed_Plot.png
# ==============================================================================

library(tidyverse)
library(scales) # for clean plot axis breaks

# ------------------------------------------------------------------------------
# EDIT ME: point these at your own data / desired output location
# ------------------------------------------------------------------------------
GENE_PRESENCE_ABSENCE_CSV <- "data/panaroo_results/gene_presence_absence.csv"
OUTPUT_PLOT               <- "results/Pangenome_Open_vs_Closed_Plot.png"

# 1. Load data and automatically isolate genome tracks
pa_matrix <- read.csv(GENE_PRESENCE_ABSENCE_CSV,
                      check.names = FALSE, stringsAsFactors = FALSE)

metadata_fields <- c("Gene", "Non-unique Gene name", "Annotation")
genome_names <- setdiff(colnames(pa_matrix), metadata_fields)

# 2. Create a clean binary matrix
pa_subset <- pa_matrix[, genome_names, drop = FALSE]
pa_binary <- matrix(ifelse(as.matrix(pa_subset) != "" & !is.na(as.matrix(pa_subset)), 1, 0),
                    nrow = nrow(pa_subset), ncol = ncol(pa_subset))

n_genomes <- ncol(pa_binary)
n_perm <- 500  # 500 permutations for smooth publication-style curves
set.seed(42)

# Matrices to store accumulation curves across permutations
pan_accumulation <- matrix(0, nrow = n_perm, ncol = n_genomes)
core_decay <- matrix(0, nrow = n_perm, ncol = n_genomes)

# 3. Vectorized permutation tracking loop
for (i in 1:n_perm) {
  shuffled_matrix <- pa_binary[, sample(1:n_genomes), drop = FALSE]

  # Cumulative discovery history per gene
  cum_presence <- t(apply(shuffled_matrix, 1, cumsum))

  # Pan-genome grows if a gene has been seen at least once by step J
  pan_accumulation[i, ] <- colSums(cum_presence > 0)

  # Core genome shrinks unless a gene is present in ALL genomes up to step J
  core_decay[i, ] <- colSums(cum_presence == matrix(1:n_genomes, nrow = nrow(cum_presence),
                                                    ncol = n_genomes, byrow = TRUE))
}

# 4. Means and standard deviations for error ribbons
plot_df <- data.frame(
  Genomes = 1:n_genomes,
  Pan_Mean = colMeans(pan_accumulation),
  Pan_SD   = apply(pan_accumulation, 2, sd),
  Core_Mean = colMeans(core_decay),
  Core_SD   = apply(core_decay, 2, sd)
)

# 5. Publication-ready plot
p <- ggplot(plot_df, aes(x = Genomes)) +
  geom_ribbon(aes(ymin = Pan_Mean - Pan_SD, ymax = Pan_Mean + Pan_SD),
              fill = "#3498db", alpha = 0.2) +
  geom_line(aes(y = Pan_Mean, color = "Pan-genome (Total unique genes)"),
            linewidth = 1.2) +
  geom_point(aes(y = Pan_Mean), color = "#2980b9", size = 2, alpha = 0.6) +

  geom_ribbon(aes(ymin = Core_Mean - Core_SD, ymax = Core_Mean + Core_SD),
              fill = "#e74c3c", alpha = 0.2) +
  geom_line(aes(y = Core_Mean, color = "Core genome (Shared genes)"),
            linewidth = 1.2) +
  geom_point(aes(y = Core_Mean), color = "#c0392b", size = 2, alpha = 0.6) +

  scale_color_manual(name = "Genome Fraction",
                     values = c("Pan-genome (Total unique genes)" = "#3498db",
                                "Core genome (Shared genes)" = "#e74c3c")) +
  scale_x_continuous(breaks = pretty_breaks(n = 10)) +
  scale_y_continuous(labels = comma) +
  labs(
    title = "Pangenome Accumulation and Core Decay Trajectory",
    x = "Number of Genomes Sampled",
    y = "Gene Clusters Count"
  ) +
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    legend.position = c(0.75, 0.5),
    legend.background = element_rect(fill = "white", color = "grey80"),
    panel.grid.minor = element_blank()
  )

print(p)

dir.create(dirname(OUTPUT_PLOT), recursive = TRUE, showWarnings = FALSE)
ggsave(OUTPUT_PLOT, plot = p, width = 8, height = 6, dpi = 300)
