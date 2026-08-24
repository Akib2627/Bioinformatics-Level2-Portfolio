# ==============================================================================
# Script  : pangenome_presence_absence_heatmap.R
# Purpose : Draw a core/shell/cloud gene presence-absence heatmap, ordered by
#           a core-genome phylogeny dendrogram and annotated with per-strain
#           clinical/geographic metadata.
# Module  : Module 4 - Pan-Genome Analysis (Class 11)
# Input   : Panaroo gene_presence_absence.csv, a core-genome tree (.nwk)
# Output  : Pangenome_heatmap_Plot.png
# ==============================================================================

# if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install(c("ComplexHeatmap", "ggtree"))
# install.packages(c("tidyverse", "ape", "dendextend", "phytools"))

library(ComplexHeatmap)
library(ggtree)
library(tidyverse)
library(ape)
library(dendextend)
library(phytools)

# ------------------------------------------------------------------------------
# EDIT ME: point these at your own data / desired output location
# ------------------------------------------------------------------------------
GENE_PRESENCE_ABSENCE_CSV <- "data/panaroo_results/gene_presence_absence.csv"
CORE_TREE_NWK             <- "data/phylogeny_output/core_genome_tree.treefile"
OUTPUT_PLOT               <- "results/Pangenome_heatmap_Plot.png"

# Metadata: replace with your own strain-level clinical/geographic tags,
# keyed by the same genome names used in the presence/absence matrix.
STRAIN_METADATA <- data.frame(
  Region         = c("Region_A", "Region_B", "Region_C", "Region_D", "Region_E"),
  Clinical_Niche = c("Sputum",   "Urine",    "Urine",    "Sputum",   "Urine")
)

# ==========================================
# 1. Load data & compute the binary matrix
# ==========================================
pa_matrix <- read.csv(GENE_PRESENCE_ABSENCE_CSV,
                      check.names = FALSE, stringsAsFactors = FALSE)

metadata_fields <- c("Gene", "Non-unique Gene name", "Annotation")
genome_names <- setdiff(colnames(pa_matrix), metadata_fields)
n_genomes <- length(genome_names)

pa_subset <- pa_matrix[, genome_names, drop = FALSE]
pa_binary <- matrix(ifelse(as.matrix(pa_subset) != "" & !is.na(as.matrix(pa_subset)), 1, 0),
                    nrow = nrow(pa_subset), ncol = ncol(pa_subset))
rownames(pa_binary) <- pa_matrix$Gene
colnames(pa_binary) <- genome_names

# ==========================================
# 2. Percentage-based core / shell / cloud partitions
# ==========================================
gene_frequencies <- rowSums(pa_binary)

pa_blocks <- data.frame(
  Gene = rownames(pa_binary),
  Freq = gene_frequencies,
  stringsAsFactors = FALSE
) %>%
  mutate(
    class = case_when(
      # Core genes: present in almost all genomes (>= 99%)
      Freq >= (0.99 * n_genomes) ~ "core genes",
      TRUE ~ case_when(
        # Small-dataset rule: hardcode absolute cutoffs below 15 genomes
        n_genomes < 15 & Freq >= 3 ~ "shell genes",
        n_genomes < 15             ~ "cloud genes",
        # Standard rule for larger datasets
        n_genomes >= 15 & Freq >= (0.15 * n_genomes) ~ "shell genes",
        TRUE                                         ~ "cloud genes"
      )
    )
  )

counts <- table(pa_blocks$class)
core_cnt  <- ifelse("core genes" %in% names(counts), counts["core genes"], 0)
shell_cnt <- ifelse("shell genes" %in% names(counts), counts["shell genes"], 0)
cloud_cnt <- ifelse("cloud genes" %in% names(counts), counts["cloud genes"], 0)

sorted_genes <- pa_blocks %>%
  arrange(factor(class, levels = c("core genes", "shell genes", "cloud genes")), desc(Freq)) %>%
  pull(Gene)

heatmap_matrix <- t(pa_binary[sorted_genes, ])

column_split_vector <- pa_blocks$class[match(sorted_genes, pa_blocks$Gene)]
column_split_vector <- factor(column_split_vector, levels = c("core genes", "shell genes", "cloud genes"))

# ==========================================
# 3. Top-axis genome-length scale (approximate)
# ==========================================
avg_gene_len_bp <- 1000
total_columns <- ncol(heatmap_matrix)

axis_indices <- round(seq(1, total_columns, length.out = 5))
axis_labels <- paste0(round((axis_indices * avg_gene_len_bp) / 1000, 2), "kb")
axis_labels[1] <- "0bp"

top_axis_ann <- HeatmapAnnotation(
  axis_label = anno_empty(border = FALSE, height = unit(0.8, "cm")),
  annotation_name_side = "left"
)

# ==========================================
# 4. Order rows by the core-genome phylogeny & attach metadata
# ==========================================
my_tree <- read.tree(CORE_TREE_NWK)
my_tree <- multi2di(my_tree)
my_dendrogram <- as.dendrogram(ape::chronos(my_tree))

heatmap_matrix <- heatmap_matrix[labels(my_dendrogram), , drop = FALSE]

metadata_df <- STRAIN_METADATA
rownames(metadata_df) <- labels(my_dendrogram)

metadata_colors <- list(
  Region  = c("Region_A" = "#534AB7", "Region_B" = "#5DCAA5", "Region_C" = "#EF9F27",
              "Region_D" = "#93FFE8", "Region_E" = "#8A9A5B"),
  Clinical_Niche = c("Urine" = "#E24B4A", "Sputum" = "#46b8da")
)

left_sidebar_ann <- rowAnnotation(
  df = metadata_df,
  col = metadata_colors,
  show_annotation_name = TRUE,
  annotation_name_side = "bottom",
  annotation_name_gp = gpar(fontface = "bold", fontsize = 10, rot = 90)
)

# ==========================================
# 5. Build the heatmap
# ==========================================
matrix_colors <- c("0" = "#ffffff", "1" = "#3b5998")
row_height_val <- ifelse(n_genomes > 20, unit(0.4, "cm"), unit(1.2, "cm"))

existing_slices <- levels(droplevels(column_split_vector))
all_possible_titles <- c(
  "core genes"  = paste0("core genes\nn=", core_cnt),
  "shell genes" = paste0("shell genes\nn=", shell_cnt),
  "cloud genes" = paste0("cloud genes\nn=", cloud_cnt)
)
dynamic_column_titles <- all_possible_titles[existing_slices]

final_pangenome_map <- Heatmap(
  heatmap_matrix,
  name = "Gene Presence",
  col = matrix_colors,
  rect_gp = gpar(col = NA),

  cluster_rows = my_dendrogram,
  row_dend_width = unit(3, "cm"),
  show_row_names = TRUE,
  row_names_side = "left",
  row_names_gp = gpar(fontface = "bold", fontsize = 11),

  cluster_columns = FALSE,
  column_split = column_split_vector,
  column_title_side = "bottom",
  column_title_gp = gpar(fontface = "plain", fontsize = 11),
  column_title = dynamic_column_titles,
  show_column_names = FALSE,

  left_annotation = left_sidebar_ann,
  top_annotation = top_axis_ann,

  width = unit(15, "cm"),
  height = row_height_val * n_genomes
)

print(final_pangenome_map)

# ==========================================
# 6. Save the figure
# ==========================================
dir.create(dirname(OUTPUT_PLOT), recursive = TRUE, showWarnings = FALSE)
png(OUTPUT_PLOT, width = 12, height = 7, units = "in", res = 300)
draw(
  final_pangenome_map,
  heatmap_legend_side = "bottom",
  annotation_legend_side = "bottom",
  merge_legends = TRUE,
  padding = unit(c(1.5, 1.5, 1.5, 1.5), "cm")
)
dev.off()
