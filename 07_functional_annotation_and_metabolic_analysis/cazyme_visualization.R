# ==============================================================================
# Script  : cazyme_visualization.R
# Purpose : Combine per-genome dbCAN CAZyme overview tables and visualize
#           class/family distributions as a stacked bar chart, a
#           genome x family abundance heatmap, and a circular chord diagram.
# Module  : Module 8/9 - Functional & Environmental Metagenomics
# Input   : dbCAN "overview.tsv" files, one per genome
# Output  : cazyme_stacked_class_distribution.png,
#           cazyme_multi_family_heatmap.png,
#           cazyme_circular_chord_diagram.png
# ==============================================================================

library(tidyverse)
library(ggplot2)
library(RColorBrewer)
library(circlize)

# ------------------------------------------------------------------------------
# EDIT ME: list the dbCAN overview.tsv files you want to combine, and the
# output directory for the figures.
# ------------------------------------------------------------------------------
OUTPUT_DIR <- "results/"
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

file_paths <- c(
  "data/DBCAN_out/genome_1/overview.tsv",
  "data/DBCAN_out/genome_2/overview.tsv",
  "data/DBCAN_out/genome_3/overview.tsv",
  "data/DBCAN_out/genome_4/overview.tsv",
  "data/DBCAN_out/genome_5/overview.tsv"
)

# ==========================================
# 1. Load, filter and merge every genome's overview table
# ==========================================
processed_list <- list()

for (i in 1:length(file_paths)) {
  raw_data <- read_tsv(file_paths[i], show_col_types = FALSE)
  valid_rows <- raw_data[raw_data$`Recommend Results` != "-", ]

  if (nrow(valid_rows) > 0) {
    # Extract the genome name from its parent folder
    path_segments <- str_split(file_paths[i], "/")[[1]]
    detected_genome <- path_segments[length(path_segments) - 1]

    families_vector <- str_extract(valid_rows$`Recommend Results`, "^[A-Za-z0-9]+")
    classes_vector <- str_extract(families_vector, "^[A-Za-z]+")

    temp_df <- data.frame(
      Genome = detected_genome,
      Family = families_vector,
      Class = classes_vector,
      stringsAsFactors = FALSE
    )

    processed_list[[i]] <- temp_df
  }
}

master_cazyme_data <- do.call(rbind, processed_list)

# ==========================================
# 2. Tally counts by class and by family
# ==========================================
class_counts_table <- table(master_cazyme_data$Class, master_cazyme_data$Genome)
class_summary <- as.data.frame(class_counts_table)
colnames(class_summary) <- c("Class", "Genome", "Count")

family_counts_table <- table(master_cazyme_data$Family, master_cazyme_data$Genome)
family_summary <- as.data.frame(family_counts_table)
colnames(family_summary) <- c("Family", "Genome", "Count")

# ==========================================
# 3. Stacked bar plot: CAZyme class distribution
# ==========================================
stacked_barplot <- ggplot(data = class_summary, aes(x = Class, y = Count, fill = Genome)) +
  geom_bar(stat = "identity", color = "black", width = 0.6, position = "stack") +
  scale_fill_brewer(palette = "Set2") +
  labs(
    title = "Comparative CAZyme Class Distribution Profiles",
    x = "CAZyme Functional Class",
    y = "Total Gene Count",
    fill = "Organism Strain"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.05))

print(stacked_barplot)
ggsave(stacked_barplot, file = paste0(OUTPUT_DIR, "cazyme_stacked_class_distribution.png"),
       width = 8, height = 6, dpi = 600)

# ==========================================
# 4. Heatmap: CAZyme family abundance per genome
# ==========================================
multi_heatmap <- ggplot(data = family_summary, aes(x = Genome, y = Family, fill = Count)) +
  geom_tile(color = "white", lwd = 0.4) +
  scale_fill_gradient(low = "#f7fcf0", high = "#084594") +
  labs(
    title = "Comparative CAZyme Family Abundance Matrix",
    x = "Analyzed Genomes",
    y = "CAZyme Family",
    fill = "Hits"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        plot.title = element_text(hjust = 0.05))

print(multi_heatmap)
ggsave(multi_heatmap, file = paste0(OUTPUT_DIR, "cazyme_multi_family_heatmap.png"),
       width = 8, height = 12, dpi = 600)

# ==========================================
# 5. Circular chord diagram: genome -> CAZyme class contributions
# ==========================================
chord_data <- class_summary %>%
  filter(Count > 0) %>%
  select(Genome, Class, Count)

all_elements <- unique(c(as.character(chord_data$Genome), as.character(chord_data$Class)))
grid_colors <- setNames(
  c(
    brewer.pal(length(unique(chord_data$Genome)), "Set2"),
    brewer.pal(length(unique(chord_data$Class)), "Dark2")
  ),
  all_elements
)

circos.clear()
circos.par(
  gap.after = c(rep(2, length(unique(chord_data$Genome)) - 1), 10,
                rep(2, length(unique(chord_data$Class)) - 1), 10),
  start.degree = 90
)

chordDiagram(
  x = chord_data,
  grid.col = grid_colors,
  transparency = 0.3,
  directional = 1,
  direction.type = c("diffHeight", "arrows"),
  link.arr.type = "big.arrow",
  annotationTrack = "grid",
  preAllocateTracks = list(track.height = 0.1)
)

circos.track(track.index = 1, panel.fun = function(x, y) {
  circos.text(
    CELL_META$xcenter,
    CELL_META$ylim[1],
    CELL_META$sector.index,
    facing = "clockwise",
    niceFacing = TRUE,
    adj = c(0, 0.5),
    cex = 0.9,
    font = 2
  )
}, bg.border = NA)

title("CAZyme Class Contribution Profile Network", cex.main = 1.5, line = -1)
circos.clear()

dev.copy(
  device = png,
  filename = paste0(OUTPUT_DIR, "cazyme_circular_chord_diagram.png"),
  width = 3000, height = 3000, res = 400
)
dev.off()

print("Circular Chord Diagram saved successfully!")
