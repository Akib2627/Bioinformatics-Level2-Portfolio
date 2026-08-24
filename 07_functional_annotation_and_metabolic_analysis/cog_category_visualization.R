# ==============================================================================
# Script  : cog_category_visualization.R
# Purpose : Visualize the distribution of COG (Clusters of Orthologous
#           Groups) functional categories as a hierarchical two-ring donut
#           chart (broad class -> individual COG letter).
# Module  : Module 8 - Functional Annotation & Pathway Analysis (Class 22)
# Input   : eggNOG-mapper *.emapper.annotations file
# Output  : Figure_A_COG_categories.pdf
# ==============================================================================

# if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install(c("GO.db", "KEGGREST"))
# install.packages(c("tidyverse", "ggnewscale", "RColorBrewer"))

library(tidyverse)
library(GO.db)
library(KEGGREST)
library(RColorBrewer)
library(ggnewscale)

# ------------------------------------------------------------------------------
# EDIT ME: point these at your own data / desired output location
# ------------------------------------------------------------------------------
INPUT_ANNOTATIONS <- "data/eggnog_pangenome.emapper.annotations"
OUTPUT_DIR        <- "results/"

if (!dir.exists(OUTPUT_DIR)) dir.create(OUTPUT_DIR, recursive = TRUE)
options(timeout = 1800)

eggnog_cols <- c(
  "query", "seed_ortholog", "evalue", "score", "eggNOG_OGs", "max_annot_lvl",
  "COG_category", "Description", "Preferred_name", "GOs", "EC", "KEGG_ko",
  "KEGG_Pathway", "KEGG_Module", "KEGG_Reaction", "KEGG_rclass", "BRITE",
  "KEGG_TC", "CAZy", "BiGG_Reaction", "PFAMs"
)
egg_data <- read_delim(INPUT_ANNOTATIONS, delim = "\t", comment = "#",
                        col_names = eggnog_cols, show_col_types = FALSE)

cat("Processing Figure A: COG categories...\n")

cog_ref <- tibble(
  Letter = c("J","A","K","L","B", "D","Y","V","T","M","N","Z","W","U","O", "C","G","E","F","H","I","P","Q", "R","S"),
  Name = c("Translation, ribosomal structure and biogenesis","RNA processing and modification","Transcription","Replication, recombination and repair","Chromatin structure and dynamics",
           "Cell cycle control, cell division, chromosome partitioning","Nuclear structure","Defense mechanisms","Signal transduction mechanisms","Cell wall/membrane/envelope biogenesis","Cell motility","Cytoskeleton","Extracellular structures","Intracellular trafficking, secretion, and vesicular transport","Posttranslational modification, protein turnover, chaperones",
           "Energy production and conversion","Carbohydrate transport and metabolism","Amino acid transport and metabolism","Nucleotide transport and metabolism","Coenzyme transport and metabolism","Lipid transport and metabolism","Inorganic ion transport and metabolism","Secondary metabolites biosynthesis, transport and catabolism",
           "General function prediction only","Function unknown"),
  Class = c(rep("INFORMATION STORAGE AND PROCESSING", 5), rep("CELLULAR PROCESSES AND SIGNALING", 9), rep("METABOLISM", 9), rep("POORLY CHARACTERIZED", 2))
)

# ==============================================================================
# Data preparation & hierarchy setup
# ==============================================================================
cog_counts <- egg_data %>%
  filter(!is.na(COG_category)) %>%
  separate_rows(COG_category, sep = "") %>%
  filter(COG_category %in% cog_ref$Letter) %>%
  group_by(COG_category) %>%
  summarise(Count = n(), .groups = "drop") %>%
  inner_join(cog_ref, by = c("COG_category" = "Letter"))

# Inner ring: broad functional classes
inner_ring <- cog_counts %>%
  group_by(Class) %>%
  summarise(Class_Count = sum(Count), .groups = "drop") %>%
  mutate(
    Percentage = (Class_Count / sum(Class_Count)) * 100,
    ymax = cumsum(Percentage),
    ymin = lag(ymax, default = 0),
    label_pos = (ymin + ymax) / 2,
    Label = paste0(Class, "\n", round(Percentage, 1), "%")
  )

# Outer ring: individual COG letters, nested inside their parent class
outer_ring <- cog_counts %>%
  arrange(Class, COG_category) %>%
  mutate(
    Percentage = (Count / sum(Count)) * 100,
    ymax = cumsum(Percentage),
    ymin = lag(ymax, default = 0),
    label_pos = (ymin + ymax) / 2,
    Legend_Label = paste0("[", COG_category, "] ", Name, " (", round(Percentage, 1), "%)")
  )

# ==============================================================================
# Colour palettes
# ==============================================================================
palette_pool <- c(brewer.pal(12, "Set3"), brewer.pal(8, "Pastel2"), brewer.pal(9, "Pastel1"))
outer_colors <- colorRampPalette(palette_pool)(nrow(outer_ring))
names(outer_colors) <- outer_ring$Legend_Label

inner_colors <- c(
  "INFORMATION STORAGE AND PROCESSING" = "#4E79A7",
  "CELLULAR PROCESSES AND SIGNALING"   = "#59A14F",
  "METABOLISM"                         = "#F28E2B",
  "POORLY CHARACTERIZED"               = "#BAB0AC"
)

# ==============================================================================
# Build the two-ring donut chart with separate legends
# ==============================================================================
hierarchical_multi_legend_plot <- ggplot() +
  geom_rect(data = outer_ring, aes(xmin = 3.2, xmax = 4.2, ymin = ymin, ymax = ymax, fill = Legend_Label),
            color = "white", size = 0.2) +
  scale_fill_manual(values = outer_colors, name = "Individual COG Functional Categories") +

  new_scale_fill() +

  geom_rect(data = inner_ring, aes(xmin = 2.0, xmax = 3.0, ymin = ymin, ymax = ymax, fill = Class),
            color = "white", size = 0.4) +
  scale_fill_manual(values = inner_colors, name = "Broad Biological Classes") +

  geom_text(data = outer_ring %>% filter(Percentage > 1.0),
            aes(x = 3.7, y = label_pos, label = COG_category),
            size = 3, fontface = "bold", color = "black") +

  coord_polar(theta = "y") +
  xlim(c(0, 4.5)) +
  theme_void(base_size = 11) +
  theme(
    text = element_text(family = "sans"),
    legend.title = element_text(face = "bold", size = 9),
    legend.text = element_text(size = 8),
    legend.key.size = unit(0.35, "cm"),
    legend.spacing.y = unit(0.1, "cm"),
    legend.box = "horizontal",
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 10)),
    plot.margin = margin(10, 10, 10, 10)
  ) +
  labs(title = "Hierarchical COG Functional Classification Distribution") +
  guides(
    `Individual COG Functional Categories` = guide_legend(ncol = 2, order = 1, byrow = FALSE),
    `Broad Biological Classes`             = guide_legend(ncol = 1, order = 2)
  )

print(hierarchical_multi_legend_plot)

ggsave(
  filename = paste0(OUTPUT_DIR, "Figure_A_COG_categories.pdf"),
  plot = hierarchical_multi_legend_plot,
  width = 15, height = 9, dpi = 600
)
