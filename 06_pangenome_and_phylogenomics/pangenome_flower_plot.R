# ==============================================================================
# Script  : pangenome_flower_plot.R
# Purpose : Draw a "flower plot" summarising each strain's total and
#           strain-unique gene counts around a shared core-genome centre.
# Module  : Module 4 - Pan-Genome Analysis (Class 11)
# Input   : Panaroo gene_presence_absence.csv
# Output  : Pangenome_Flower_Plot.png
# ==============================================================================

# install.packages(c("tidyverse", "ggforce"))
library(tidyverse)
library(ggforce)

# ------------------------------------------------------------------------------
# EDIT ME: point these at your own data / desired output location
# ------------------------------------------------------------------------------
GENE_PRESENCE_ABSENCE_CSV <- "data/panaroo_results/gene_presence_absence.csv"
OUTPUT_PLOT               <- "results/Pangenome_Flower_Plot.png"

# ==========================================
# 1. Load data & calculate pan-genome metrics
# ==========================================
pa_matrix <- read.csv(GENE_PRESENCE_ABSENCE_CSV,
                      check.names = FALSE, stringsAsFactors = FALSE)

metadata_fields <- c("Gene", "Non-unique Gene name", "Annotation")
genome_names <- setdiff(colnames(pa_matrix), metadata_fields)
n_strains <- length(genome_names)

pa_subset <- pa_matrix[, genome_names, drop = FALSE]
pa_binary <- matrix(ifelse(as.matrix(pa_subset) != "" & !is.na(as.matrix(pa_subset)), 1, 0),
                    nrow = nrow(pa_subset), ncol = ncol(pa_subset))
colnames(pa_binary) <- genome_names

core_size <- sum(rowSums(pa_binary) == n_strains)

petal_data <- data.frame(
  strain = genome_names,
  id = 1:n_strains,
  stringsAsFactors = FALSE
) %>%
  rowwise() %>%
  mutate(
    total_genes = sum(pa_binary[, strain] == 1),
    unique_genes = sum(pa_binary[, strain] == 1 & rowSums(pa_binary) == 1)
  ) %>%
  ungroup()

# ==========================================
# 2. Polar-coordinate layout math
# ==========================================
r_center <- 1.4   # central circle radius
petal_a  <- 3.0   # petal ellipse length
petal_b  <- 0.8   # petal ellipse width

# Shrink petal width automatically for larger strain counts
if (n_strains > 5) { petal_b <- 12 / n_strains }

petal_data <- petal_data %>%
  mutate(
    angle_rad = pi/2 - (id - 1) * (2 * pi / n_strains),
    angle_deg = angle_rad * (180 / pi),

    ellipse_x = (r_center + petal_a * 0.82) * cos(angle_rad),
    ellipse_y = (r_center + petal_a * 0.82) * sin(angle_rad),

    text_x    = (r_center + petal_a * 0.95) * cos(angle_rad),
    text_y    = (r_center + petal_a * 0.95) * sin(angle_rad),

    label_x   = (r_center + petal_a * 1.80) * cos(angle_rad),
    label_y   = (r_center + petal_a * 1.80) * sin(angle_rad),

    text_rotation = ifelse(angle_deg < -90 | angle_deg > 90, angle_deg + 180, angle_deg) - 90
  )

petal_colors <- colorRampPalette(c("#3498db", "#2ecc71", "#9b59b6", "#f1c40f"))(n_strains)
petal_data$color <- petal_colors

# ==========================================
# 3. Draw the flower plot
# ==========================================
flower_plot <- ggplot() +
  geom_ellipse(
    data = petal_data,
    aes(x0 = ellipse_x, y0 = ellipse_y, a = petal_a, b = petal_b,
        angle = angle_rad, fill = color),
    alpha = 0.75, color = "white", linewidth = 0.8
  ) +
  geom_circle(aes(x0 = 0, y0 = 0, r = r_center),
              fill = "#e0e0e0", color = "darkgray", linewidth = 1.2) +
  annotate("text", x = 0, y = 0, label = core_size,
           size = 6, fontface = "bold", color = "#2c3e50") +
  geom_text(
    data = petal_data,
    aes(x = text_x, y = text_y,
        label = paste0(total_genes, "\n(", unique_genes, ")")),
    size = 3.5, fontface = "bold", color = "black", lineheight = 0.9
  ) +
  geom_text(
    data = petal_data,
    aes(x = label_x, y = label_y, label = strain, angle = text_rotation),
    size = 4, fontface = "bold"
  ) +
  scale_fill_identity() +
  coord_equal() +
  theme_void() +
  labs(title = "Pangenome Flower Plot",
       subtitle = paste("Total Strain Count:", n_strains)) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5, margin = margin(b = 5)),
    plot.subtitle = element_text(size = 12, hjust = 0.5, color = "grey30")
  )

print(flower_plot)

dir.create(dirname(OUTPUT_PLOT), recursive = TRUE, showWarnings = FALSE)
ggsave(OUTPUT_PLOT, plot = flower_plot, width = 9, height = 9, dpi = 300)
