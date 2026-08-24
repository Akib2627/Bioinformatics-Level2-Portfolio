# ==============================================================================
# Script  : virulence_factor_heatmap.R
# Purpose : Visualize virulence gene presence/absence per strain as a
#           ComplexHeatmap, split and colour-annotated by virulence
#           mechanism class (adherence, toxin, iron uptake, etc.).
# Module  : Module 4 - Basic Genome Analysis (Virulence gene detection)
# Input   : an Excel export from VFanalyzer/VFDB with columns
#           VFclass, "Related genes", Strain (see
#           ../05_comparative_genomics_and_typing/virulence_factor_identification.md)
# Output  : virulence_factor_heatmap.png
# ==============================================================================

# if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install("ComplexHeatmap")
# install.packages("readxl")

library(readxl)
library(dplyr)
library(tidyr)
library(ComplexHeatmap)
library(circlize)

# ------------------------------------------------------------------------------
# EDIT ME: point these at your own data / desired output location
# ------------------------------------------------------------------------------
INPUT_EXCEL <- "data/virulence_factor_results.xlsx"
OUTPUT_PLOT <- "results/virulence_factor_heatmap.png"

# ==============================================================================
# 1. Load & reshape the data into a strain-presence matrix
# ==============================================================================
df <- read_excel(INPUT_EXCEL)

df_wide <- df %>%
  mutate(Presence = 1) %>%
  pivot_wider(
    id_cols     = c(VFclass, `Related genes`),
    names_from  = Strain,
    values_from = Presence,
    values_fill = 0,
    values_fn   = max  # resolve duplicate rows by keeping maximum presence
  ) %>%
  rename(
    VF_Class = VFclass,
    VRGs     = `Related genes`
  )

print(df_wide)

# ==============================================================================
# 2. Build the binary presence/absence matrix
# ==============================================================================
mat <- as.matrix(df_wide[, 3:ncol(df_wide)])
rownames(mat) <- df_wide$VRGs

mechanisms   <- df_wide$VF_Class
unique_mechs <- unique(mechanisms)
print(unique_mechs)

# Colour palette mapped to virulence-factor mechanism classes
# (edit these names/colours to match the classes present in your own data)
mech_colors <- c(
  "Adherence"          = "#E41A1C",
  "Efflux pump"        = "#377EB8",
  "Nutritional factor" = "#4DAF4A",
  "Immune evasion"     = "#984EA3",
  "Iron uptake"        = "#FF7F00",
  "Regulation"         = "#FFFF33",
  "Secretion system"   = "#b0c3d8",
  "Toxin"              = "#dcac83"
)

# ==============================================================================
# 3. Build the heatmap
# ==============================================================================
ht <- Heatmap(
  mat,
  name = "Presence",
  show_heatmap_legend = FALSE,
  col = c("0" = "white", "1" = "black"),
  rect_gp = gpar(col = "grey80", lwd = 0.5),

  row_split = mechanisms,
  cluster_row_slices = FALSE,   # keep the native order from the input file

  column_title   = "Bacterial Strains",
  column_names_gp = gpar(fontsize = 8),
  row_names_side = "right",
  row_title_rot  = 0,
  row_title_gp   = gpar(fontsize = 10, fontface = "bold"),

  cluster_columns   = TRUE,
  show_column_dend  = TRUE,

  # Colour each present cell by its virulence mechanism class
  cell_fun = function(j, i, x, y, width, height, fill) {
    if (mat[i, j] == 1) {
      grid.rect(
        x = x, y = y, width = width, height = height,
        gp = gpar(fill = mech_colors[mechanisms[i]], col = "grey80")
      )
    }
  }
)

print(ht)

# ==============================================================================
# 4. Save the figure
# ==============================================================================
dir.create(dirname(OUTPUT_PLOT), recursive = TRUE, showWarnings = FALSE)
png(OUTPUT_PLOT, width = 2300, height = 4800, res = 300)
draw(ht, padding = unit(c(2, 45, 2, 2), "mm"))
dev.off()
