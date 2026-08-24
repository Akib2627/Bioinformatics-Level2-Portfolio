# ==============================================================================
# Script  : amr_alluvial_plot.R
# Purpose : Visualize how AMR genes flow from Strain -> Resistance Mechanism
#           -> Resistance Gene (ARO term) as a three-axis alluvial diagram.
# Module  : Module 9 - Applied Microbiome Analysis (Resistome / AMR
#           Surveillance)
# Input   : an Excel export of abricate/RGI results with, at minimum,
#           Strain, Resistance_Mechanism, and ARO_Term columns
# Output  : AMR_alluvial_plot.png
# ==============================================================================

# install.packages(c("ggalluvial", "tidyverse", "ggplot2", "readxl"))
library(ggalluvial)
library(tidyverse)
library(ggplot2)
library(readxl)

# ------------------------------------------------------------------------------
# EDIT ME: point these at your own data / desired output location
# ------------------------------------------------------------------------------
INPUT_EXCEL <- "data/AMR_results.xlsx"
OUTPUT_PLOT <- "results/AMR_alluvial_plot.png"

# Load the exported AMR results table
data_amr <- read_excel(INPUT_EXCEL)

# Keep only the Strain, Resistance_Mechanism and ARO_Term columns
# (adjust the column indices/names to match your own export)
data_amr <- data_amr[c(1, 3, 7)]

# Aggregate and count occurrences
df_plot <- data_amr %>%
  group_by(Strain, Resistance_Mechanism, ARO_Term) %>%
  tally(name = "Freq")

# Build the alluvial plot
amr_plot <- ggplot(data = df_plot,
       aes(y = Freq,
           axis1 = Strain,
           axis2 = Resistance_Mechanism,
           axis3 = ARO_Term)) +
  geom_alluvium(aes(fill = Resistance_Mechanism), width = 1/4, alpha = 0.6, knot.pos = 0.4) +

  geom_stratum(aes(fill = ifelse(after_stat(x) == 2, as.character(after_stat(stratum)), NA),
                   width = ifelse(after_stat(x) == 2, 1/8, 1/4)),
               color = "black", linewidth = 0.6) +

  geom_text(stat = "stratum",
            aes(label = ifelse(after_stat(x) == 2, "", as.character(after_stat(stratum)))),
            size = 3, fontface = "bold") +

  scale_x_discrete(limits = c("Strain", "Resistance Mechanism", "ARO Term (Gene)"),
                   expand = c(0.1, 0.1)) +

  scale_fill_manual(values = c("antibiotic efflux" = "#4ea8de",
                               "antibiotic inactivation" = "#ff70a6",
                               "antibiotic target alteration" = "#008080",
                               "reduced permeability to antibiotic" = "#778899",
                               "antibiotic target replacement" = "#B8860B"),
                    breaks = c("antibiotic efflux", "antibiotic inactivation",
                               "antibiotic target alteration", "reduced permeability to antibiotic",
                               "antibiotic target replacement"),
                    na.value = "white") +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.text.y = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_text(size = 12, face = "bold", color = "black"),
    legend.position = "bottom",
    legend.title = element_text(face = "bold")
  )

print(amr_plot)

dir.create(dirname(OUTPUT_PLOT), recursive = TRUE, showWarnings = FALSE)
ggsave(amr_plot, file = OUTPUT_PLOT, height = 7, width = 12, dpi = 400)
