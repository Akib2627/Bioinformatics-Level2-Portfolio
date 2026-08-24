# ==============================================================================
# Script  : kegg_pathway_visualization.R
# Purpose : Parse KEGG pathway annotations from eggNOG-mapper, classify them
#           into KEGG's top-level system categories, and plot the top
#           pathways per category (metabolic reconstruction / pathway
#           completeness support).
# Module  : Module 8 - Functional Annotation & Pathway Analysis (Class 22)
# Input   : eggNOG-mapper *.emapper.annotations file
# Output  : all_identified_KEGG_pathways.csv, Figure_C_KEGG.png
# ==============================================================================

library(tidyverse)
library(KEGGREST)
library(RColorBrewer)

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

egg_data <- read_delim(
  file = INPUT_ANNOTATIONS,
  delim = "\t",
  comment = "#",
  col_names = eggnog_cols,
  na = c("", "NA", "-"),
  show_col_types = FALSE
)

cat("Processing Figure C: KEGG pathways...\n")

path_list  <- keggList("pathway", "ko")
path_names <- tibble(Path = names(path_list), Name = unname(path_list)) %>%
  mutate(Path = str_replace(Path, "path:", ""))

classify_kegg_sys <- function(path_id) {
  num <- as.numeric(str_extract(path_id, "\\d+"))
  if (is.na(num)) return("Other")
  case_when(
    num >= 10 && num <= 1220   ~ "Metabolism",
    num >= 3000 && num <= 3070 ~ "Genetic Information Processing",
    num >= 2010 && num <= 2040 ~ "Environmental Information Processing",
    num >= 4110 && num <= 4550 ~ "Cellular Processes",
    num >= 4010 && num <= 4930 ~ "Organismal Systems",
    TRUE                       ~ "Human Diseases"
  )
}

# Compile the complete, unfiltered KEGG pathway spreadsheet
cat("Compiling complete KEGG Pathway spreadsheet...\n")

all_kegg_data <- egg_data %>%
  filter(!is.na(KEGG_Pathway)) %>%
  dplyr::select(query, KEGG_Pathway) %>%
  separate_rows(KEGG_Pathway, sep = ",") %>%
  mutate(Path_Clean = str_replace_all(KEGG_Pathway, c("map" = "ko", "ko:" = "ko"))) %>%
  distinct(query, Path_Clean) %>%
  group_by(Path_Clean) %>%
  summarise(Total_Gene_Count = n(), .groups = "drop") %>%
  mutate(Percentage_of_Genome = (Total_Gene_Count / sum(Total_Gene_Count)) * 100) %>%
  inner_join(path_names, by = c("Path_Clean" = "Path")) %>%
  rowwise() %>%
  mutate(Super_Category = classify_kegg_sys(Path_Clean)) %>%
  ungroup() %>%
  filter(!Path_Clean %in% c("ko01100", "ko01200", "ko01230")) %>%  # drop broad overview maps
  arrange(Super_Category, desc(Total_Gene_Count))

write_csv(all_kegg_data, file = paste0(OUTPUT_DIR, "all_identified_KEGG_pathways.csv"))
cat("Full KEGG spreadsheet saved successfully to output folder!\n")

cat("Generating Figure C plot (Top 8 entries per category)...\n")

fig_c <- ggplot(
  data = all_kegg_data %>%
    group_by(Super_Category) %>%
    slice_max(order_by = Total_Gene_Count, n = 8, with_ties = FALSE) %>%
    ungroup(),
  aes(x = Percentage_of_Genome, y = reorder(Name, Percentage_of_Genome), fill = Super_Category)
) +
  geom_bar(stat = "identity", width = 0.75, color = "black", linewidth = 0.2) +
  geom_text(aes(label = Total_Gene_Count), hjust = -0.2, size = 3, color = "black") +
  scale_x_continuous(labels = scales::percent_format(scale = 1), expand = expansion(mult = c(0, 0.15))) +
  scale_fill_brewer(palette = "Set2") +
  theme_bw(base_size = 11) +
  theme(
    axis.text = element_text(color = "black"),
    axis.text.y = element_text(size = 9),
    legend.title = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank()
  ) +
  labs(x = "Percent of Genes (%)", y = NULL, fill = "KEGG Super Category", title = "KEGG Pathway Statistics") +
  theme(plot.title = element_text(hjust = 0.5))

print(fig_c)

ggsave(paste0(OUTPUT_DIR, "Figure_C_KEGG.png"), fig_c, width = 12, height = 8, dpi = 600)
cat("Figure C charts saved successfully to output folder!\n")
