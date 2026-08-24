# ==============================================================================
# Script  : go_term_visualization.R
# Purpose : Parse GO (Gene Ontology) term annotations from eggNOG-mapper and
#           plot the top 10 most abundant terms per ontology (Biological
#           Process, Cellular Component, Molecular Function).
# Module  : Module 8 - Functional Annotation & Pathway Analysis (Class 22)
# Input   : eggNOG-mapper *.emapper.annotations file
# Output  : all_identified_GO_terms.csv, Figure_B_GO.pdf
# ==============================================================================

library(tidyverse)
library(GO.db)
library(RColorBrewer)

# ------------------------------------------------------------------------------
# EDIT ME: point these at your own data / desired output location
# ------------------------------------------------------------------------------
INPUT_ANNOTATIONS <- "data/eggnog_pangenome.emapper.annotations"
OUTPUT_DIR        <- "results/"

if (!dir.exists(OUTPUT_DIR)) dir.create(OUTPUT_DIR, recursive = TRUE)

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

cat("Processing Figure B: GO terms...\n")

go_parsed <- egg_data %>%
  filter(!is.na(GOs)) %>%
  dplyr::select(query, GOs) %>%
  separate_rows(GOs, sep = ",") %>%
  distinct()

# Compile the complete, unfiltered GO term spreadsheet
cat("Compiling complete GO Term spreadsheet...\n")

# Filter out obsolete GO terms missing from GO.db
all_valid_godb_ids <- keys(GO.db, keytype = "GOID")
go_parsed <- go_parsed %>%
  filter(GOs %in% all_valid_godb_ids)

go_ids      <- unique(go_parsed$GOs)
valid_terms <- GOTERM[go_ids]
go_ontology <- Ontology(valid_terms)
go_terms    <- Term(valid_terms)

go_meta <- tibble(
  GO_ID     = names(go_ontology),
  Ontology  = go_ontology,
  Term_Name = go_terms
) %>%
  mutate(Ontology = case_when(
    Ontology == "BP" ~ "Biological Process",
    Ontology == "CC" ~ "Cellular Component",
    Ontology == "MF" ~ "Molecular Function",
    TRUE ~ "Other"
  )) %>%
  filter(Ontology != "Other")

dynamic_n_cutoff <- ifelse(nrow(egg_data) < 1000, 6, 10)

all_go_data <- go_parsed %>%
  inner_join(go_meta, by = c("GOs" = "GO_ID")) %>%
  group_by(Ontology, GOs, Term_Name) %>%
  summarise(Total_Gene_Count = n(), .groups = "drop") %>%
  filter(!Term_Name %in% c("biological_process", "cellular_component", "molecular_function")) %>%
  arrange(Ontology, desc(Total_Gene_Count))

write_csv(all_go_data, file = paste0(OUTPUT_DIR, "all_identified_GO_terms.csv"))
cat("Full GO spreadsheet saved successfully to output folder!\n")

fig_b <- ggplot(
  data = all_go_data %>%
    group_by(Ontology) %>%
    slice_max(order_by = Total_Gene_Count, n = 10, with_ties = FALSE) %>%
    ungroup(),
  aes(x = Total_Gene_Count, y = reorder(Term_Name, Total_Gene_Count), fill = Ontology)
) +
  geom_bar(stat = "identity", width = 0.75, color = "black", linewidth = 0.2) +
  geom_text(aes(label = Total_Gene_Count), hjust = -0.2, size = 3, color = "black") +
  facet_wrap(~Ontology, scales = "free_y", ncol = 1) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  scale_fill_brewer(palette = "Set1") +
  theme_bw(base_size = 11) +
  theme(
    axis.text = element_text(color = "black"),
    axis.text.y = element_text(size = 9),
    legend.position = "none",
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    plot.title.position = "plot",
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 10))
  ) +
  labs(x = "Gene Count", y = NULL, title = "Top 10 GO Term Distribution per Ontology")

print(fig_b)

ggsave(paste0(OUTPUT_DIR, "Figure_B_GO.pdf"), fig_b, width = 10, height = 8, dpi = 600)
cat("Figure B saved successfully!\n")
