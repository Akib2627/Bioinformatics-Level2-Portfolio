# ==============================================================================
# Script  : diversity_and_differential_abundance.R
# Purpose : Alpha diversity (Observed/Chao1/Shannon/Simpson + Kruskal-Wallis),
#           beta diversity (Bray-Curtis, Jaccard, weighted/unweighted UniFrac
#           + PERMANOVA/betadisper), and differential abundance testing
#           (ANCOM-BC2) between metadata groups.
# Module  : Module 6 - Metagenomics Part 1: Amplicon (16S rRNA), Class 16
#           (Taxonomy Assignment and Diversity Analysis)
# Input   : R_output/ps_rarefied.rds, R_output/ps_filtered.rds
#           (produced by phyloseq_taxonomy_tree_and_barplots.R)
# Output  : R_output/5_*.csv, R_output/5_*.pdf
# ==============================================================================

# ------------------------------------------------------------------------------
# PACKAGE INSTALLATION
# ------------------------------------------------------------------------------
options(repos = c(CRAN = "https://cloud.r-project.org"))

cran_packages <- c("vegan", "ggplot2", "dplyr", "tidyr", "tibble",
                   "forcats", "patchwork", "BiocManager")
bioc_packages <- c("phyloseq", "ANCOMBC")

installed <- rownames(installed.packages())

# Install any missing CRAN packages
to_install_cran <- setdiff(cran_packages, installed)
if (length(to_install_cran) > 0) {
  cat("Installing CRAN packages:", paste(to_install_cran, collapse = ", "), "\n")
  install.packages(to_install_cran, dependencies = TRUE)
}

# Install any missing Bioconductor packages
to_install_bioc <- setdiff(bioc_packages, installed)
if (length(to_install_bioc) > 0) {
  cat("Installing Bioconductor packages:", paste(to_install_bioc, collapse = ", "), "\n")
  BiocManager::install(to_install_bioc, ask = FALSE, update = FALSE)
}

# Final check
all_packages  <- c(cran_packages, bioc_packages)
missing_after <- setdiff(all_packages, rownames(installed.packages()))
if (length(missing_after) > 0) {
  stop("The following packages could not be installed: ",
       paste(missing_after, collapse = ", "),
       ". Try installing each one individually (e.g. install.packages(\"",
       missing_after[1], "\")) to see the specific error message.")
} else {
  cat("All required packages are installed.\n")
}

# ------------------------------------------------------------------------------
# 5.1 SETUP
# ------------------------------------------------------------------------------
library(phyloseq)
library(vegan)
library(ggplot2)
library(dplyr)
library(tidyr)
library(tibble)
library(forcats)
library(patchwork)
library(ANCOMBC)

set.seed(123)

GROUP        <- "Fertilization"     # metadata column name
P_ADJ_METHOD <- "BH"                # "BH" (FDR) or "holm" (family-wise)
ALPHA        <- 0.05
PRV_CUT      <- 0.10                # min prevalence to keep a taxon
NUM_THREADS  <- 4
OUT          <- "R_output"

dir.create(OUT, showWarnings = FALSE)

# Load both phyloseq objects
ps_rare <- readRDS(file.path(OUT, "ps_rarefied.rds"))  # alpha + beta
ps_filt <- readRDS(file.path(OUT, "ps_filtered.rds"))  # raw counts for ANCOM-BC2

# Show the actual levels present in GROUP so you can set REF_LEVEL correctly
cat("Available levels of", GROUP, ":\n")
print(levels(factor(as(sample_data(ps_rare), "data.frame")[[GROUP]])))

REF_LEVEL <- "Control"

set_group <- function(ps) {
  g <- factor(as(sample_data(ps), "data.frame")[[GROUP]])
  if (REF_LEVEL %in% levels(g)) {
    g <- relevel(g, ref = REF_LEVEL)
  } else {
    warning("REF_LEVEL '", REF_LEVEL, "' not found. Levels are: ",
            paste(levels(g), collapse = ", "))
  }
  sample_data(ps)$Group <- g
  ps
}
ps_rare <- set_group(ps_rare)
ps_filt <- set_group(ps_filt)

cat("Group levels (first = reference):\n")
print(levels(sample_data(ps_rare)$Group))
cat("\nSamples per group:\n")
print(table(as(sample_data(ps_filt), "data.frame")$Group))

# ------------------------------------------------------------------------------
# 5.2 ALPHA DIVERSITY
# ------------------------------------------------------------------------------
ALPHA_MEASURES <- c("Observed", "Chao1", "Shannon", "Simpson")

p_alpha <- plot_richness(ps_rare, x = "Group", measures = ALPHA_MEASURES) +
  geom_boxplot(aes(fill = .data[["Group"]]), alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.2, size = 2, alpha = 0.6) +
  theme_bw(base_size = 14) +
  labs(x = GROUP, y = "Index value", title = "Alpha diversity metrics") +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, color = "black"),
    axis.text.y      = element_text(color = "black"),
    legend.position  = "none",
    strip.background = element_rect(fill = "grey90", color = "black"),
    strip.text       = element_text(face = "bold", size = 12)
  )

print(p_alpha)
ggsave(file.path(OUT, "5_alpha_diversity_all.pdf"), p_alpha,
       width = 12, height = 6, dpi = 300)

alpha_data <- estimate_richness(ps_rare, measures = ALPHA_MEASURES)
alpha_data$Sample <- rownames(alpha_data)
alpha_data$Group  <- as(sample_data(ps_rare), "data.frame")[["Group"]]

kw_tab <- lapply(ALPHA_MEASURES, function(m) {
  kt <- kruskal.test(alpha_data[[m]] ~ alpha_data$Group)
  data.frame(Metric = m, Chi_sq = unname(kt$statistic),
             df = unname(kt$parameter), p_value = kt$p.value)
}) %>% bind_rows() %>%
  mutate(p_adj_BH = p.adjust(p_value, method = "BH"),
         Signif   = ifelse(p_adj_BH < ALPHA, "*", "ns"))

cat("\n--- Kruskal-Wallis (alpha diversity) ---\n"); print(kw_tab)

# Group means
cat("\n--- Alpha diversity means by group ---\n")
print(alpha_data %>% group_by(Group) %>%
        summarise(across(all_of(ALPHA_MEASURES), \(x) round(mean(x), 2)),
                  n = n(), .groups = "drop"))

write.csv(kw_tab,     file.path(OUT, "5_alpha_kruskal_results.csv"), row.names = FALSE)
write.csv(alpha_data, file.path(OUT, "5_alpha_diversity_values.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 5.3 BETA DIVERSITY
# ------------------------------------------------------------------------------
meta_rare <- as(sample_data(ps_rare), "data.frame")
n_min     <- min(table(meta_rare$Group))   # stat_ellipse needs >= 4 per group

make_pcoa <- function(physeq, dmat, title) {
  ord <- ordinate(physeq, method = "PCoA", distance = dmat)
  ev  <- ord$values$Relative_eig
  p <- plot_ordination(physeq, ord, color = "Group", shape = "Group") +
    geom_point(size = 3) +
    theme_bw(base_size = 13) +
    labs(title = title, color = GROUP, shape = GROUP,
         x = sprintf("PCoA 1 (%.1f%%)", 100 * ev[1]),
         y = sprintf("PCoA 2 (%.1f%%)", 100 * ev[2]))
  if (n_min >= 4) p <- p + stat_ellipse(aes(group = Group), type = "t", linetype = 2)
  p
}

dist_bray     <- phyloseq::distance(ps_rare, method = "bray")
dist_jaccard  <- phyloseq::distance(ps_rare, method = "jaccard", binary = TRUE)
dist_unifrac  <- phyloseq::distance(ps_rare, method = "unifrac", weighted = FALSE)
dist_wunifrac <- phyloseq::distance(ps_rare, method = "wunifrac")

p_bray <- make_pcoa(ps_rare, dist_bray,     "Bray-Curtis (abundance)")
p_jac  <- make_pcoa(ps_rare, dist_jaccard,  "Jaccard (presence/absence)")
p_uf   <- make_pcoa(ps_rare, dist_unifrac,  "Unweighted UniFrac")
p_wuf  <- make_pcoa(ps_rare, dist_wunifrac, "Weighted UniFrac")

# Bray-Curtis + Jaccard
panel_taxonomic <- (p_bray | p_jac) +
  plot_layout(guides = "collect") +
  plot_annotation(title = "Taxonomic beta diversity", tag_levels = "A",
                  theme = theme(plot.title = element_text(face = "bold", size = 15))) &
  theme(legend.position = "bottom")
print(panel_taxonomic)
ggsave(file.path(OUT, "5_pcoa_bray_jaccard.pdf"), panel_taxonomic,
       width = 12, height = 5.5, dpi = 300)

# Unweighted + Weighted UniFrac
panel_phylo <- (p_uf | p_wuf) +
  plot_layout(guides = "collect") +
  plot_annotation(title = "Phylogenetic beta diversity (UniFrac)", tag_levels = "A",
                  theme = theme(plot.title = element_text(face = "bold", size = 15))) &
  theme(legend.position = "bottom")
print(panel_phylo)
ggsave(file.path(OUT, "5_pcoa_unifrac_weighted_unweighted.pdf"), panel_phylo,
       width = 12, height = 5.5, dpi = 300)

# PERMANOVA + dispersion check
dist_list <- list(Bray_Curtis = dist_bray, Jaccard = dist_jaccard,
                  Unweighted_UniFrac = dist_unifrac, Weighted_UniFrac = dist_wunifrac)

permanova_tab <- lapply(names(dist_list), function(nm) {
  d  <- dist_list[[nm]]
  ad <- adonis2(d ~ Group, data = meta_rare, permutations = 999)
  bd <- anova(betadisper(d, meta_rare$Group))
  data.frame(Metric = nm, R2 = ad$R2[1], F_value = ad$F[1],
             p_PERMANOVA = ad$`Pr(>F)`[1], p_betadisper = bd$`Pr(>F)`[1])
}) %>% bind_rows() %>%
  mutate(p_adj_BH = p.adjust(p_PERMANOVA, method = "BH"))

cat("\n--- PERMANOVA (adonis2) + homogeneity of dispersion ---\n")
print(permanova_tab)
write.csv(permanova_tab, file.path(OUT, "5_permanova_results.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 5.4 DIFFERENTIAL ABUNDANCE (ANCOM-BC2)
# ------------------------------------------------------------------------------
ps_genus <- tax_glom(ps_filt, taxrank = "Genus", NArm = FALSE)
cat("\nGenera retained after tax_glom:", ntaxa(ps_genus), "\n")

out_ancom <- ancombc2(
  data = ps_genus, fix_formula = "Group",
  p_adj_method = P_ADJ_METHOD, prv_cut = PRV_CUT,
  group = "Group", struc_zero = TRUE, neg_lb = TRUE,
  alpha = ALPHA, n_cl = NUM_THREADS
)
saveRDS(out_ancom, file.path(OUT, "5_ancombc2_object.rds"))
res_ancom <- out_ancom$res

# --- Map ASV IDs back to readable names ----------------------------------
strip_prefix <- function(x) {
  x <- gsub("^[a-z]__", "", as.character(x))
  x[x %in% c("", "NA", "uncultured", "unidentified", "metagenome",
             "uncultured bacterium", "Unknown")] <- NA
  x
}

tax_map <- as.data.frame(as.matrix(tax_table(ps_genus)), stringsAsFactors = FALSE) %>%
  rownames_to_column("taxon") %>%
  mutate(across(any_of(c("Kingdom", "Phylum", "Class", "Order",
                         "Family", "Genus", "Species")), strip_prefix)) %>%
  mutate(
    Label = case_when(
      !is.na(Genus)  ~ Genus,
      !is.na(Family) ~ paste0("unclassified ", Family),
      !is.na(Order)  ~ paste0("unclassified ", Order),
      !is.na(Class)  ~ paste0("unclassified ", Class),
      !is.na(Phylum) ~ paste0("unclassified ", Phylum),
      TRUE           ~ paste0("unclassified (", substr(taxon, 1, 8), ")")
    ),
    # Italicise only the taxon name, not the word "unclassified"
    Label_md = ifelse(is.na(Genus),
                      sub("^unclassified (.*)$", "unclassified *\\1*", Label),
                      paste0("*", Label, "*")),
    # Genus names can repeat across families; keep rows distinct
    Label = make.unique(Label, sep = " ")
  ) %>%
  select(taxon, Label, Label_md,
         any_of(c("Phylum", "Class", "Order", "Family", "Genus")))

res_named <- left_join(res_ancom, tax_map, by = "taxon")

# --- Build a tidy results table for every contrast ------------------------
lfc_cols <- setdiff(grep("^lfc_", colnames(res_named), value = TRUE), "lfc_(Intercept)")
cat("Contrasts found:", paste(lfc_cols, collapse = ", "), "\n")

res_long <- lapply(lfc_cols, function(lfc_col) {
  contrast <- sub("^lfc_", "", lfc_col)
  ss_col   <- paste0("passed_ss_", contrast)
  res_named %>%
    transmute(
      taxon, Label, Label_md, Phylum,
      Contrast  = sub("^Group", "", contrast),
      LFC       = .data[[lfc_col]],
      SE        = .data[[paste0("se_",   contrast)]],
      p_raw     = .data[[paste0("p_",    contrast)]],
      q_adj     = .data[[paste0("q_",    contrast)]],
      diff_abn  = .data[[paste0("diff_", contrast)]],
      passed_ss = if (ss_col %in% names(res_named)) .data[[ss_col]] else NA,
      Direction = ifelse(LFC > 0, "Increased", "Decreased")
    ) %>%
    group_by(Contrast) %>%
    mutate(q_BH = p.adjust(p_raw, method = "BH"),
           q_holm = p.adjust(p_raw, method = "holm")) %>%
    ungroup()
}) %>% bind_rows()

write.csv(res_long, file.path(OUT, "5_ancombc_full_results.csv"), row.names = FALSE)

cat("\n--- Significance counts per contrast ---\n")
print(res_long %>% group_by(Contrast) %>%
        summarise(tested   = n(),
                  p_raw_05 = sum(p_raw  < 0.05, na.rm = TRUE),
                  BH_05    = sum(q_BH   < 0.05, na.rm = TRUE),
                  BH_10    = sum(q_BH   < 0.10, na.rm = TRUE),
                  holm_05  = sum(q_holm < 0.05, na.rm = TRUE),
                  .groups  = "drop"))

# --- Reusable plotting function ------------------------------------------
use_ggtext <- requireNamespace("ggtext", quietly = TRUE)

plot_daa <- function(df, contrast_name, subtitle_txt, ref = REF_LEVEL) {
  df <- df %>% arrange(LFC)
  ycol <- if (use_ggtext) "Label_md" else "Label"
  df[[ycol]] <- fct_reorder(df[[ycol]], df$LFC)

  p <- ggplot(df, aes(x = LFC, y = .data[[ycol]], fill = Direction)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.8) +
    geom_errorbarh(aes(xmin = LFC - SE, xmax = LFC + SE), height = 0.25, color = "black") +
    geom_point(shape = 21, size = 4, stroke = 0.5, color = "black") +
    scale_fill_manual(values = c(Decreased = "#4DBBD5FF", Increased = "#E64B35FF"),
                      drop = FALSE) +
    theme_classic(base_size = 14) +
    labs(x = paste0("Log fold change (", contrast_name, " vs. ", ref, ")"),
         y = "Taxon", fill = "Abundance shift",
         title = paste0("Differentially abundant genera: ", contrast_name),
         subtitle = subtitle_txt) +
    theme(axis.text.x  = element_text(color = "black"),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
          plot.margin  = margin(10, 15, 10, 10))

  if (use_ggtext) {
    p <- p + theme(axis.text.y = ggtext::element_markdown(color = "black"))
  } else {
    p <- p + theme(axis.text.y = element_text(face = "italic", color = "black"))
  }
  p
}

# --- Main figure(s) at the pre-specified threshold ------------------------
sig_main <- res_long %>% filter(diff_abn == TRUE)

if (nrow(sig_main) > 0) {
  for (cn in unique(sig_main$Contrast)) {
    df   <- sig_main %>% filter(Contrast == cn)
    n_up <- sum(df$Direction == "Increased"); n_dn <- sum(df$Direction == "Decreased")

    cat(sprintf("\n=== %s: %d increased, %d decreased (%s < %.2f) ===\n",
                cn, n_up, n_dn, P_ADJ_METHOD, ALPHA))
    print(df %>% arrange(desc(LFC)) %>%
            select(Label, Phylum, LFC, q_adj, Direction), row.names = FALSE, digits = 3)

    p <- plot_daa(df, cn, sprintf("ANCOM-BC2, %s-adjusted p < %.2f  |  %d increased, %d decreased",
                                  P_ADJ_METHOD, ALPHA, n_up, n_dn))
    print(p)
    ggsave(file.path(OUT, paste0("5_differential_abundance_", cn, ".pdf")), p,
           width = 11, height = max(4, 0.4 * nrow(df) + 2.5), dpi = 300, limitsize = FALSE)
  }
  write.csv(sig_main, file.path(OUT, "5_ancombc_significant_taxa.csv"), row.names = FALSE)
  write.csv(filter(sig_main, Direction == "Increased"),
            file.path(OUT, "5_taxa_increased.csv"), row.names = FALSE)
  write.csv(filter(sig_main, Direction == "Decreased"),
            file.path(OUT, "5_taxa_decreased.csv"), row.names = FALSE)
} else {
  message("--> No taxa significant at ", P_ADJ_METHOD, " < ", ALPHA,
          ". See the exploratory section below.")
}

# ------------------------------------------------------------------------------
# 5.5 DIAGNOSTICS
# ------------------------------------------------------------------------------
# --- Top taxa by raw p-value, significant or not -------------------------
cat("\n--- 15 smallest raw p-values ---\n")
print(res_long %>% arrange(p_raw) %>% head(15) %>%
        select(Label, Contrast, LFC, p_raw, q_BH, q_holm, passed_ss, Direction),
      row.names = FALSE, digits = 3)

# --- Structural zeros: absent in one group, present in another -----------
if (!is.null(out_ancom$zero_ind)) {
  zi    <- out_ancom$zero_ind
  zcols <- setdiff(names(zi), "taxon")
  zi$n_zero <- rowSums(zi[, zcols, drop = FALSE] == TRUE)
  struct <- zi %>%
    filter(n_zero > 0, n_zero < length(zcols)) %>%
    left_join(tax_map, by = "taxon") %>%
    select(Label, Phylum, all_of(zcols))

  cat("\n--- Structural zeros:", nrow(struct), "taxa ---\n")
  if (nrow(struct) > 0) {
    print(head(struct, 30), row.names = FALSE)
    write.csv(struct, file.path(OUT, "5_structural_zeros.csv"), row.names = FALSE)
  }
}

# --- FDR < 0.10 exploration ----------------------------------------------
expl <- res_long %>% filter(q_BH < 0.10, !(diff_abn %in% TRUE))

if (nrow(expl) > 0) {
  for (cn in unique(expl$Contrast)) {
    df <- res_long %>% filter(Contrast == cn, q_BH < 0.10)
    p  <- plot_daa(df, cn, "ANCOM-BC2, BH-FDR < 0.10") +
      labs(title = paste0("differential abundance: ", cn))
    print(p)
    ggsave(file.path(OUT, paste0("FDR10_", cn, ".pdf")), p,
           width = 11, height = max(4, 0.4 * nrow(df) + 2.5), dpi = 300, limitsize = FALSE)
  }
  write.csv(filter(res_long, q_BH < 0.10),
            file.path(OUT, "FDR10_taxa.csv"), row.names = FALSE)
}

# ------------------------------------------------------------------------------
# 5.6 SESSION
# ------------------------------------------------------------------------------
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_script5.txt"))
cat("\nDone. Outputs written to:", normalizePath(OUT), "\n")
