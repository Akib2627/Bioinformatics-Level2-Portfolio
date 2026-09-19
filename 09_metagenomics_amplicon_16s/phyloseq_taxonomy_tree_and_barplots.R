# ==============================================================================
# Script  : phyloseq_taxonomy_tree_and_barplots.R
# Purpose : Build a phylogenetic tree of the ASVs, assign SILVA taxonomy,
#           assemble a phyloseq object, remove non-target taxa, plot
#           genus/phylum-level taxonomy barplots, and rarefy for diversity
#           analysis.
# Module  : Module 6 - Metagenomics Part 1: Amplicon (16S rRNA), Class 16
#           (Taxonomy Assignment and Diversity Analysis)
# Input   : qiime2_output/exported-seqs/dna-sequences.fasta,
#           qiime2_output/exported-table/feature-table.tsv,
#           metadata.tsv, SILVA 138.2 reference files
#           (all produced by the .sh scripts in this folder)
# Output  : R_output/ (tree, taxonomy table, barplots, rarefaction curves,
#           saved phyloseq objects for diversity_and_differential_abundance.R)
# ==============================================================================

set.seed(123)

# ------------------------------------------------------------------------------
# 4.1 INSTALL PACKAGES (only once - remove the # to run)
# ------------------------------------------------------------------------------
# install.packages("BiocManager")
# BiocManager::install(c("dada2", "DECIPHER", "phyloseq"))
# install.packages(c("phangorn", "vegan", "ggplot2", "dplyr", "picante"))

# ------------------------------------------------------------------------------
# 4.2 SETUP
# ------------------------------------------------------------------------------
# EDIT ME: set your working directory to the project folder that contains
# qiime2_output/, metadata.tsv, and the SILVA reference files downloaded in
# qiime2_environment_setup.sh
# setwd("path/to/your/project/folder")

dir.create("R_output", showWarnings = FALSE)

GROUP <- "Fertilization"   # metadata column to compare (must match metadata.tsv exactly)

library(dada2)
library(DECIPHER)
library(phangorn)
library(phyloseq)
library(vegan)
library(ggplot2)
library(dplyr)

# ------------------------------------------------------------------------------
# 4.3 READ ASV SEQUENCES
# ------------------------------------------------------------------------------
seqs <- readDNAStringSet("qiime2_output/exported-seqs/dna-sequences.fasta")
seqs                     # the names are the ASV IDs from QIIME 2

# ------------------------------------------------------------------------------
# 4.4 BUILD PHYLOGENETIC TREE (needed for UniFrac and Faith's PD)
# ------------------------------------------------------------------------------
# 4.4.a. Align the ASV sequences
alignment <- AlignSeqs(seqs, anchor = NA, processors = 4)

# 4.4.b. Convert the alignment to phangorn format
phy_data <- phyDat(as(alignment, "matrix"), type = "DNA")

# 4.4.c. Calculate distances between sequences
dist_seq <- dist.ml(phy_data)

# 4.4.d. Build a Neighbor-Joining tree
tree <- NJ(dist_seq)

# 4.4.e. Set negative branch lengths to 0 and root the tree at the midpoint
tree$edge.length[tree$edge.length < 0] <- 0
tree <- midpoint(tree)

is.rooted(tree)
write.tree(tree, "R_output/rooted_tree.nwk")

# ------------------------------------------------------------------------------
# 4.5 TAXONOMY ASSIGNMENT (SILVA 138.2) - slow step
# ------------------------------------------------------------------------------
seq_char <- as.character(seqs)

# 4.5.a. Kingdom to Genus
taxa <- assignTaxonomy(seq_char, "silva_nr99_v138.2_toGenus_trainset.fa.gz", multithread = 4)

# 4.5.b. Add Species (exact matches only)
taxa <- addSpecies(taxa, "silva_v138.2_assignSpecies.fa.gz")

# 4.5.c. Replace DNA sequences with ASV IDs as row names
rownames(taxa) <- names(seq_char)[match(rownames(taxa), seq_char)]

head(taxa)
write.csv(taxa, "R_output/taxonomy_silva_138.2.csv")

# Suggestion: 4.4 and 4.5 are slow. If you restart R after saving (4.12), skip
# them and reload instead:
# tree <- readRDS("R_output/tree.rds")
# taxa <- readRDS("R_output/taxa.rds")

# ------------------------------------------------------------------------------
# 4.6 READ ASV TABLE AND METADATA
# ------------------------------------------------------------------------------
# 4.6.a. ASV table (first line of the file is a comment, so skip = 1)
asv <- read.table("qiime2_output/exported-table/feature-table.tsv",
                  sep = "\t", header = TRUE, skip = 1, row.names = 1,
                  comment.char = "", check.names = FALSE)
asv <- round(as.matrix(asv))

# 4.6.b. Metadata (first column = sample IDs)
meta <- read.delim("metadata.tsv", row.names = 1, check.names = FALSE)
meta <- meta[rownames(meta) != "#q2:types", , drop = FALSE]   # removes QIIME 2 type row if present
head(meta)

# ------------------------------------------------------------------------------
# 4.7 CREATE THE PHYLOSEQ OBJECT
# ------------------------------------------------------------------------------
ps <- phyloseq(otu_table(asv, taxa_are_rows = TRUE),
               tax_table(taxa),
               sample_data(meta),
               phy_tree(tree))
ps

# ------------------------------------------------------------------------------
# 4.8 REMOVE UNWANTED TAXA
# ------------------------------------------------------------------------------
# Keep Bacteria/Archaea, remove unknown phylum, chloroplasts, mitochondria.
# "is.na(...) |" keeps ASVs with unknown Order/Family (otherwise they are lost).
ps_filt <- subset_taxa(ps,
                       Kingdom %in% c("Bacteria", "Archaea") &
                         !is.na(Phylum) &
                         (is.na(Order)  | Order  != "Chloroplast") &
                         (is.na(Family) | Family != "Mitochondria"))
ps          # before
ps_filt     # after

reads_filter <- data.frame(
  Sample = sample_names(ps),
  Group  = data.frame(sample_data(ps))[, GROUP],
  Before = sample_sums(ps),
  After  = sample_sums(ps_filt)[sample_names(ps)],
  row.names = NULL
)
reads_filter$Kept_percent <- round(100 * reads_filter$After / reads_filter$Before, 1)

reads_filter
write.csv(reads_filter, "R_output/reads_before_after_filtering.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# 4.9 TAXONOMY BARPLOT (GENUS LEVEL)
# ------------------------------------------------------------------------------
# 4.9.a. Merge ASVs into genera
ps_notree <- phyloseq(otu_table(ps_filt), tax_table(ps_filt), sample_data(ps_filt))
ps_genus  <- tax_glom(ps_notree, taxrank = "Genus", NArm = FALSE)

# 4.9.b. Convert counts to relative abundance
ps_rel <- transform_sample_counts(ps_genus, function(x) x / sum(x))

# 4.9.c. Make a table for ggplot
df <- psmelt(ps_rel) %>%
  mutate(Genus = ifelse(is.na(Genus), "Unclassified", Genus)) %>%
  group_by(Sample, Genus) %>%
  summarise(Abundance = sum(Abundance), .groups = "drop")

# 4.9.d. Genera with mean abundance < 2% become "Other"
top_genera <- df %>%
  group_by(Genus) %>%
  summarise(Mean = mean(Abundance)) %>%
  filter(Mean >= 0.02) %>%
  pull(Genus)

df$Genus <- ifelse(df$Genus %in% top_genera, df$Genus, "Other (<2%)")
df$Group <- meta[df$Sample, GROUP]

# 4.9.e. Plot
p_bar <- ggplot(df, aes(x = Sample, y = Abundance, fill = Genus)) +
  geom_col() +
  facet_grid(~ Group, scales = "free_x", space = "free_x") +
  labs(x = NULL, y = "Relative abundance") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
p_bar
ggsave("R_output/barplot_genus.pdf", p_bar, width = 12, height = 7)

# ------------------------------------------------------------------------------
# 4.9 TAXONOMY BARPLOT (PHYLUM LEVEL)
# ------------------------------------------------------------------------------
ps_notree <- phyloseq(otu_table(ps_filt), tax_table(ps_filt), sample_data(ps_filt))
ps_phylum <- tax_glom(ps_notree, taxrank = "Phylum", NArm = FALSE)

# 4.9.b. Convert counts to relative abundance
ps_rel <- transform_sample_counts(ps_phylum, function(x) x / sum(x))

# 4.9.c. Make a table for ggplot
df_P <- psmelt(ps_rel) %>%
  mutate(Phylum = ifelse(is.na(Phylum), "Unclassified", Phylum)) %>%
  group_by(Sample, Phylum) %>%
  summarise(Abundance = sum(Abundance), .groups = "drop")

# 4.9.d. Phyla with mean abundance < 2% become "Other"
top_phyla <- df_P %>%
  group_by(Phylum) %>%
  summarise(Mean = mean(Abundance)) %>%
  filter(Mean >= 0.02) %>%
  pull(Phylum)

df_P$Phylum <- ifelse(df_P$Phylum %in% top_phyla, df_P$Phylum, "Other (<2%)")
df_P$Group  <- meta[df_P$Sample, GROUP]

# 4.9.e. Plot
p_bar <- ggplot(df_P, aes(x = Sample, y = Abundance, fill = Phylum)) +
  geom_col() +
  facet_grid(~ Group, scales = "free_x", space = "free_x") +
  labs(x = NULL, y = "Relative abundance") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
p_bar
ggsave("R_output/barplot_phylum.pdf", p_bar, width = 12, height = 7)

# ------------------------------------------------------------------------------
# 4.10 RAREFACTION CURVES
# ------------------------------------------------------------------------------
# 4.10.a. Reads per sample
sort(sample_sums(ps_filt))

# 4.10.b. Choose the minimum reads per sample (samples below this are removed)
MIN_READS <- 4000

# 4.10.c. Curves (vegan needs samples as rows, so we use t())
#         Warning "smallest count is 2" is normal: DADA2 data has no singletons.
otu_mat <- t(as(otu_table(ps_filt), "matrix"))
rc <- rarecurve(otu_mat, step = 500, tidy = TRUE)

p_rare <- ggplot(rc, aes(x = Sample, y = Species, group = Site)) +
  geom_line(color = "steelblue") +
  geom_vline(xintercept = MIN_READS, linetype = "dashed") +
  labs(x = "Number of reads", y = "Observed ASVs", title = "Rarefaction curves") +
  theme_bw()
p_rare
ggsave("R_output/rarefaction_curves.pdf", p_rare, width = 8, height = 6)

# ------------------------------------------------------------------------------
# 4.11 RAREFY (subsample every sample to the same number of reads)
# ------------------------------------------------------------------------------
# 4.11.a. Remove low-read samples
ps_keep <- prune_samples(sample_sums(ps_filt) >= MIN_READS, ps_filt)
nsamples(ps_filt)    # samples before
nsamples(ps_keep)    # samples after

# 4.11.b. Rarefy to the smallest remaining sample
depth <- min(sample_sums(ps_keep))
depth
ps_rare <- rarefy_even_depth(ps_keep, sample.size = depth, rngseed = 123, replace = FALSE)
ps_rare

# 4.11.c. Does rarefaction change diversity? (Unrarefied vs Rarefied)
#         Warning "no singletons" is normal for DADA2 data; Shannon is not affected.
sh_before <- estimate_richness(ps_keep, measures = "Shannon")
sh_after  <- estimate_richness(ps_rare, measures = "Shannon")

comp <- data.frame(Sample  = c(sample_names(ps_keep), sample_names(ps_rare)),
                   Shannon = c(sh_before$Shannon, sh_after$Shannon),
                   Data    = rep(c("Unrarefied", "Rarefied"), times = c(nsamples(ps_keep), nsamples(ps_rare))))
comp$Data  <- factor(comp$Data, levels = c("Unrarefied", "Rarefied"))
comp$Group <- meta[comp$Sample, GROUP]

p_comp <- ggplot(comp, aes(x = Group, y = Shannon, fill = Data)) +
  geom_boxplot() +
  labs(x = GROUP, y = "Shannon index", title = "Unrarefied vs Rarefied") +
  theme_bw()
p_comp
ggsave("R_output/rarefied_vs_unrarefied.pdf", p_comp, width = 8, height = 6)

# ------------------------------------------------------------------------------
# 4.12 SAVE RESULTS
# ------------------------------------------------------------------------------
# 4.12.a. Save R objects (reload later with readRDS)
saveRDS(taxa,    "R_output/taxa.rds")
saveRDS(tree,    "R_output/tree.rds")
saveRDS(ps,      "R_output/ps_raw.rds")               # all ASVs
saveRDS(ps_filt, "R_output/ps_filtered.rds")          # after removing unwanted taxa
saveRDS(ps_keep, "R_output/ps_unrarefied.rds")        # samples >= MIN_READS, not rarefied
saveRDS(ps_rare, "R_output/ps_rarefied.rds")          # rarefied (use for alpha & beta diversity)

# 4.12.b. Reads per sample at each step
reads_table <- data.frame(Sample          = sample_names(ps),
                          Reads_raw       = sample_sums(ps),
                          Reads_filtered  = sample_sums(ps_filt)[sample_names(ps)],
                          Kept            = sample_names(ps) %in% sample_names(ps_rare))
reads_table$Reads_rarefied <- ifelse(reads_table$Kept, depth, NA)
reads_table
write.csv(reads_table, "R_output/reads_per_sample.csv", row.names = FALSE)

# 4.12.c. Summary of the whole process
process_summary <- data.frame(
  Step  = c("ASVs from QIIME 2",
            "ASVs after removing unwanted taxa",
            "ASVs after rarefaction",
            "Samples total",
            "Samples kept for rarefaction",
            "Minimum reads threshold (MIN_READS)",
            "Rarefaction depth"),
  Value = c(ntaxa(ps), ntaxa(ps_filt), ntaxa(ps_rare),
            nsamples(ps), nsamples(ps_rare), MIN_READS, depth))
process_summary
write.csv(process_summary, "R_output/process_summary.csv", row.names = FALSE)

# 4.12.d. Shannon before/after rarefaction table
write.csv(comp, "R_output/shannon_unrarefied_vs_rarefied.csv", row.names = FALSE)

# 4.12.e. R and package versions (for methods section / reproducibility)
writeLines(capture.output(sessionInfo()), "R_output/sessionInfo.txt")

# 4.12.f. Save the whole workspace (optional - one file with everything)
save.image("R_output/script4_workspace.RData")
