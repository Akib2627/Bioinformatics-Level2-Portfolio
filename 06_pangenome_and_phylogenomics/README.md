# 06 - Pan-Genome Analysis & Phylogenomics

**Syllabus reference:** Module 4, Class 11 (Pan-Genome Analysis) and Core
Genome Phylogenomics.

Builds a pan-genome from a collection of annotated genomes, characterises
whether it is open or closed, and builds/visualizes a core-genome
phylogeny.

| File | Description |
|---|---|
| [`pangenome_analysis_panaroo.sh`](pangenome_analysis_panaroo.sh) | Build the pan-genome (core + accessory genes) and a core-gene alignment with Panaroo. |
| [`core_genome_phylogeny_iqtree.sh`](core_genome_phylogeny_iqtree.sh) | Build a maximum-likelihood core-genome tree with IQ-TREE 2. |
| [`genome_openness_heaps_law.R`](genome_openness_heaps_law.R) | Fit Heap's Law via permutation to classify the pan-genome as open or closed. |
| [`pangenome_accumulation_curve.R`](pangenome_accumulation_curve.R) | Plot the pan-genome accumulation curve vs. core-genome decay curve. |
| [`pangenome_presence_absence_heatmap.R`](pangenome_presence_absence_heatmap.R) | Core/shell/cloud gene presence-absence heatmap, ordered by the phylogeny and annotated with strain metadata. |
| [`pangenome_flower_plot.R`](pangenome_flower_plot.R) | "Flower plot" of each strain's total/unique gene counts around the shared core genome. |
| [`itol_annotation_templates/`](itol_annotation_templates/) | Ready-to-use iTOL dataset templates for annotating the tree once uploaded to the iTOL web server. |

## Workflow

```
Prokka .gff files (one per genome)
        |  (pangenome_analysis_panaroo.sh)
        v
gene_presence_absence.csv  +  core_gene_alignment.aln
        |                          |
        |                          v (core_genome_phylogeny_iqtree.sh)
        |                    core_genome_tree.treefile --> iTOL + itol_annotation_templates/
        v
genome_openness_heaps_law.R / pangenome_accumulation_curve.R /
pangenome_presence_absence_heatmap.R / pangenome_flower_plot.R
```
