# 07 - Functional Annotation & Metabolic Analysis

**Syllabus reference:** Module 8, Class 22 (Functional Annotation &
Pathway Analysis) and CAZyme/carbon-cycling analysis referenced in
Module 9 (Environmental Microbiomes).

Assigns functional labels (orthology, GO, KEGG, COG, CAZymes) to genes
predicted from the pan-genome or individual assemblies, and visualizes the
functional landscape.

| File | Description |
|---|---|
| [`functional_annotation_eggnog_mapper.sh`](functional_annotation_eggnog_mapper.sh) | Functional annotation (orthology, GO, KEGG, COG) with eggNOG-mapper. |
| [`cazyme_annotation_dbcan.sh`](cazyme_annotation_dbcan.sh) | Carbohydrate-Active enZYme (CAZyme) detection with dbCAN3 / `run_dbcan`. |
| [`cog_category_visualization.R`](cog_category_visualization.R) | Hierarchical two-ring donut chart of COG functional categories. |
| [`go_term_visualization.R`](go_term_visualization.R) | Top 10 GO terms per ontology (Biological Process / Cellular Component / Molecular Function). |
| [`kegg_pathway_visualization.R`](kegg_pathway_visualization.R) | KEGG pathway classification and top-pathway bar charts by system category. |
| [`cazyme_visualization.R`](cazyme_visualization.R) | CAZyme class/family stacked bar chart, abundance heatmap, and circular chord diagram across genomes. |

## Workflow

```
pan_genome_reference.fa --> functional_annotation_eggnog_mapper.sh --> *.emapper.annotations
                                                                              |
                            +-------------------------+---------------------+
                            v                          v                     v
                cog_category_visualization.R  go_term_visualization.R  kegg_pathway_visualization.R

genome_assembly.fna --> cazyme_annotation_dbcan.sh --> overview.tsv (per genome) --> cazyme_visualization.R
```
