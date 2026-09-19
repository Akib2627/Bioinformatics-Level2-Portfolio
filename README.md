# Bioinformatics Level-2 Portfolio

**Scripts, pipelines, and analysis workflows from a 6-Month Internship on
Tools and Techniques in Bioinformatics (Level 2)**

![Shell](https://img.shields.io/badge/Shell-Bash-4EAA25?logo=gnubash&logoColor=white)
![R](https://img.shields.io/badge/R-Visualization-276DC3?logo=r&logoColor=white)
![Conda](https://img.shields.io/badge/Environments-Conda%2FBioconda-44A833?logo=anaconda&logoColor=white)
![License](https://img.shields.io/badge/License-MIT-blue.svg)
![Status](https://img.shields.io/badge/Status-Actively%20Updated-brightgreen)

## About this repository

This repository is a working portfolio of the command-line pipelines and R
visualization scripts I built during a 6-month, hands-on bioinformatics
internship covering the full workflow of whole-genome sequencing (WGS)
analysis: from raw reads to a publication-style figure. It spans quality
control, reference mapping and variant calling, bacterial genome assembly
and annotation, comparative genomics (AMR, plasmids, virulence, typing),
pan-genome and phylogenomic analysis, functional/metabolic annotation, and
16S rRNA amplicon metagenomics (QIIME2/DADA2 through diversity and
differential abundance testing).

Every script is organised by analysis stage, documented with a header
explaining its purpose and place in the pipeline, and cross-referenced with
the module and class it corresponds to in the course syllabus (see
[`docs/syllabus.md`](docs/syllabus.md)). Scripts that ship with sample data
paths are clearly marked so they can be re-pointed at new datasets.

## Repository structure

| Folder | Covers |
|---|---|
| [`01_environment_setup`](01_environment_setup) | Conda/Bioconda environment management |
| [`02_data_acquisition_and_qc`](02_data_acquisition_and_qc) | NCBI/SRA data download, FastQC, Trimmomatic |
| [`03_read_mapping_and_variant_calling`](03_read_mapping_and_variant_calling) | BWA/SAMtools mapping, FreeBayes/bcftools variant calling |
| [`04_genome_assembly_and_annotation`](04_genome_assembly_and_annotation) | SPAdes assembly, QUAST QC, Prokka annotation |
| [`05_comparative_genomics_and_typing`](05_comparative_genomics_and_typing) | ANI, MLST, AMR genes, plasmids, mobile elements, virulence |
| [`06_pangenome_and_phylogenomics`](06_pangenome_and_phylogenomics) | Panaroo pan-genome, IQ-TREE phylogeny, iTOL templates |
| [`07_functional_annotation_and_metabolic_analysis`](07_functional_annotation_and_metabolic_analysis) | eggNOG-mapper, dbCAN, COG/GO/KEGG/CAZyme visualization |
| [`08_amr_and_virulence_visualization`](08_amr_and_virulence_visualization) | Alluvial and heatmap figures for AMR/virulence results |
| [`09_metagenomics_amplicon_16s`](09_metagenomics_amplicon_16s) | QIIME2/DADA2 amplicon workflow, phyloseq taxonomy, diversity & differential abundance |
| [`docs`](docs) | Full course syllabus, mapped to each folder above |

## End-to-end workflow

```
Raw reads (SRA) / Reference genomes (NCBI)
        │  02_data_acquisition_and_qc
        ▼
Quality-checked, trimmed reads
        │
        ├── 03_read_mapping_and_variant_calling  → variant calls (VCF)
        │
        └── 04_genome_assembly_and_annotation    → assembly + gene annotation
                    │
                    ▼
        05_comparative_genomics_and_typing
        (ANI, MLST, AMR, plasmids, virulence)
                    │
                    ▼
        06_pangenome_and_phylogenomics
        (pan-genome, core-genome tree)
                    │
                    ▼
        07_functional_annotation_and_metabolic_analysis
        (orthology, GO, KEGG, COG, CAZymes)
                    │
                    ▼
        08_amr_and_virulence_visualization
        (final publication-style figures)

Raw reads (16S rRNA amplicon)
        │  09_metagenomics_amplicon_16s
        ▼
QIIME2/DADA2 ASVs → phyloseq taxonomy & diversity → ANCOM-BC2 differential abundance
```

## Tools & technologies

| Category | Tools |
|---|---|
| Environment | Conda, Bioconda |
| QC & Trimming | FastQC, MultiQC, Trimmomatic |
| Data retrieval | SRA Toolkit, NCBI Datasets CLI |
| Mapping & Variants | BWA, SAMtools, FreeBayes, bcftools, IGV |
| Assembly & Annotation | SPAdes, QUAST, CheckM, Prokka |
| Comparative Genomics | FastANI, MLST (PubMLST), abricate, RGI, MOB-suite, seqkit |
| Pan-genome & Phylogenetics | Panaroo, MAFFT, IQ-TREE 2, iTOL |
| Functional Annotation | eggNOG-mapper, dbCAN3 |
| Amplicon Metagenomics | QIIME 2, cutadapt, DADA2, SILVA 138.2, phyloseq, DECIPHER, vegan, ANCOM-BC2 |
| Visualization | R (tidyverse, ggplot2, ComplexHeatmap, ggalluvial, circlize, ggtree, ggforce, patchwork) |

## About the internship

6-Month Internship on Tools and Techniques in Bioinformatics (Level 2),
covering NGS fundamentals, quality control, reference-based analysis,
bacterial and eukaryotic genome assembly/annotation, amplicon (16S rRNA)
and shotgun metagenomics, functional metagenomics, and applied microbiome
analysis across human, animal, and environmental contexts - culminating in
a 3-month independent research project. See [`docs/syllabus.md`](docs/syllabus.md)
for the full curriculum and how it maps onto this repository.

## Author

**Akib Hasan**
Bioinformatics trainee | Genomics & Microbiome Data Analysis

---
*This repository is actively updated as the internship's research project
and further coursework progress.*
