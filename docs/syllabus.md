# Course Syllabus - 6-Month Internship on Tools and Techniques in Bioinformatics (Level 2)

This repository documents the practical scripts and workflows built while
completing this internship. The table below summarises the full curriculum;
each module links to the corresponding folder in this repository where a
hands-on script or workflow exists.

| Module | Topic | Classes | Repository folder |
|---|---|---|---|
| 1 | Foundations of Bioinformatics & Linux Environment | 01-04 | [`01_environment_setup`](../01_environment_setup), [`02_data_acquisition_and_qc`](../02_data_acquisition_and_qc) |
| 2 | Quality Control & Pre-processing (Universal) | 05-06 | [`02_data_acquisition_and_qc`](../02_data_acquisition_and_qc) |
| 3 | Reference-Based Mapping & Variant Calling | 07-08 | [`03_read_mapping_and_variant_calling`](../03_read_mapping_and_variant_calling) |
| 4 | Bacterial Genome Assembly & Annotation | 09-11 | [`04_genome_assembly_and_annotation`](../04_genome_assembly_and_annotation), [`05_comparative_genomics_and_typing`](../05_comparative_genomics_and_typing), [`06_pangenome_and_phylogenomics`](../06_pangenome_and_phylogenomics) |
| 5 | Animal Genome Assembly & Annotation | 12-13 | *(eukaryotic assembly - covered in class, practicals in progress)* |
| 6 | Metagenomics Part 1: Amplicon (16S rRNA) | 14-16 | [`09_metagenomics_amplicon_16s`](../09_metagenomics_amplicon_16s) |
| 7 | Metagenomics Part 2: Shotgun (Assembly & Binning) | 17-20 | *(covered in class, practicals in progress)* |
| 8 | Taxonomic Assignments & Functional Metagenomics | 21-22 | [`07_functional_annotation_and_metabolic_analysis`](../07_functional_annotation_and_metabolic_analysis) |
| 9 | Applied Microbiome Analysis (Human, Animal & Environment) | 23-24 | [`08_amr_and_virulence_visualization`](../08_amr_and_virulence_visualization) |
| 10 | Research Project & Career Guidelines | 25-36 | 3-month independent research project (see main README) |

## Full class-by-class breakdown

### Module 1: Foundations of Bioinformatics & Linux Environment
- **Class 01** - Introduction to Genome Sequencing: sequencing basics, techniques & platforms, key concepts, full NGS workflow.
- **Class 02** - Data Acquisition & Formats: FASTQ, FASTA, GFF, BAM, VCF; Phred quality scores; NGS data platforms.
- **Class 03** - Environment Setup (Ubuntu/WSL): Linux basics, Galaxy vs. local command line, Conda/Bioconda setup.
- **Class 04** - Linux Command Line Mastery: essential commands, file permissions, shell scripting basics.

### Module 2: Quality Control & Pre-processing (Universal)
- **Class 05** - Quality Control (QC): FastQC, MultiQC, interpreting GC content/adapter content/per-base quality.
- **Class 06** - Trimming/Pre-Processing: adapter removal & quality trimming (Trimmomatic/Cutadapt), re-QC.

### Module 3: Reference-Based Mapping & Variant Calling
- **Class 07** - Read Mapping: BWA indexing, BWA-MEM/Bowtie2 alignment, sorting/indexing/MarkDuplicates, BAM visualisation in IGV.
- **Class 08** - Variant Calling (SNPs & Indels) & Visualization: GATK HaplotypeCaller/FreeBayes, raw VCF generation, IGV variant visualisation.

### Module 4: Bacterial Genome Assembly & Annotation
- **Class 09** - Genome Assembly & Annotation: SPAdes/Unicycler assembly, QUAST evaluation (N50/L50), Prokka annotation.
- **Class 10** - Basic Genome Analysis: whole genome identification, AMR gene detection, mobile genetic element characterisation, figure generation.
- **Class 11** - Pan-Genome Analysis: pan-genome concepts, dataset preparation, tools/pipelines, linking pan-genome to AMR/virulence, visualisation.

### Module 5: Animal Genome Assembly & Annotation
- **Class 12** - Eukaryotic Genome Assembly: pre-assembly checks, chromosome-level scaffolding, heterozygosity/repeats, assembly evaluation.
- **Class 13** - Eukaryotic Genome Annotation: repeat masking (RepeatMasker), structural annotation (BRAKER/MAKER), exons/introns/UTRs.

### Module 6: Metagenomics Part 1 - Amplicon (16S rRNA)
- **Class 14** - Intro to Metagenomics & QIIME2: 16S vs. shotgun, QIIME2 setup, importing `.qza` artifacts.
- **Class 15** - Denoising & ASV Generation: OTUs vs. ASVs, DADA2 denoising.
- **Class 16** - Taxonomy Assignment and Diversity Analysis: Naive Bayes classifiers, taxa bar plots, alpha/beta diversity, PCoA/Emperor plots.

### Module 7: Metagenomics Part 2 - Shotgun (Assembly & Binning)
- **Class 17** - Shotgun QC & Human Removal: host DNA removal, metagenome-specific quality filtering.
- **Class 18** - Metagenomic Assembly: MEGAHIT/MetaSPAdes, meta-assembly statistics.
- **Class 19** - Genome Binning (MAGs): tetranucleotide frequency & coverage-based binning.
- **Class 20** - Refinement & Quality of Bins: completeness/contamination assessment, dereplication (dRep).

### Module 8: Taxonomic Assignments & Functional Metagenomics
- **Class 21** - Taxonomic Assignment of MAGs: limitations of 16S-based taxonomy, phylogenetic placement of novel organisms.
- **Class 22** - Functional Annotation (Community Level) & Pathway Analysis: gene prediction (Prodigal), COG/KEGG, ARGs, metabolic reconstruction, pathway completeness.

### Module 9: Applied Microbiome Analysis (Human, Animal & Environment)
- **Class 23** - Host-Associated Microbiomes: human gut dysbiosis/biomarkers, clinical metagenomics, animal/livestock microbiomes, longitudinal analysis.
- **Class 24** - Environmental Microbiomes & One Health: soil/plant microbiomes, aquatic/marine viromes and eDNA, One Health pathogen tracking, AMR/resistome surveillance.

### Module 10: Research Project & Career Guidelines
- **Classes 25-36** - 3-month independent research project: topic selection (NGS/Metagenomics), scientific paper writing guidelines.

---
*Source: "6 Month Internship On Tools and Techniques in Bioinformatics (Level-2)" syllabus, SAWN Bioinformatics Ltd.*
