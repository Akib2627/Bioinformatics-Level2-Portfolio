# Mobile Genetic Elements, Genomic Islands & Prophage Identification

Module 4 - Basic Genome Analysis (Mobile Genetic Elements characterisation).
These steps use web-based tools rather than the command line, so they are
documented here as a workflow reference instead of a shell script.

## Mobile genetic element detection

1. Visit [MobileElementFinder](https://cge.food.dtu.dk/services/MobileElementFinder/).
2. Upload the assembly (FASTA) and run the analysis to detect insertion
   sequences (IS elements), transposons, and other mobile elements.

## Genomic island detection

1. Extract the complete genome sequence first (see
   `plasmid_chromosome_separation_seqkit.sh`), then annotate it with Prokka
   (see `../04_genome_assembly_and_annotation/genome_annotation_prokka.sh`)
   to obtain a `.gbk` file.
2. Visit [IslandViewer 4](https://www.pathogenomics.sfu.ca/islandviewer/upload/).
3. Upload the `.gbk` file to detect genomic islands and their
   associated AMR/virulence gene content.

## Prophage identification

1. Visit [PHASTEST](https://phastest.ca/submissions/new) and submit the
   genome assembly to identify intact, questionable, and incomplete
   prophage regions.

---
*See also: `virulence_factor_identification.md` for the related VFanalyzer
web workflow, and `amr_gene_detection_abricate_rgi.sh` for AMR gene
screening that is often cross-referenced against MGE/genomic-island
locations to flag mobile AMR genes.*
