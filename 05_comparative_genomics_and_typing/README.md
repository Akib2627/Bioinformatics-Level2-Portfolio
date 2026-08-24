# 05 - Comparative Genomics & Typing

**Syllabus reference:** Module 4, Class 10 (Basic Genome Analysis: Whole
Genome Identification, Antibiotic Resistance Gene Detection, Mobile Genetic
Elements, Virulence).

Characterises an assembled, annotated genome: species-level identity,
sequence type, resistance genes, plasmids, mobile elements and virulence
factors.

| File | Description |
|---|---|
| [`average_nucleotide_identity_fastani.sh`](average_nucleotide_identity_fastani.sh) | Pairwise Average Nucleotide Identity (ANI) with FastANI for species-level relatedness. |
| [`mlst_bacterial_typing.sh`](mlst_bacterial_typing.sh) | Multi-Locus Sequence Typing against PubMLST allele schemes. |
| [`amr_gene_detection_abricate_rgi.sh`](amr_gene_detection_abricate_rgi.sh) | Screen for antimicrobial resistance genes with abricate (CARD database) or the RGI web tool. |
| [`plasmid_analysis_mobsuite.sh`](plasmid_analysis_mobsuite.sh) | Reconstruct and classify plasmids with MOB-suite. |
| [`plasmid_chromosome_separation_seqkit.sh`](plasmid_chromosome_separation_seqkit.sh) | Split a hybrid assembly into chromosome/plasmid FASTA files with clean, submission-ready headers. |
| [`mobile_genetic_elements_and_prophage_detection.md`](mobile_genetic_elements_and_prophage_detection.md) | Web-tool workflow for IS elements, genomic islands (IslandViewer) and prophages (PHASTEST). |
| [`virulence_factor_identification.md`](virulence_factor_identification.md) | Web-tool workflow for virulence gene screening (VFanalyzer / VFDB). |

Results from this module (AMR gene tables, virulence factor tables) are
visualized in `../08_amr_and_virulence_visualization/`.
