# 04 - Bacterial Genome Assembly & Annotation

**Syllabus reference:** Module 4, Class 09 (Genome Assembly & Annotation).

Assembles bacterial genomes de novo from short (and optionally long) reads,
checks assembly quality, and annotates genes/CDS/tRNAs/rRNAs.

| File | Description |
|---|---|
| [`genome_assembly_spades.sh`](genome_assembly_spades.sh) | De novo assembly with SPAdes (paired-end, single-end, or hybrid Illumina + Nanopore). |
| [`assembly_quality_quast_checkm.sh`](assembly_quality_quast_checkm.sh) | Evaluate assembly quality with QUAST (N50, L50, contigs vs. scaffolds, misassemblies vs. a reference). |
| [`genome_annotation_prokka.sh`](genome_annotation_prokka.sh) | Annotate genes, CDS, tRNAs and rRNAs with Prokka. |

## Workflow

```
raw reads --> genome_assembly_spades.sh --> contigs.fasta
                                                |
                        +-----------------------+-----------------------+
                        v                                               v
        assembly_quality_quast_checkm.sh                genome_annotation_prokka.sh
              (QUAST report)                              (annotation_output/)
```

Assembly quality is cross-checked against CheckM completeness/contamination
scores (see `../02_data_acquisition_and_qc/download_ncbi_genome_assemblies.sh`).
