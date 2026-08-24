# 02 - Data Acquisition & Quality Control

**Syllabus reference:** Module 1, Class 02 (Data Acquisition & Formats) and
Module 2, Classes 05-06 (Quality Control & Pre-processing).

Covers pulling raw sequencing data and reference assemblies into the
pipeline, and preparing reads for downstream analysis.

| File | Description |
|---|---|
| [`download_ncbi_genome_assemblies.sh`](download_ncbi_genome_assemblies.sh) | Download reference/assembly genomes from NCBI (web or `ncbi-datasets-cli`) and assess completeness/contamination with CheckM. |
| [`download_sra_reads.sh`](download_sra_reads.sh) | Download raw reads from the NCBI Sequence Read Archive (SRA) and convert to FASTQ with `prefetch` / `fastq-dump`. |
| [`fastqc_quality_check.sh`](fastqc_quality_check.sh) | Run FastQC for a visual quality inspection (per-base quality, GC content, adapter content). |
| [`trimmomatic_read_trimming.sh`](trimmomatic_read_trimming.sh) | Adapter removal and quality trimming with Trimmomatic; re-run FastQC afterwards to confirm improvement. |

## Typical workflow

```
download_sra_reads.sh  -->  fastqc_quality_check.sh  -->  trimmomatic_read_trimming.sh  -->  fastqc_quality_check.sh (again, on trimmed reads)
```

Reference genomes for downstream mapping/comparison are pulled separately
with `download_ncbi_genome_assemblies.sh`.
