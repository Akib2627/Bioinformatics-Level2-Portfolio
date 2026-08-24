# 03 - Reference-Based Mapping & Variant Calling

**Syllabus reference:** Module 3, Classes 07-08 (Read Mapping / Variant
Calling & Visualization).

Aligns cleaned reads to a reference genome and calls SNPs/indels.

| File | Description |
|---|---|
| [`read_mapping_bwa_samtools.sh`](read_mapping_bwa_samtools.sh) | Index the reference, align reads with BWA-MEM, sort/index the BAM with SAMtools, and inspect it in IGV. |
| [`variant_calling_freebayes_bcftools.sh`](variant_calling_freebayes_bcftools.sh) | Call variants with FreeBayes, then filter/annotate/summarise the VCF with bcftools. |

## Workflow

```
reference.fasta + R1.fastq/R2.fastq
        |  (read_mapping_bwa_samtools.sh)
        v
aligned_reads_sorted.bam
        |  (variant_calling_freebayes_bcftools.sh)
        v
variants.vcf --> high_quality.vcf / stats.txt / variants_summary.csv
```
