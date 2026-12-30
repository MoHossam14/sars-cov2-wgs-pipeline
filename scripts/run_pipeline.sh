#!/usr/bin/env bash
set -euo pipefail

# 1. QC and trimming
fastqc --outdir qc/before data/raw/CV1537_R1.fastq.gz data/raw/CV1537_R2.fastq.gz
fastp -i data/raw/CV1537_R1.fastq.gz -I data/raw/CV1537_R2.fastq.gz \
  -o data/clean/CV1537_R1.clean.fastq.gz -O data/clean/CV1537_R2.clean.fastq.gz \
  --detect_adapter_for_pe --qualified_quality_phred 20 --length_required 35 \
  --html qc/fastp_report.html --json qc/fastp_report.json
fastqc --outdir qc/after data/clean/CV1537_R1.clean.fastq.gz data/clean/CV1537_R2.clean.fastq.gz

# 2. Indexing and alignment
bwa index data/ref/MN908947.3.fasta
samtools faidx data/ref/MN908947.3.fasta
bwa mem -t 4 data/ref/MN908947.3.fasta \
  data/clean/CV1537_R1.clean.fastq.gz data/clean/CV1537_R2.clean.fastq.gz \
  | samtools sort -@ 4 -o results/bam/CV1537.sorted.bam
samtools index results/bam/CV1537.sorted.bam
samtools flagstat results/bam/CV1537.sorted.bam > results/flagstat.txt
samtools depth -a results/bam/CV1537.sorted.bam > results/depth.tsv

# 3. Haploid viral variant calling and filtering
bcftools mpileup -Ou -f data/ref/MN908947.3.fasta results/bam/CV1537.sorted.bam \
  -a FORMAT/DP,FORMAT/AD \
  | bcftools call -mv --ploidy 1 -Ov -o results/variants/CV1537.raw.vcf
bcftools filter -s LowQual -e 'QUAL < 30 || INFO/DP < 10' \
  results/variants/CV1537.raw.vcf -Ov -o results/variants/CV1537.filtered.vcf

# 4. Visualization
python3 scripts/plot_coverage.py
