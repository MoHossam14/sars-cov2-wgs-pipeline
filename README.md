# SARS-CoV-2 WGS Variant Calling Pipeline (Real Illumina MiSeq Data)

End-to-end viral whole-genome sequencing (WGS) workflow executed on real paired-end Illumina MiSeq reads (`CV1537`) from the open ACEGID Zenodo dataset (`10.5281/zenodo.5189263`), aligned against the Wuhan-Hu-1 reference genome (`MN908947.3`, 29,903 bp) from ENA.

## Workflow Summary
1. **Integrity Check:** Verified MD5 checksums and sequence stats with `seqkit stats`.
2. **QC & Trimming:** `FastQC` (before/after) and `fastp` (`--detect_adapter_for_pe`, `Q >= 20`, `length >= 35`).
3. **Alignment & Coverage:** `bwa mem` + `samtools sort/index/flagstat/depth`.
4. **Haploid Variant Calling:** `bcftools mpileup` + `bcftools call -mv --ploidy 1`, soft-filtered at `QUAL >= 30` and `DP >= 10`.
5. **Visualization:** Genome-wide sequencing depth and PASS SNP positions (`scripts/plot_coverage.py`).

## Key Results (`CV1537`)
- **Raw reads:** 34,476 total (17,238 paired-end reads; 6,189,371 bases; Q20: 94.49%, Q30: 92.89%, GC: 38.28%).
- **Cleaned reads:** 33,334 retained (96.7%; 5,997,718 bases; Q20: 95.71%, Q30: 94.31%; 10,708 adapter bases trimmed).
- **Alignment:** 33,284 properly paired reads (99.85%).
- **Coverage:** Mean depth **200.3x** (median 175.0x, max 797x); **99.74%** >= 1x, **97.70%** >= 10x.
- **High-confidence variants:** **10 PASS SNPs**, **0 PASS Indels**.

<img src="results/coverage_and_variants_R.png" width="760" />

## Detected High-Confidence SNPs (`FILTER=PASS`)
| POS | REF | ALT | QUAL | DP | Notable Hallmark |
|---:|:---:|:---:|---:|---:|---|
| 3037 | C | T | 225.417 | 240 | ORF1ab clade B.1 marker |
| 3768 | C | T | 225.417 | 93 | — |
| 14408 | C | T | 225.417 | 242 | RdRp (ORF1b) clade B.1 marker |
| 23403 | A | G | 228.409 | 217 | Spike D614G |
| 23587 | G | C | 225.417 | 227 | — |
| 27737 | C | T | 225.417 | 12 | — |
| 27997 | A | G | 225.417 | 197 | — |
| 28881 | G | A | 225.417 | 36 | N R203K / G204R (GGG>AAC) |
| 28882 | G | A | 225.417 | 36 | N R203K / G204R (GGG>AAC) |
| 28883 | G | C | 225.417 | 36 | N R203K / G204R (GGG>AAC) |

## Reproducibility
Run `bash scripts/run_pipeline.sh` inside the `bioinfo` conda environment (`seqkit`, `fastqc`, `fastp`, `bwa`, `samtools`, `bcftools`, `python3`, `pandas`, `matplotlib`).

## Data Sources
- Reads: Olawoye, I. (2021). *SARS-CoV-2 raw fastq files* (CC-BY-4.0), Zenodo DOI: https://doi.org/10.5281/zenodo.5189263
- Reference: `MN908947.3` via ENA: https://www.ebi.ac.uk/ena/browser/api/fasta/MN908947.3?download=true
