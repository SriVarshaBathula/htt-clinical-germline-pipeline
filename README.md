# HTT Clinical Germline Variant Calling & Triage Pipeline

A reproducible **Nextflow** workflow for targeted germline variant calling, ClinVar annotation, and ACMG/AMP-inspired clinical triage across the human *HTT* locus (GRCh38, `chr4:3,074,000–3,246,000`).

## 1. Project Overview

This pipeline processes paired-end sequencing reads (FASTQ) through quality control, read alignment, variant calling, variant normalization and filtering, ClinVar annotation, and Python-based clinical tiering.

### Workflow Stages

1. **Quality Control and Trimming – fastp**
   - Filters low-quality reads and bases.
   - Generates trimmed paired-end FASTQ files.
   - Produces JSON and HTML QC reports.

2. **Alignment, Variant Calling and Filtering – BWA, Samtools and BCFtools**
   - Aligns paired-end reads to GRCh38 chromosome 4.
   - Performs variant calling using `bcftools mpileup` and `bcftools call -mv`.
   - Splits multiallelic sites and normalizes indels using `bcftools norm -m -any`.
   - Filters variants using `QUAL>=20 && INFO/DP>=5`.

3. **ClinVar Annotation and Clinical Triage – BCFtools and Python**
   - Annotates variants against a regional ClinVar VCF slice.
   - Extracts `INFO/CLNSIG`, `INFO/CLNDN`, `INFO/GENEINFO`, and `INFO/RS`.
   - Classifies variants into clinical triage tiers.
   - Generates per-sample triage tables and comparative summary outputs.

---

## 2. Prerequisites and Installation

The pipeline orchestrates existing bioinformatics command-line tools. Software and reference databases must be installed or prepared separately.

### Required Tools

- Nextflow (`>=24.x` / `26.x`)
- `fastp`
- BWA
- Samtools
- BCFtools (with HTSlib, Tabix, and BGzip)
- Python 3 (standard library: `sys`, `csv`)

### Conda Environment Setup

```bash
conda create -n germline_env -c bioconda -c conda-forge nextflow fastp bwa samtools bcftools htslib python=3.11

conda activate germline_env
```

---

## 3. Reference and Database Setup

Reference and database files are excluded from Git and must be downloaded and indexed locally inside `ref/`.

### Download GRCh38 Chromosome 4 Reference

```bash
mkdir -p ref && cd ref

wget https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr4.fa.gz

gunzip chr4.fa.gz

samtools faidx chr4.fa
bwa index chr4.fa
```

### Download ClinVar GRCh38 VCF

```bash
wget https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz

wget https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz.tbi
```

### Extract the HTT Locus

Extract ClinVar variants corresponding to the *HTT* region (`4:3,074,000–3,246,000`) and rename the contig from `4` to `chr4`.

```bash
echo "4 chr4" > chr_rename.txt

bcftools view -r 4:3074000-3246000 clinvar.vcf.gz | \
bcftools annotate --rename-chrs chr_rename.txt -Oz -o clinvar_htt_chr4.vcf.gz

tabix -p vcf clinvar_htt_chr4.vcf.gz

cd ..
```

---

## 4. Running the Pipeline

Place paired-end FASTQ files inside `data/` (excluded from Git):

- `normal_R1.fastq.gz`
- `normal_R2.fastq.gz`
- `disease_R1.fastq.gz`
- `disease_R2.fastq.gz`

Run the pipeline from the project root:

```bash
nextflow run main.nf
```

To resume a partially completed execution using Nextflow's cache:

```bash
nextflow run main.nf -resume
```

---

## 5. Repository Structure

```text
.
├── main.nf
├── scripts/
│   └── clinical_report.py
├── results/
│   └── annotated/
│       ├── normal.htt.clinvar.vcf
│       ├── disease.htt.clinvar.vcf
│       ├── normal.htt.triage.tsv
│       ├── disease.htt.triage.tsv
│       └── htt_disease_vs_normal_summary.tsv
└── README.md
```

---

## 6. Clinical Variant Triage Classification

The Python script (`scripts/clinical_report.py`) classifies variants into four clinical triage tiers.

| Tier | Classification | Description |
|---|---|---|
| **Tier 1** | Known Pathogenic / Likely Pathogenic | ClinVar-annotated pathogenic or likely pathogenic variants, excluding conflicting or likely benign labels. |
| **Tier 2** | Known VUS / Conflicting or Novel Indel Candidate | Variants with uncertain significance or conflicting ClinVar interpretations, and novel indels requiring reading-frame and repeat-tract inspection. |
| **Tier 3** | Novel SNV Candidate | Single-nucleotide variants absent from the ClinVar slice requiring missense, synonymous, or splice impact evaluation. |
| **Tier 4** | Benign / Likely Benign | Variants classified as benign or likely benign in ClinVar. |

---

## 7. Scope and Limitations

### Test Data

The `disease` sample reads were synthetically generated to validate variant calling, ClinVar annotation, and clinical triage logic. The `normal` sample reads were not synthetically generated.

### Short-Read and Trinucleotide Repeat Limitation

Standard short-read BWA/BCFtools variant calling detects SNVs and small indels in *HTT*. However, accurate sizing of expanded *HTT* exon 1 `(CAG)n` trinucleotide repeat tracts requires dedicated repeat-expansion callers or long-read/targeted molecular assays.
