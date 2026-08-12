# Bioinfo First Project - Genomics Workflow

A comprehensive bioinformatics pipeline for genomic data analysis and processing.

## Table of Contents
- [Overview](#overview)
- [Features](#features)
- [Installation](#installation)
- [Genomics Workflow](#genomics-workflow)
- [Workflow Stages](#workflow-stages)
- [Usage](#usage)
- [Project Structure](#project-structure)
- [Requirements](#requirements)
- [Contributing](#contributing)
- [License](#license)

## Overview

This project provides a complete Genomics workflow for analyzing DNA sequencing data. It includes quality control, sequence alignment, variant calling, and annotation steps to process raw genomic data from start to finish.

## Features

- **Quality Control (QC)**: Assess sequencing data quality using FastQC
- **Read Trimming**: Remove low-quality bases and adapters
- **Alignment**: Map reads to reference genome using BWA/Bowtie2
- **Variant Calling**: Identify genetic variants using GATK/SAMtools
- **Annotation**: Annotate variants with functional information
- **Visualization**: Generate plots and reports for data interpretation
- **Reproducibility**: Containerized environment for consistent results

## Installation

### Prerequisites

```bash
# System requirements
- Linux/Mac/Windows (WSL)
- Python 3.8+
- 8GB RAM minimum
- 50GB storage (for reference genomes)
```

### Setup

```bash
# Clone repository
git clone <repository-url>
cd bioinfo_first_project

# Create virtual environment
python -m venv venv
source venv/bin/activate  # On Windows: venv\Scripts\activate

# Install dependencies
pip install -r requirements.txt
```

## Genomics Workflow

The Genomics workflow is a comprehensive pipeline that processes raw sequencing data through multiple stages:

```
Raw FASTQ Files
     ↓
Quality Assessment (FastQC)
     ↓
Read Trimming (Trimmomatic)
     ↓
Reference Genome Alignment (BWA/Bowtie2)
     ↓
BAM Processing (Sorting & Indexing)
     ↓
Duplicate Removal (Picard)
     ↓
Variant Calling (GATK/SAMtools)
     ↓
Variant Filtering
     ↓
Variant Annotation (VEP/SnpEff)
     ↓
Quality Report & Visualization
     ↓
Final Results (VCF, Annotations)
```

## Workflow Stages

### 1. Quality Control (QC)
- **Tool**: FastQC
- **Input**: Raw FASTQ files
- **Output**: QC reports (HTML)
- **Purpose**: Assess sequencing quality, identify issues

```bash
# Example QC command
fastqc input.fastq -o results/qc/
```

### 2. Read Trimming
- **Tool**: Trimmomatic
- **Input**: Raw FASTQ files
- **Output**: Trimmed FASTQ files
- **Purpose**: Remove adapters, low-quality bases

```bash
# Trimming parameters
ILLUMINACLIP:adapters.fa:2:30:10
LEADING:3 TRAILING:3
SLIDINGWINDOW:4:15
MINLEN:36
```

### 3. Reference Genome Alignment
- **Tool**: BWA (Burrows-Wheeler Aligner)
- **Input**: Trimmed FASTQ files, Reference genome (FASTA)
- **Output**: SAM/BAM files
- **Purpose**: Map reads to reference genome

```bash
# Indexing reference genome
bwa index reference.fa

# Alignment command
bwa mem reference.fa reads_1.fastq reads_2.fastq > aligned.sam
```

### 4. BAM Processing
- **Tool**: SAMtools
- **Input**: SAM files
- **Output**: Sorted BAM files with indices
- **Purpose**: Convert, sort, and index alignment files

```bash
# Convert SAM to BAM
samtools view -b -S aligned.sam > aligned.bam

# Sort BAM file
samtools sort aligned.bam > aligned.sorted.bam

# Index BAM file
samtools index aligned.sorted.bam
```

### 5. Duplicate Removal
- **Tool**: Picard
- **Input**: Sorted BAM files
- **Output**: BAM files without duplicates
- **Purpose**: Remove PCR duplicates

```bash
# Remove duplicates
picard MarkDuplicates \
  INPUT=aligned.sorted.bam \
  OUTPUT=aligned.dedup.bam \
  METRICS_FILE=metrics.txt
```

### 6. Variant Calling
- **Tool**: GATK / SAMtools
- **Input**: BAM files, Reference genome
- **Output**: VCF (Variant Call Format) files
- **Purpose**: Identify genetic variants (SNPs, indels)

```bash
# Variant calling with GATK
gatk HaplotypeCaller \
  -R reference.fa \
  -I aligned.dedup.bam \
  -O variants.vcf

# Alternative: SAMtools variant calling
samtools mpileup -uf reference.fa aligned.dedup.bam | bcftools call -mv > variants.vcf
```

### 7. Variant Filtering
- **Tool**: Custom filters using VCFtools
- **Input**: Raw VCF files
- **Output**: Filtered VCF files
- **Purpose**: Remove low-confidence variants

```bash
# Filter variants by quality
vcftools --vcf variants.vcf \
  --minQ 30 \
  --recode --recode-INFO-all \
  --out variants.filtered
```

### 8. Variant Annotation
- **Tool**: VEP (Variant Effect Predictor) or SnpEff
- **Input**: Filtered VCF files
- **Output**: Annotated VCF files
- **Purpose**: Add functional information to variants

```bash
# Annotation with VEP
vep --input_file variants.vcf \
  --output_file variants.annotated.vcf \
  --format vcf --vcf \
  --assembly GRCh38
```

### 9. Quality Report & Visualization
- **Tool**: Custom scripts, IGV, R/Python
- **Input**: Analysis results
- **Output**: Reports, plots, summaries
- **Purpose**: Present findings in interpretable format

## Usage

### Running the Complete Workflow

```bash
# Make workflow script executable
chmod +x workflow.py

# Run the entire pipeline
python workflow.py --input raw_data/ \
                   --output results/ \
                   --reference hg38.fa \
                   --threads 8

# Run specific stages
python workflow.py --input raw_data/ \
                   --output results/ \
                   --stage alignment \
                   --threads 8
```

### Input File Format

- **FASTQ files**: Raw sequencing data
  - Naming convention: `sample_R1.fastq`, `sample_R2.fastq`
  - Should be in `raw_data/` directory

- **Reference Genome**: FASTA format
  - Indexed with BWA or Bowtie2
  - Should include chromosome coordinates

### Output Files

```
results/
├── 01_qc/
│   ├── sample_fastqc.html
│   └── sample_fastqc.zip
├── 02_trimmed/
│   ├── sample_R1.paired.fastq
│   └── sample_R2.paired.fastq
├── 03_alignment/
│   ├── sample.bam
│   └── sample.bam.bai
├── 04_variants/
│   ├── variants.vcf
│   └── variants.annotated.vcf
└── 05_reports/
    ├── summary_report.html
    └── variants_summary.txt
```

## Project Structure

```
bioinfo_first_project/
├── README.md                 # This file
├── LICENSE                   # Project license
├── workflow.py              # Main workflow script
├── requirements.txt         # Python dependencies
├── config/
│   ├── pipeline_config.yaml # Pipeline configuration
│   └── reference_genomes/   # Reference genome files
├── scripts/
│   ├── qc.py               # Quality control scripts
│   ├── trimming.py         # Trimming scripts
│   ├── alignment.py        # Alignment scripts
│   ├── variant_calling.py  # Variant calling scripts
│   ├── annotation.py       # Annotation scripts
│   └── visualization.py    # Visualization scripts
├── data/
│   ├── raw_data/           # Input FASTQ files
│   └── reference/          # Reference genomes
├── results/                 # Output directory
└── tests/
    ├── test_workflow.py    # Unit tests
    └── sample_data/        # Test data
```

## Requirements

### System Tools
- FastQC v0.11+
- Trimmomatic v0.39+
- BWA v0.7.17+
- SAMtools v1.11+
- Picard v2.23+
- GATK v4.1+
- VCFtools v0.1.16+
- VEP/SnpEff for annotation

### Python Packages
```
biopython>=1.78
pysam>=0.15
pandas>=1.1
numpy>=1.19
matplotlib>=3.3
seaborn>=0.11
```

## Contributing

We welcome contributions! Please follow these steps:

1. Fork the repository
2. Create a feature branch (`git checkout -b feature/improvement`)
3. Make your changes
4. Add tests for new functionality
5. Commit changes (`git commit -am 'Add improvement'`)
6. Push to branch (`git push origin feature/improvement`)
7. Open a Pull Request

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

---

**Questions or Issues?** Please open an issue on GitHub or contact the development team.

**Last Updated**: 2026-08-12
