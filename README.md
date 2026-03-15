# Mini-Bioinformatics Pipeline: Long-Read QC & Reporting

A reproducible Snakemake pipeline for quality control analysis of Oxford Nanopore long-read sequencing data.

## Overview

This pipeline takes raw FASTQ files from long-read sequencing and performs:
1. **Automated QC** using [NanoPlot](https://github.com/wdecoster/NanoPlot) — a tool designed specifically for long-read data
2. **Per-read metric calculation** — read length, GC content (%), and mean Phred quality score
3. **Distribution visualizations** — publication-quality plots with overlaid summary statistics

## Project Structure

```
Biostat_case/
├── barcode77.fastq              # Raw input data
├── Snakefile                     # Pipeline definition (3 rules)
├── config.yaml                   # Pipeline configuration
├── environment.yml               # Conda environment specification
├── README.md                     # This file
├── scripts/
│   ├── calculate_read_stats.py   # Per-read QC metrics → CSV
│   └── visualize_stats.py        # Distribution plots with summary stats
└── results/                      # Pipeline outputs (generated at runtime)
    ├── nanoplot/                  #   NanoPlot HTML report & plots
    ├── read_stats.csv             #   Per-read metrics (CSV)
    └── plots/                     #   Visualization PNGs
```

## Prerequisites

- [Conda](https://docs.conda.io/en/latest/miniconda.html) or [Mamba](https://mamba.readthedocs.io/) (recommended for faster installs)

## Setup & Running

### 1. Clone the Repository

```bash
git clone https://github.com/batuhnctlkaya/Biostat_case.git
cd Biostat_case
```

### 2. Create the Conda Environment

```bash
# Using conda
conda env create -f environment.yml

# Or using mamba (faster)
mamba env create -f environment.yml
```

### 3. Activate the Environment

```bash
conda activate biostat_case
```

### 4. Run the Pipeline

```bash
snakemake --cores 4
```

This will execute three steps:
1. `nanoplot_qc` — Generate comprehensive QC report
2. `calculate_stats` — Compute per-read metrics → `results/read_stats.csv`
3. `visualize` — Create distribution plots → `results/plots/`

### 5. View Results

- **NanoPlot report**: Open `results/nanoplot/NanoPlot-report.html` in a browser
- **Per-read metrics**: `results/read_stats.csv`
- **Distribution plots**: `results/plots/`

## Output Descriptions

| File | Description |
|------|-------------|
| `results/read_stats.csv` | CSV with columns: `read_id`, `read_length`, `gc_content`, `mean_quality` |
| `results/plots/read_length_distribution.png` | Histogram of read lengths (log-scale x-axis) with mean, median, N50 |
| `results/plots/gc_content_distribution.png` | Histogram of GC content with mean and median |
| `results/plots/quality_score_distribution.png` | Histogram of mean Phred scores with Q10/Q20 thresholds |
| `results/nanoplot/NanoPlot-report.html` | Full NanoPlot interactive QC report |

## Results Summary

The pipeline was run on `barcode77.fastq` containing **81,011 reads** from an Oxford Nanopore R10.4.1 flow cell (HAC basecalling). Key statistics:

| Metric | Mean | Median | Std Dev | Min | Max |
|--------|------|--------|---------|-----|-----|
| Read Length (bp) | 1,038 | 547 | 2,996 | 86 | 686,155 |
| GC Content (%) | 53.0 | 53.5 | 7.1 | 15.0 | 73.4 |
| Mean Quality (Phred) | Q17.9 | Q17.3 | 8.3 | Q2.8 | Q38.8 |

- **N50**: 1,761 bp
- **≥ Q10**: 77.8% of reads
- **≥ Q20**: 41.2% of reads

---

## Email to Professor Kılıç

**Subject: Sequencing QC Results — barcode77**

Dear Professor Kılıç,

I've completed the quality control analysis on the sequencing data you sent from the recent Nanopore run (barcode77). Here is a summary of what I found:

### What I Did
I built an automated pipeline that examines every individual read in your sequencing data. For each read, I measured three things:
- **How long it is** (read length) — longer reads are generally better for downstream analysis
- **GC content** — the proportion of G and C bases, which should be consistent and match what we expect for your organism
- **Quality score** — a measure of how confident the sequencer is about each base call (higher is better)

I also ran NanoPlot, a widely-used quality control tool specifically designed for long-read sequencing data, which provides a comprehensive interactive HTML report.

### What the Data Looks Like
Your dataset contains **81,011 reads** from the R10.4.1 flow cell using the high-accuracy (HAC) basecalling model.

- **Read lengths**: Most reads fall in the 200–2,000 bp range, with some ultra-long reads reaching up to 686 kb. The N50 — the length at which half of all sequenced bases are in reads at least this long — is **1,761 bp**, which is typical for this type of data.
- **GC content** is centered at **53%** with a clean, unimodal (single-peak) distribution. This is a good sign — it indicates the sample is not contaminated with DNA from unrelated organisms.
- **Quality scores**: The mean quality is **Q17.9** (roughly 98.4% per-base accuracy). However, the quality distribution shows a **bimodal pattern** — there are two groups of reads: a lower-quality group (Q5–12) and a higher-quality group (Q20–30). This is not uncommon in Nanopore runs and likely reflects differences in read length and pore performance during the run. About **77.8%** of reads pass Q10 (90% accuracy) and **41.2%** pass Q20 (99% accuracy).

### Recommendation
Overall, the data quality is suitable for downstream analysis. I would recommend:

1. **Filtering lower quality reads** before alignment — removing reads below Q10 would eliminate ~22% of reads but significantly improve alignment accuracy. I can apply this filtering for you.
2. **Proceed with alignment** against your reference genome using the filtered reads.
3. If you need even higher accuracy for sensitive applications like variant calling, we could re-basecall the raw signal data with the **super-accuracy (SUP)** model, which is slower but produces better quality scores.

I've attached the distribution plots and the full NanoPlot report for your reference. Please let me know if you have any questions or if you'd like me to proceed with the next steps.

Best regards,
Batuhan Çatalkaya

---

## License

This project is created as a case study for bioinformatics pipeline development.
