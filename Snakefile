"""
Mini-Bioinformatics Pipeline: Long-Read QC & Reporting
======================================================
A Snakemake pipeline that performs quality control on raw
Oxford Nanopore long-read sequencing data.

Usage:
    snakemake --cores 1 --use-conda
"""

import os
import shutil

configfile: "config.yaml"

# Retrieve config values
OUTPUT_DIR = config["output_dir"]

# ── Resolve input FASTQ (plain or gzipped) ────────────────────────────────────
def resolve_fastq(path):
    """
    Check for the FASTQ file at the given path.
    If it doesn't exist, look for compressed (.gz) variants.
    Returns the resolved path or raises an error.
    """
    # 1. Try the exact path from config
    if os.path.isfile(path):
        return path

    # 2. Try appending .gz
    if os.path.isfile(path + ".gz"):
        print(f"NOTE: '{path}' not found, using compressed file '{path}.gz'")
        return path + ".gz"

    # 3. If config path has no extension or .fastq, try .fq / .fq.gz variants
    base, ext = os.path.splitext(path)
    alternatives = []
    if ext in (".fastq", ".fq"):
        alternatives = [base + ".fastq.gz", base + ".fq.gz", base + ".fq", base + ".fastq"]
    else:
        alternatives = [path + ".fastq", path + ".fastq.gz", path + ".fq", path + ".fq.gz"]

    for alt in alternatives:
        if os.path.isfile(alt):
            print(f"NOTE: '{path}' not found, using '{alt}'")
            return alt

    raise FileNotFoundError(
        f"Input FASTQ file not found. Checked:\n"
        f"  - {path}\n"
        f"  - {path}.gz\n"
        f"  - " + "\n  - ".join(alternatives) + "\n"
        f"Update 'input_fastq' in config.yaml to point to your FASTQ file."
    )

INPUT_FASTQ = resolve_fastq(config["input_fastq"])

# Check if NanoPlot is available (requires pysam, which needs Python <= 3.12)
NANOPLOT_AVAILABLE = shutil.which("NanoPlot") is not None

if not NANOPLOT_AVAILABLE:
    print(
        "WARNING: NanoPlot not found. The nanoplot_qc rule will be skipped.\n"
        "         Install via Conda (environment.yml) for full pipeline support."
    )


rule all:
    """
    Target rule requesting all final outputs.
    NanoPlot is included only if the tool is installed.
    """
    input:
        *([f"{OUTPUT_DIR}/nanoplot/NanoPlot-report.html"] if NANOPLOT_AVAILABLE else []),
        f"{OUTPUT_DIR}/read_stats.csv",
        f"{OUTPUT_DIR}/plots/read_length_distribution.png",
        f"{OUTPUT_DIR}/plots/gc_content_distribution.png",
        f"{OUTPUT_DIR}/plots/quality_score_distribution.png",


rule nanoplot_qc:
    """
    Run NanoPlot for comprehensive long-read QC.
    NanoPlot is specifically designed for Oxford Nanopore and PacBio data.
    """
    input:
        fastq=INPUT_FASTQ,
    output:
        report=f"{OUTPUT_DIR}/nanoplot/NanoPlot-report.html",
    params:
        outdir=f"{OUTPUT_DIR}/nanoplot",
    threads: 4
    shell:
        """
        NanoPlot \
            --fastq {input.fastq} \
            --outdir {params.outdir} \
            --threads {threads}
        """


rule calculate_stats:
    """
    Custom Python script to calculate per-read metrics:
    read length, GC content (%), and mean Phred quality score.
    """
    input:
        fastq=INPUT_FASTQ,
    output:
        csv=f"{OUTPUT_DIR}/read_stats.csv",
    shell:
        """
        python scripts/calculate_read_stats.py \
            --input {input.fastq} \
            --output {output.csv}
        """


rule visualize:
    """
    Generate distribution plots for the three key QC metrics
    with summary statistics overlaid.
    """
    input:
        csv=f"{OUTPUT_DIR}/read_stats.csv",
    output:
        length_plot=f"{OUTPUT_DIR}/plots/read_length_distribution.png",
        gc_plot=f"{OUTPUT_DIR}/plots/gc_content_distribution.png",
        quality_plot=f"{OUTPUT_DIR}/plots/quality_score_distribution.png",
    params:
        outdir=f"{OUTPUT_DIR}/plots",
    shell:
        """
        python scripts/visualize_stats.py \
            --input {input.csv} \
            --outdir {params.outdir}
        """
