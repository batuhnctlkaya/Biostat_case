#!/usr/bin/env python3
"""
calculate_read_stats.py
=======================
Parses a FASTQ file and calculates per-read QC metrics:
  - Read ID
  - Read Length (bp)
  - GC Content (%)
  - Mean Phred Quality Score

Designed for Oxford Nanopore long-read sequencing data.

Usage:
    python calculate_read_stats.py --input <fastq> --output <csv>
"""

import argparse
import gzip
import sys
import csv
from Bio import SeqIO


def calculate_gc_content(sequence: str) -> float:
    """Calculate GC content as a percentage of the sequence."""
    seq_upper = sequence.upper()
    gc_count = seq_upper.count("G") + seq_upper.count("C")
    length = len(sequence)
    if length == 0:
        return 0.0
    return (gc_count / length) * 100.0


def calculate_mean_quality(quality_scores: list[int]) -> float:
    """Calculate the arithmetic mean of Phred quality scores."""
    if not quality_scores:
        return 0.0
    return sum(quality_scores) / len(quality_scores)


def process_fastq(input_path: str, output_path: str) -> None:
    """
    Read a FASTQ file, compute per-read metrics, and write to CSV.

    Parameters
    ----------
    input_path : str
        Path to the input FASTQ file.
    output_path : str
        Path to the output CSV file.
    """
    fieldnames = ["read_id", "read_length", "gc_content", "mean_quality"]

    # Open gzipped or plain FASTQ transparently
    if input_path.endswith(".gz"):
        handle = gzip.open(input_path, "rt")
    else:
        handle = open(input_path, "r")

    read_count = 0
    with handle, open(output_path, "w", newline="") as csvfile:
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()

        for record in SeqIO.parse(handle, "fastq"):
            seq_str = str(record.seq)
            quality_scores = record.letter_annotations["phred_quality"]

            row = {
                "read_id": record.id,
                "read_length": len(seq_str),
                "gc_content": round(calculate_gc_content(seq_str), 2),
                "mean_quality": round(calculate_mean_quality(quality_scores), 2),
            }
            writer.writerow(row)
            read_count += 1

            if read_count % 10000 == 0:
                print(f"  Processed {read_count:,} reads...", file=sys.stderr)

    print(f"Done. {read_count:,} reads written to {output_path}", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(
        description="Calculate per-read QC metrics from a FASTQ file."
    )
    parser.add_argument(
        "--input", "-i",
        required=True,
        help="Path to the input FASTQ file.",
    )
    parser.add_argument(
        "--output", "-o",
        required=True,
        help="Path to the output CSV file.",
    )
    args = parser.parse_args()

    print(f"Processing {args.input}...", file=sys.stderr)
    process_fastq(args.input, args.output)


if __name__ == "__main__":
    main()
