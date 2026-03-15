#!/usr/bin/env python3
"""
visualize_stats.py
==================
Generates publication-quality distribution plots for long-read QC metrics:
  1. Read Length Distribution
  2. GC Content Distribution
  3. Mean Quality Score Distribution

Each plot includes overlaid summary statistics (mean, median).

Usage:
    python visualize_stats.py --input <read_stats.csv> --outdir <output_dir>
"""

import argparse
import os
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import seaborn as sns
import numpy as np


# ── Plot styling ──────────────────────────────────────────────────────────────
sns.set_theme(style="whitegrid", font_scale=1.2)
COLORS = {
    "hist": "#4C72B0",
    "mean": "#C44E52",
    "median": "#55A868",
}


def plot_read_length_distribution(df: pd.DataFrame, outdir: str) -> None:
    """Histogram of read lengths with log-scaled x-axis."""
    fig, ax = plt.subplots(figsize=(10, 6))

    lengths = df["read_length"]
    mean_val = lengths.mean()
    median_val = lengths.median()

    # Use log-spaced bins for long-read data (wide range of lengths)
    log_bins = np.logspace(
        np.log10(max(lengths.min(), 1)),
        np.log10(lengths.max()),
        80,
    )

    ax.hist(lengths, bins=log_bins, color=COLORS["hist"], edgecolor="white",
            alpha=0.85, linewidth=0.5)
    ax.set_xscale("log")

    # Summary statistic lines
    ax.axvline(mean_val, color=COLORS["mean"], linestyle="--", linewidth=2,
               label=f"Mean: {mean_val:,.0f} bp")
    ax.axvline(median_val, color=COLORS["median"], linestyle="-.", linewidth=2,
               label=f"Median: {median_val:,.0f} bp")

    ax.set_xlabel("Read Length (bp)")
    ax.set_ylabel("Number of Reads")
    ax.set_title("Read Length Distribution", fontsize=14, fontweight="bold")
    ax.legend(fontsize=11, frameon=True, fancybox=True, shadow=True)
    ax.xaxis.set_major_formatter(ticker.FuncFormatter(lambda x, _: f"{x:,.0f}"))

    # Add N50 annotation
    sorted_lengths = lengths.sort_values(ascending=False)
    cumsum = sorted_lengths.cumsum()
    n50 = sorted_lengths[cumsum >= cumsum.iloc[-1] / 2].iloc[0]
    ax.annotate(
        f"N50: {n50:,.0f} bp\nTotal Reads: {len(lengths):,}",
        xy=(0.97, 0.95), xycoords="axes fraction",
        ha="right", va="top", fontsize=10,
        bbox=dict(boxstyle="round,pad=0.4", fc="lightyellow", ec="gray", alpha=0.9),
    )

    plt.tight_layout()
    fig.savefig(os.path.join(outdir, "read_length_distribution.png"), dpi=150)
    plt.close(fig)
    print(f"Read length distribution plot saved.")


def plot_gc_content_distribution(df: pd.DataFrame, outdir: str) -> None:
    """Histogram of GC content percentages."""
    fig, ax = plt.subplots(figsize=(10, 6))

    gc = df["gc_content"]
    mean_val = gc.mean()
    median_val = gc.median()

    ax.hist(gc, bins=80, color=COLORS["hist"], edgecolor="white",
            alpha=0.85, linewidth=0.5, range=(0, 100))

    ax.axvline(mean_val, color=COLORS["mean"], linestyle="--", linewidth=2,
               label=f"Mean: {mean_val:.1f}%")
    ax.axvline(median_val, color=COLORS["median"], linestyle="-.", linewidth=2,
               label=f"Median: {median_val:.1f}%")

    ax.set_xlabel("GC Content (%)")
    ax.set_ylabel("Number of Reads")
    ax.set_title("GC Content Distribution", fontsize=14, fontweight="bold")
    ax.legend(fontsize=11, frameon=True, fancybox=True, shadow=True)

    # Add std dev annotation
    ax.annotate(
        f"Std Dev: {gc.std():.1f}%",
        xy=(0.97, 0.95), xycoords="axes fraction",
        ha="right", va="top", fontsize=10,
        bbox=dict(boxstyle="round,pad=0.4", fc="lightyellow", ec="gray", alpha=0.9),
    )

    plt.tight_layout()
    fig.savefig(os.path.join(outdir, "gc_content_distribution.png"), dpi=150)
    plt.close(fig)
    print(f"GC content distribution plot saved.")


def plot_quality_score_distribution(df: pd.DataFrame, outdir: str) -> None:
    """Histogram of mean quality scores per read."""
    fig, ax = plt.subplots(figsize=(10, 6))

    quality = df["mean_quality"]
    mean_val = quality.mean()
    median_val = quality.median()

    ax.hist(quality, bins=80, color=COLORS["hist"], edgecolor="white",
            alpha=0.85, linewidth=0.5)

    ax.axvline(mean_val, color=COLORS["mean"], linestyle="--", linewidth=2,
               label=f"Mean: Q{mean_val:.1f}")
    ax.axvline(median_val, color=COLORS["median"], linestyle="-.", linewidth=2,
               label=f"Median: Q{median_val:.1f}")

    ax.set_xlabel("Mean Phred Quality Score")
    ax.set_ylabel("Number of Reads")
    ax.set_title("Mean Read Quality Score Distribution", fontsize=14, fontweight="bold")
    ax.legend(fontsize=11, frameon=True, fancybox=True, shadow=True)

    # Add quality threshold annotation
    q10_pct = (quality >= 10).sum() / len(quality) * 100
    q20_pct = (quality >= 20).sum() / len(quality) * 100
    ax.annotate(
        f"≥ Q10: {q10_pct:.1f}%\n≥ Q20: {q20_pct:.1f}%",
        xy=(0.97, 0.95), xycoords="axes fraction",
        ha="right", va="top", fontsize=10,
        bbox=dict(boxstyle="round,pad=0.4", fc="lightyellow", ec="gray", alpha=0.9),
    )

    plt.tight_layout()
    fig.savefig(os.path.join(outdir, "quality_score_distribution.png"), dpi=150)
    plt.close(fig)
    print(f"Quality score distribution plot saved.")


def main():
    parser = argparse.ArgumentParser(
        description="Generate QC distribution plots from read statistics."
    )
    parser.add_argument(
        "--input", "-i",
        required=True,
        help="Path to read_stats.csv generated by calculate_read_stats.py.",
    )
    parser.add_argument(
        "--outdir", "-o",
        required=True,
        help="Directory to save output plots.",
    )
    args = parser.parse_args()

    # Ensure output directory exists
    os.makedirs(args.outdir, exist_ok=True)

    print(f"Reading data from {args.input}...")
    df = pd.read_csv(args.input)
    print(f"  Loaded {len(df):,} reads.")

    # Print summary statistics table
    print("\nSummary Statistics" + "-"*20)
    for col in ["read_length", "gc_content", "mean_quality"]:
        stats = df[col].describe()
        print(f"\n  {col}:")
        print(f"    Mean:   {stats['mean']:.2f}")
        print(f"    Median: {df[col].median():.2f}")
        print(f"    Std:    {stats['std']:.2f}")
        print(f"    Min:    {stats['min']:.2f}")
        print(f"    Max:    {stats['max']:.2f}")
    print("-"*20+"\n")

    print("Generating plots...")
    plot_read_length_distribution(df, args.outdir)
    plot_gc_content_distribution(df, args.outdir)
    plot_quality_score_distribution(df, args.outdir)
    print("\nAll plots saved successfully.")


if __name__ == "__main__":
    main()
