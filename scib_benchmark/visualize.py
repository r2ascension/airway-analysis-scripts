#!/usr/bin/env python3
"""Visualization of scIB benchmark results."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

sys.path.insert(0, str(Path(__file__).parent))
from config import SUMMARY_DIR, METHODS


def load_summary() -> pd.DataFrame:
    """Load the benchmark summary CSV."""
    return pd.read_csv(SUMMARY_DIR / "scib_benchmark_summary.csv")


def plot_overall_heatmap(df: pd.DataFrame, output_path: Path):
    """Heatmap of overall scores: datasets x methods."""
    pivot = df.pivot_table(
        index="dataset",
        columns="method",
        values="overall_score",
        aggfunc="first",
    )

    # Order methods consistently
    method_order = [m for m in METHODS if m in pivot.columns]
    pivot = pivot[method_order]

    fig, ax = plt.subplots(figsize=(10, 6))
    sns.heatmap(
        pivot,
        annot=True,
        fmt=".3f",
        cmap="RdYlGn",
        vmin=0,
        vmax=1,
        linewidths=0.5,
        ax=ax,
        cbar_kws={"label": "Overall Score"},
    )
    ax.set_title("scIB Integration Benchmark — Overall Score\n(0.4×Batch + 0.6×Bio)", fontsize=13, fontweight="bold")
    ax.set_xlabel("Integration Method")
    ax.set_ylabel("Lineage Dataset")
    plt.tight_layout()
    fig.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {output_path}")


def plot_batch_vs_bio(df: pd.DataFrame, output_path: Path):
    """Scatter plot of batch correction vs bio conservation per method."""
    fig, ax = plt.subplots(figsize=(10, 7))

    method_colors = {
        "pca": "#636363",
        "harmony_v1": "#fdb462",
        "harmony_v2": "#fb8072",
        "bbknn": "#80b1d3",
        "scvi": "#b3de69",
        "scanvi": "#bebada",
    }

    for method in df["method"].unique():
        subset = df[df["method"] == method]
        ax.scatter(
            subset["batch_correction_score"],
            subset["bio_conservation_score"],
            c=method_colors.get(method, "#999999"),
            label=method,
            s=100,
            edgecolors="black",
            linewidth=0.5,
        )
        for _, row in subset.iterrows():
            ax.annotate(
                row["dataset"],
                (row["batch_correction_score"], row["bio_conservation_score"]),
                textcoords="offset points",
                xytext=(3, 3),
                fontsize=7,
                alpha=0.8,
            )

    ax.set_xlabel("Batch Correction Score", fontsize=12)
    ax.set_ylabel("Bio Conservation Score", fontsize=12)
    ax.set_title("Batch Correction vs Bio Conservation by Method", fontsize=13, fontweight="bold")
    ax.legend(loc="lower left", fontsize=9, framealpha=0.9)
    ax.set_xlim(-0.05, 1.05)
    ax.set_ylim(-0.05, 1.05)
    ax.grid(True, alpha=0.3)
    plt.tight_layout()
    fig.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {output_path}")


def plot_metric_heatmap(df: pd.DataFrame, output_path: Path):
    """Detailed heatmap of all individual metrics."""
    metric_cols = [
        "NMI_cluster/label", "ARI_cluster/label", "ASW_label",
        "isolated_label_F1", "isolated_label_silhouette",
        "cLISI", "hvg_overlap", "cell_cycle_conservation",
        "ASW_label/batch", "PCR_batch", "graph_conn", "kBET", "iLISI",
    ]
    # Only use available columns
    metric_cols = [c for c in metric_cols if c in df.columns]

    # Create multi-index: dataset-method
    df_plot = df.set_index(["dataset", "method"])[metric_cols]

    # Normalize metrics to [0,1] for visualization (some are unbounded)
    df_norm = df_plot.copy()
    for col in df_norm.columns:
        col_min = df_norm[col].min()
        col_max = df_norm[col].max()
        if col_max > col_min:
            df_norm[col] = (df_norm[col] - col_min) / (col_max - col_min)
        else:
            df_norm[col] = 0.5

    n_rows, n_cols = df_norm.shape
    fig, ax = plt.subplots(figsize=(max(12, n_cols * 0.8), max(8, n_rows * 0.35)))
    sns.heatmap(
        df_norm,
        annot=df_plot.round(3).values,
        fmt="",
        cmap="RdYlGn",
        vmin=0,
        vmax=1,
        linewidths=0.5,
        ax=ax,
        cbar_kws={"label": "Normalized Score"},
    )
    ax.set_title("scIB Benchmark — All Metrics (Normalized per Row)", fontsize=13, fontweight="bold")
    ax.set_ylabel("Dataset / Method")
    plt.tight_layout()
    fig.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {output_path}")


def plot_per_dataset_bar(df: pd.DataFrame, output_dir: Path):
    """One bar chart per dataset comparing methods."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    for dataset in df["dataset"].unique():
        subset = df[df["dataset"] == dataset].set_index("method")

        fig, axes = plt.subplots(1, 2, figsize=(14, 5))

        # Overall score bar
        ax = axes[0]
        overall = subset["overall_score"].sort_values(ascending=True)
        bars = ax.barh(overall.index, overall.values, color=sns.color_palette("Set3", len(overall)))
        ax.set_xlabel("Overall Score")
        ax.set_title(f"{dataset} — Overall Integration Score", fontweight="bold")
        ax.set_xlim(0, 1)
        for bar, val in zip(bars, overall.values):
            ax.text(bar.get_width() + 0.01, bar.get_y() + bar.get_height()/2,
                    f"{val:.3f}", va="center", fontsize=9)

        # Batch vs Bio stacked
        ax = axes[1]
        batch = subset["batch_correction_score"].sort_index()
        bio = subset["bio_conservation_score"].sort_index()
        x = range(len(batch))
        ax.bar(x, batch.values, label="Batch Correction (0.4×)", color="#fdb462", alpha=0.8)
        ax.bar(x, bio.values, bottom=batch.values, label="Bio Conservation (0.6×)", color="#80b1d3", alpha=0.8)
        ax.set_xticks(x)
        ax.set_xticklabels(batch.index, rotation=45, ha="right")
        ax.set_ylabel("Score")
        ax.set_title(f"{dataset} — Batch vs Bio Components", fontweight="bold")
        ax.legend(loc="lower right")
        ax.set_ylim(0, 1.1)

        plt.tight_layout()
        fig_path = output_dir / f"{dataset}_comparison.png"
        fig.savefig(fig_path, dpi=150, bbox_inches="tight")
        plt.close(fig)
        print(f"Saved: {fig_path}")


def main():
    """Generate all visualizations."""
    summary_path = SUMMARY_DIR / "scib_benchmark_summary.csv"
    if not summary_path.exists():
        print(f"ERROR: Summary file not found: {summary_path}")
        print("Run run_benchmark.py first.")
        sys.exit(1)

    df = pd.read_csv(summary_path)
    print(f"Loaded summary: {len(df)} rows, {len(df.columns)} columns")
    print(f"Datasets: {list(df['dataset'].unique())}")
    print(f"Methods: {list(df['method'].unique())}")

    # Generate plots
    plot_overall_heatmap(df, SUMMARY_DIR / "overall_heatmap.png")
    plot_batch_vs_bio(df, SUMMARY_DIR / "batch_vs_bio_scatter.png")
    plot_metric_heatmap(df, SUMMARY_DIR / "all_metrics_heatmap.png")
    plot_per_dataset_bar(df, SUMMARY_DIR / "per_dataset/")
    print(f"\nAll visualizations saved to {SUMMARY_DIR}/")


if __name__ == "__main__":
    main()
