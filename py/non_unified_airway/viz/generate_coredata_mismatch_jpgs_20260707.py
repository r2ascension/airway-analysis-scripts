#!/usr/bin/env python3
"""Generate JPG visual summaries for coredata0524 mismatch details."""

from __future__ import annotations

from pathlib import Path
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd


BASE = Path("/home/h2048/docs/experiments/EXP-20260707-airway-fig2-5-full-panel-review/runtime/coredata_mismatch_details_20260707")
OUT = BASE / "visuals_jpg_20260707"
OUT.mkdir(parents=True, exist_ok=True)


def short_label(text: str, width: int = 28) -> str:
    return "\n".join(textwrap.wrap(str(text), width=width, break_long_words=False))


def save(fig, name: str) -> Path:
    path = OUT / name
    fig.savefig(path, dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return path


def load_patterns(lineage: str) -> pd.DataFrame:
    return pd.read_csv(BASE / lineage / f"{lineage}_mismatch_patterns.tsv", sep="\t")


def plot_summary() -> Path:
    df = pd.read_csv(BASE / "coredata_mismatch_summary_by_lineage_20260707.tsv", sep="\t")
    df["l2_pct"] = df["n_l2_mismatch"] / df["n_common"] * 100
    df["l3_pct"] = df["n_l3_mismatch"] / df["n_common"] * 100
    df = df.sort_values("l3_pct", ascending=False).reset_index(drop=True)

    fig, ax = plt.subplots(figsize=(12, 6.5))
    x = range(len(df))
    w = 0.38
    ax.bar([i - w / 2 for i in x], df["l2_pct"], width=w, color="#87b5ff", label="L2 mismatch %")
    ax.bar([i + w / 2 for i in x], df["l3_pct"], width=w, color="#ff8f6b", label="L3 mismatch %")
    ax.set_xticks(list(x))
    ax.set_xticklabels(df["lineage"], rotation=25, ha="right")
    ax.set_ylabel("Mismatch rate (%)")
    ax.set_title("coredata0524 mismatch overview by lineage", fontsize=15, weight="bold")
    ax.legend(frameon=False)
    ax.grid(axis="y", alpha=0.25)
    for i, (_, row) in enumerate(df.iterrows()):
        ax.text(i + w / 2, row["l3_pct"] + 1, f"{row['n_l3_mismatch']:,}", ha="center", va="bottom", fontsize=8)
    fig.tight_layout()
    return save(fig, "01_coredata_mismatch_summary.jpg")


def plot_single_lineage(lineage: str, title: str, top_n: int = 10, level: str = "L3", color: str = "#5b8ff9") -> Path:
    df = load_patterns(lineage)
    df = df[df["level"] == level].copy().head(top_n)
    label_col_src = "source_l3" if level == "L3" else "source_l2"
    label_col_cd = "core_l3_compare" if level == "L3" else "core_l2_compare"
    df["mapping"] = df[label_col_src].astype(str) + "  ->  " + df[label_col_cd].astype(str)
    df = df.iloc[::-1]

    fig, ax = plt.subplots(figsize=(12, max(5.5, 0.48 * len(df) + 1.5)))
    ax.barh(df["mapping"].map(lambda s: short_label(s, 36)), df["n_cells"], color=color)
    ax.set_xlabel("n mismatch cells")
    ax.set_title(title, fontsize=15, weight="bold")
    ax.grid(axis="x", alpha=0.25)
    for y, val in enumerate(df["n_cells"]):
        ax.text(val, y, f"  {val:,}", va="center", fontsize=9)
    fig.tight_layout()
    safe = lineage.replace("/", "_")
    return save(fig, f"02_{safe}_{level.lower()}_top_mappings.jpg")


def plot_high_risk_multipanel() -> Path:
    targets = [
        ("stromal_fibroblast", "Fibroblast", "#df6d14"),
        ("stromal_smc", "SMC / Pericyte", "#7a4dd8"),
        ("stromal_endothelial", "Endothelial", "#1f9d8a"),
        ("epithelial", "Epithelial", "#d1495b"),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(16, 11))
    axes = axes.flatten()

    for ax, (lineage, title, color) in zip(axes, targets):
        df = load_patterns(lineage)
        df = df[df["level"] == "L3"].copy().head(6)
        df["mapping"] = df["source_l3"].astype(str) + "  ->  " + df["core_l3_compare"].astype(str)
        df = df.iloc[::-1]
        ax.barh(df["mapping"].map(lambda s: short_label(s, 24)), df["n_cells"], color=color)
        ax.set_title(title, fontsize=13, weight="bold")
        ax.grid(axis="x", alpha=0.2)
        for y, val in enumerate(df["n_cells"]):
            ax.text(val, y, f"  {val:,}", va="center", fontsize=8)

    fig.suptitle("Higher-risk lineage/state reassignment patterns", fontsize=17, weight="bold", y=0.98)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    return save(fig, "04_high_risk_stromal_epithelial_multipanel.jpg")


def plot_epithelial_curated_compare() -> Path:
    src = pd.read_hdf if False else None
    df = pd.read_csv(BASE / "epithelial" / "epithelial_mismatch_details.tsv", sep="\t")
    curated_col = "core_cell_type_L3_curated"
    if curated_col not in df.columns:
        raise ValueError("epithelial curated column missing")
    patt = (
        df[["source_l3", curated_col]]
        .value_counts()
        .rename("n_cells")
        .reset_index()
        .head(10)
        .iloc[::-1]
    )
    patt["mapping"] = patt["source_l3"].astype(str) + "  ->  " + patt[curated_col].astype(str)

    fig, ax = plt.subplots(figsize=(12, 6.5))
    ax.barh(patt["mapping"].map(lambda s: short_label(s, 34)), patt["n_cells"], color="#c94c7a")
    ax.set_xlabel("n mismatch cells")
    ax.set_title("Epithelial: source L3 vs coredata L3_curated", fontsize=15, weight="bold")
    ax.grid(axis="x", alpha=0.25)
    for y, val in enumerate(patt["n_cells"]):
        ax.text(val, y, f"  {val:,}", va="center", fontsize=9)
    fig.tight_layout()
    return save(fig, "05_epithelial_curated_compare.jpg")


def main() -> None:
    paths = [
        plot_summary(),
        plot_single_lineage("tnk", "TNK top L3 mismatch mappings", top_n=10, level="L3", color="#4c78a8"),
        plot_single_lineage("myeloid", "Myeloid top L2 mismatch mappings", top_n=10, level="L2", color="#f58518"),
        plot_high_risk_multipanel(),
        plot_epithelial_curated_compare(),
    ]
    readme = OUT / "README_visuals_jpg_20260707.md"
    readme.write_text("\n".join(f"- {p.name}" for p in paths) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
