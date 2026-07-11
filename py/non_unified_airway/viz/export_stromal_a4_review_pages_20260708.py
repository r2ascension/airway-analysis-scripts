#!/usr/bin/env python3
"""Export A4-friendly stromal review pages with readable scanvi UMAP panels."""

from __future__ import annotations

from pathlib import Path
from typing import Iterable

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import gridspec
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns


EXP_ROOT = Path("/home/h2048/docs/experiments/EXP-20260707-airway-fig2-5-full-panel-review")
REVIEW_ROOT = EXP_ROOT / "runtime" / "stromal_lineages_review_20260707"
OUT_ROOT = REVIEW_ROOT / "a4_readable_pages_20260708"

A4_LANDSCAPE = (11.69, 8.27)
A4_PORTRAIT = (8.27, 11.69)

LINEAGES = {
    "stromal_smc": {
        "core_path": Path("/home/h2048/data/coredata0524/stromal_smc_tissue_comparison_final_fullgene.h5ad"),
        "proposal_path": REVIEW_ROOT / "stromal_smc" / "csv" / "stromal_smc_cluster_annotation_leiden_scanvi_r1p0_proposal_zh.tsv",
        "summary_note": "Focus on cluster 7, the sinus-dominant Peripheral_neuron_like block, and the mixed smooth/perivascular nose-side region.",
    },
    "stromal_endothelial": {
        "core_path": Path("/home/h2048/data/coredata0524/stromal_endothelial_tissue_comparison_final_fullgene.h5ad"),
        "proposal_path": REVIEW_ROOT / "stromal_endothelial" / "csv" / "stromal_endothelial_cluster_annotation_leiden_scanvi_r1p0_proposal_zh.tsv",
        "summary_note": "Focus on the nose-side split among venous_systemic, lymphatic, and Cap_g, especially the mixed-risk cluster 3.",
    },
    "stromal_fibroblast": {
        "core_path": Path("/home/h2048/data/coredata0524/stromal_fibroblast_tissue_comparison_final_fullgene.h5ad"),
        "proposal_path": REVIEW_ROOT / "stromal_fibroblast" / "csv" / "stromal_fibroblast_cluster_annotation_leiden_scanvi_r1p0_proposal_zh.tsv",
        "summary_note": "Focus on the peribronchial clusters cut from the upper-airway fibro continuum and the stress/carry-over risk block.",
    },
}

plt.rcParams.update(
    {
        "font.size": 9,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "figure.titlesize": 15,
        "figure.titleweight": "bold",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
    }
)


def save_fig(fig: plt.Figure, out_dir: Path, stem: str) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_dir / f"{stem}.pdf", dpi=200, bbox_inches="tight", facecolor="white")
    fig.savefig(out_dir / f"{stem}.png", dpi=220, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def resolve_umap_key(adata) -> str:
    for key in ["X_umap_scanvi_corrected", "X_umap_scanvi", "X_umap", "X_umap_scvi", "X_umap_bbknn"]:
        if key in adata.obsm:
            return key
    raise KeyError("No usable UMAP key found.")


def compute_scanvi_leiden_r1p0(adata) -> str:
    key = "leiden_scanvi_r1p0"
    tmp = sc.AnnData(X=adata.obsm["X_scanvi"])
    sc.pp.neighbors(tmp, use_rep="X", n_neighbors=15, method="gauss")
    sc.tl.leiden(
        tmp,
        resolution=1.0,
        key_added=key,
        random_state=0,
        directed=False,
        n_iterations=2,
        flavor="igraph",
    )
    adata.obs[key] = tmp.obs[key].astype(str).values
    return key


def numericish_sort(values: Iterable[str]) -> list[str]:
    vals = [str(v) for v in values]
    def sort_key(x: str):
        return (0, int(x)) if x.isdigit() else (1, x)
    return sorted(vals, key=sort_key)


def palette_for_categories(categories: list[str]) -> dict[str, tuple[float, float, float]]:
    if len(categories) <= 10:
        colors = sns.color_palette("tab10", n_colors=len(categories))
    elif len(categories) <= 20:
        colors = sns.color_palette("tab20", n_colors=len(categories))
    else:
        colors = sns.color_palette("husl", n_colors=len(categories))
    return {cat: colors[i] for i, cat in enumerate(categories)}


def plot_categorical_umap(
    ax: plt.Axes,
    coords: np.ndarray,
    values: pd.Series,
    title: str,
    annotate: bool = False,
    legend: bool = False,
    max_legend: int = 8,
    point_size: float = 4.0,
    alpha: float = 0.92,
) -> None:
    vals = values.astype(str).fillna("NA")
    categories = numericish_sort(vals.unique().tolist())
    color_map = palette_for_categories(categories)

    for cat in categories:
        mask = vals == cat
        ax.scatter(
            coords[mask, 0],
            coords[mask, 1],
            s=point_size,
            alpha=alpha,
            c=[color_map[cat]],
            linewidths=0,
            rasterized=True,
            label=f"{cat} (n={int(mask.sum())})",
        )
        if annotate:
            xy = np.median(coords[mask], axis=0)
            ax.text(
                xy[0],
                xy[1],
                str(cat),
                ha="center",
                va="center",
                fontsize=7.5,
                weight="bold",
                color="#202020",
                bbox={"boxstyle": "round,pad=0.18", "fc": "white", "ec": "#808080", "lw": 0.6, "alpha": 0.88},
            )

    ax.set_title(title)
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    if legend:
        handles, labels = ax.get_legend_handles_labels()
        ax.legend(
            handles[:max_legend],
            labels[:max_legend],
            frameon=False,
            fontsize=7.5,
            loc="lower left",
            bbox_to_anchor=(0.0, -0.02),
            markerscale=1.8,
            ncol=1,
        )


def make_overview_page(lineage: str, adata, proposal_df: pd.DataFrame, out_dir: Path) -> None:
    umap_key = resolve_umap_key(adata)
    leiden_col = compute_scanvi_leiden_r1p0(adata)
    coords = adata.obsm[umap_key]

    action_by_cluster = proposal_df.set_index(proposal_df["cluster"].astype(str))["recommended_action"].map(
        {
            "stable_candidate": "stable",
            "keep_with_note": "note",
            "review_before_claim": "review",
        }
    )
    mismatch_flag = adata.obs[leiden_col].astype(str).map(action_by_cluster).fillna("stable")

    fig = plt.figure(figsize=A4_LANDSCAPE)
    gs = gridspec.GridSpec(2, 2, figure=fig, wspace=0.12, hspace=0.16)
    axes = [fig.add_subplot(gs[i, j]) for i in range(2) for j in range(2)]

    plot_categorical_umap(
        axes[0],
        coords,
        adata.obs["tissue"],
        title="Tissue",
        annotate=True,
        legend=False,
        point_size=4.0,
    )
    plot_categorical_umap(
        axes[1],
        coords,
        adata.obs["cell_type_L3"],
        title="Current L3 Label",
        annotate=True,
        legend=False,
        point_size=4.0,
    )
    plot_categorical_umap(
        axes[2],
        coords,
        adata.obs[leiden_col],
        title="New Leiden on X_scanvi (r=1.0)",
        annotate=True,
        legend=False,
        point_size=4.0,
    )
    plot_categorical_umap(
        axes[3],
        coords,
        pd.Series(mismatch_flag, index=adata.obs_names),
        title="Action Layer",
        annotate=True,
        legend=False,
        point_size=4.0,
    )

    note = LINEAGES[lineage]["summary_note"]
    fig.suptitle(f"{lineage} readable A4 overview", y=0.98)
    fig.text(
        0.5,
        0.012,
        f"How to read: top-left=tissue, top-right=existing L3, bottom-left=new scanvi Leiden, bottom-right=review risk.  Note: {note}",
        ha="center",
        va="bottom",
        fontsize=8.5,
    )
    save_fig(fig, out_dir, f"{lineage}_A4_overview")


def wrap_text(s: str, width: int) -> str:
    s = str(s)
    if len(s) <= width:
        return s
    chunks = []
    cur = ""
    for part in s.split("_"):
        nxt = part if not cur else cur + "_" + part
        if len(nxt) > width and cur:
            chunks.append(cur)
            cur = part
        else:
            cur = nxt
    if cur:
        chunks.append(cur)
    return "\n".join(chunks)


def make_cluster_table_page(lineage: str, proposal_df: pd.DataFrame, out_dir: Path) -> None:
    df = proposal_df.copy()
    df["cluster_sort"] = df["cluster"].astype(str).map(lambda x: int(x) if str(x).isdigit() else 10**9)
    df = df.sort_values(["cluster_sort", "cluster"]).copy()
    df["dominant_cell_type_L3"] = df["dominant_cell_type_L3"].map(lambda x: wrap_text(x, 18))
    df["dominant_tissue"] = df["dominant_tissue"].map(lambda x: wrap_text(x, 14))
    df["recommended_action"] = df["recommended_action"].map(
        {
            "stable_candidate": "stable",
            "keep_with_note": "note",
            "review_before_claim": "review",
        }
    ).fillna(df["recommended_action"])
    df["mismatch_fraction_pct"] = df["mismatch_fraction_pct"].map(lambda x: f"{x:.1f}%")
    df = df[["cluster", "n_cells", "dominant_cell_type_L3", "dominant_tissue", "mismatch_fraction_pct", "confidence", "recommended_action"]]
    df.columns = ["cluster", "n_cells", "dom_L3", "dom_tissue", "mismatch", "confidence", "action"]

    fig, ax = plt.subplots(figsize=A4_PORTRAIT)
    ax.axis("off")
    fig.suptitle(f"{lineage} readable A4 cluster table", y=0.985)

    table = ax.table(
        cellText=df.values.tolist(),
        colLabels=df.columns.tolist(),
        cellLoc="center",
        colLoc="center",
        loc="upper center",
        bbox=[0.02, 0.14, 0.96, 0.80],
        colWidths=[0.11, 0.11, 0.24, 0.16, 0.12, 0.12, 0.14],
    )
    table.auto_set_font_size(False)
    table.set_fontsize(7.2)
    table.scale(1.0, 1.25)

    for (r, c), cell in table.get_celld().items():
        cell.set_edgecolor("#d0d0d0")
        cell.set_linewidth(0.6)
        if r == 0:
            cell.set_facecolor("#dbe8f6")
            cell.set_text_props(weight="bold")
            continue
        conf = df.iloc[r - 1]["confidence"]
        if conf == "low":
            cell.set_facecolor("#fde7e9")
        elif conf == "medium":
            cell.set_facecolor("#fff3df")
        else:
            cell.set_facecolor("#eef7ea")

    note_lines = [
        "Interpretation key:",
        "stable = cluster label can be kept within the old naming range.",
        "note = keep old big label but mention tissue bias or mixing in caption.",
        "review = do not use as strong claim before manual marker recheck.",
    ]
    fig.text(0.04, 0.055, "\n".join(note_lines), fontsize=8.5, va="bottom", ha="left")
    save_fig(fig, out_dir, f"{lineage}_A4_cluster_table")


def write_readme(summary_rows: list[dict[str, str]]) -> None:
    lines = [
        "# Stromal A4 readable review pages (2026-07-08)",
        "",
        "这些页面是给 A4 审看准备的精简版，不替代原始全量审看包。",
        "",
        "## 文件说明",
        "",
        "- `*_A4_overview.pdf/png`：每条 lineage 一页，四个核心 UMAP 层。",
        "- `*_A4_cluster_table.pdf/png`：每条 lineage 一页，列出新 `leiden_scanvi_r1p0` 的簇级摘要。",
        "",
        "## 简要导读",
        "",
    ]
    for row in summary_rows:
        lines.append(f"- `{row['lineage']}`: {row['note']}")
    (OUT_ROOT / "README_A4_zh.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    summary_rows = []
    for lineage, cfg in LINEAGES.items():
        lineage_dir = OUT_ROOT / lineage
        adata = sc.read_h5ad(cfg["core_path"])
        proposal_df = pd.read_csv(cfg["proposal_path"], sep="\t")
        make_overview_page(lineage, adata, proposal_df, lineage_dir)
        make_cluster_table_page(lineage, proposal_df, lineage_dir)
        summary_rows.append({"lineage": lineage, "note": cfg["summary_note"]})
    write_readme(summary_rows)


if __name__ == "__main__":
    main()
