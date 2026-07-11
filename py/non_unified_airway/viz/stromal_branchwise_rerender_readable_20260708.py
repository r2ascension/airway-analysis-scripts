#!/usr/bin/env python3
"""Rerender branchwise stromal scVI/scANVI figures in a more readable A4 layout."""

from __future__ import annotations

import textwrap
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns


OUTPUT_ROOT = Path("/home/h2048/data/py/0708/stromal_reintegration_v1_5_branchwise_l3override_r50_20260708")
BRANCHES = ["endothelial", "fibroblast", "smc"]
OUT_L3 = "cell_type_L3"
PRE_L3 = "cell_type_L3_pre_override_20260708"
OVERRIDE_FLAG = "l3_override_flag_20260708"
UMAP_KEY = "X_umap_scanvi"
LEIDEN_KEY = "leiden_scanvi_r1p0"


def wrap_label(value: str, width: int = 26) -> str:
    if value is None:
        return ""
    text = str(value)
    if len(text) <= width:
        return text
    parts = text.split("_")
    lines = []
    current = parts[0]
    for part in parts[1:]:
        candidate = f"{current}_{part}"
        if len(candidate) <= width:
            current = candidate
        else:
            lines.append(current)
            current = part
    lines.append(current)
    return "\n".join(lines)


def ensure_fig_dirs(branch_dir: Path) -> tuple[Path, Path]:
    pdf_dir = branch_dir / "figures" / "pdf"
    png_dir = branch_dir / "figures" / "png"
    pdf_dir.mkdir(parents=True, exist_ok=True)
    png_dir.mkdir(parents=True, exist_ok=True)
    return pdf_dir, png_dir


def ensure_leiden(adata) -> None:
    if LEIDEN_KEY in adata.obs.columns:
        return
    tmp = sc.AnnData(X=adata.obsm["X_scanvi"])
    old_n_jobs = sc.settings.n_jobs
    try:
        sc.settings.n_jobs = 1
        sc.pp.neighbors(tmp, use_rep="X", n_neighbors=15, method="gauss")
        sc.tl.leiden(
            tmp,
            resolution=1.0,
            key_added=LEIDEN_KEY,
            random_state=0,
            directed=False,
            n_iterations=2,
            flavor="igraph",
        )
        adata.obs[LEIDEN_KEY] = tmp.obs[LEIDEN_KEY].astype(str).values
    finally:
        sc.settings.n_jobs = old_n_jobs


def scatter_panel(adata, color: str, title: str, ax, size: float = 10, legend_fontsize: int = 9) -> None:
    sc.pl.embedding(
        adata,
        basis="umap_scanvi",
        color=color,
        ax=ax,
        show=False,
        frameon=False,
        size=size,
        legend_loc="right margin",
        legend_fontsize=legend_fontsize,
        title=title,
        use_raw=False,
    )
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.tick_params(labelsize=0, length=0)


def save_overview_pages(adata, branch: str, branch_dir: Path) -> None:
    pdf_dir, png_dir = ensure_fig_dirs(branch_dir)

    pages = [
        (
            "context",
            [
                ("tissue", "Tissue"),
                (PRE_L3, "Pre-override L3"),
                (OUT_L3, "Override-applied L3"),
            ],
            9,
        ),
        (
            "prediction",
            [
                ("scanvi_label", "scANVI train label"),
                ("cell_type_scanvi_pred", "scANVI prediction"),
                (LEIDEN_KEY, "scanvi Leiden r1.0"),
            ],
            8,
        ),
    ]

    for suffix, panels, legend_size in pages:
        fig, axes = plt.subplots(1, 3, figsize=(11.69, 8.27))
        for ax, (color, title) in zip(axes, panels):
            scatter_panel(adata, color, title, ax, size=10, legend_fontsize=legend_size)
        fig.suptitle(f"{branch} | readable A4 overview | {suffix}", fontsize=20, weight="bold", y=0.985)
        fig.tight_layout(rect=[0, 0, 1, 0.965])
        stem = f"{branch}_A4_readable_overview_{suffix}"
        fig.savefig(pdf_dir / f"{stem}.pdf", dpi=300, bbox_inches="tight")
        fig.savefig(png_dir / f"{stem}.png", dpi=300, bbox_inches="tight")
        plt.close(fig)


def save_override_pages(adata, branch: str, branch_dir: Path) -> None:
    pdf_dir, png_dir = ensure_fig_dirs(branch_dir)
    override_mask = adata.obs[OVERRIDE_FLAG].astype(str) == "override_20260708"
    if int(override_mask.sum()) == 0:
        return

    coords = np.asarray(adata.obsm[UMAP_KEY])
    sub = adata.obs.loc[override_mask, [OUT_L3, PRE_L3, "tissue", "source_cluster_id", "cell_type_scanvi_pred"]].copy()
    labels = sorted(sub[OUT_L3].astype(str).unique())
    palette = sns.color_palette("Set2", n_colors=max(3, len(labels)))
    color_map = dict(zip(labels, palette))

    fig, axes = plt.subplots(1, 2, figsize=(11.69, 8.27), gridspec_kw={"width_ratios": [1.0, 1.05]})
    ax0, ax1 = axes
    ax0.scatter(coords[:, 0], coords[:, 1], c="#d9d9d9", s=8, alpha=0.10, linewidths=0, rasterized=True)
    for label in labels:
        mask = override_mask & (adata.obs[OUT_L3].astype(str) == label)
        ax0.scatter(
            coords[mask, 0],
            coords[mask, 1],
            s=12,
            alpha=0.95,
            linewidths=0,
            rasterized=True,
            c=[color_map[label]],
            label=wrap_label(label, 20),
        )
    ax0.set_title("Override cells highlighted", fontsize=18, weight="bold")
    ax0.set_xticks([])
    ax0.set_yticks([])
    ax0.legend(frameon=False, fontsize=10, loc="upper left", bbox_to_anchor=(1.01, 1.0))

    scatter_panel(adata[override_mask].copy(), "tissue", "Override cells by tissue", ax1, size=22, legend_fontsize=10)

    fig.suptitle(f"{branch} | readable A4 override maps", fontsize=20, weight="bold", y=0.985)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    stem = f"{branch}_A4_readable_override_maps"
    fig.savefig(pdf_dir / f"{stem}.pdf", dpi=300, bbox_inches="tight")
    fig.savefig(png_dir / f"{stem}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(11.69, 8.27), gridspec_kw={"width_ratios": [0.95, 1.05]})
    ax2, ax3 = axes
    source_counts = (
        sub["source_cluster_id"].astype(str).value_counts().head(8).sort_values(ascending=True)
    )
    ax2.barh([wrap_label(x, 20) for x in source_counts.index], source_counts.values, color="#6baed6")
    ax2.set_title("Top source clusters among override cells", fontsize=16, weight="bold")
    ax2.set_xlabel("Cells", fontsize=13)
    ax2.tick_params(axis="y", labelsize=10)
    ax2.tick_params(axis="x", labelsize=10)

    flow = (
        sub.astype(str)
        .groupby([PRE_L3, OUT_L3, "cell_type_scanvi_pred"], dropna=False)
        .size()
        .rename("n_cells")
        .reset_index()
        .sort_values("n_cells", ascending=False)
        .head(6)
    )
    flow_rows = []
    for _, row in flow.iterrows():
        flow_rows.append(
            [
                wrap_label(row[PRE_L3], 16),
                wrap_label(row[OUT_L3], 16),
                wrap_label(row["cell_type_scanvi_pred"], 16),
                int(row["n_cells"]),
            ]
        )

    ax3.axis("off")
    ax3.set_title("Top old -> new -> pred flows", fontsize=16, weight="bold", pad=12)
    table = ax3.table(
        cellText=flow_rows,
        colLabels=["Pre-L3", "New L3", "Prediction", "n"],
        cellLoc="left",
        colLoc="left",
        colWidths=[0.31, 0.31, 0.28, 0.10],
        loc="center",
    )
    table.auto_set_font_size(False)
    table.set_fontsize(8.8)
    table.scale(1.0, 2.5)

    fig.suptitle(f"{branch} | readable A4 override summary", fontsize=20, weight="bold", y=0.985)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    stem = f"{branch}_A4_readable_override_summary"
    fig.savefig(pdf_dir / f"{stem}.pdf", dpi=300, bbox_inches="tight")
    fig.savefig(png_dir / f"{stem}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def save_heatmap_pages(adata, branch: str, branch_dir: Path) -> None:
    pdf_dir, png_dir = ensure_fig_dirs(branch_dir)
    heatmaps = [
        (
            pd.crosstab(adata.obs[OUT_L3].astype(str), adata.obs["cell_type_scanvi_pred"].astype(str), normalize="index"),
            "New L3 vs scANVI prediction",
            "Override-applied L3",
            "Prediction",
            f"{branch}_A4_readable_heatmap_l3_vs_pred",
            "Blues",
        ),
        (
            pd.crosstab(adata.obs["tissue"].astype(str), adata.obs["cell_type_scanvi_pred"].astype(str), normalize="index"),
            "Tissue vs scANVI prediction",
            "Tissue",
            "Prediction",
            f"{branch}_A4_readable_heatmap_tissue_vs_pred",
            "Greens",
        ),
    ]

    for frame, title, ylabel, xlabel, stem, cmap in heatmaps:
        fig, ax = plt.subplots(figsize=(11.69, 8.27))
        sns.heatmap(frame, cmap=cmap, ax=ax, cbar=True, vmin=0, vmax=1)
        ax.set_title(title, fontsize=18, weight="bold", pad=14)
        ax.set_xlabel(xlabel, fontsize=13)
        ax.set_ylabel(ylabel, fontsize=13)
        ax.tick_params(axis="x", labelrotation=45, labelsize=10)
        ax.tick_params(axis="y", labelsize=10)
        fig.tight_layout()
        fig.savefig(pdf_dir / f"{stem}.pdf", dpi=300, bbox_inches="tight")
        fig.savefig(png_dir / f"{stem}.png", dpi=300, bbox_inches="tight")
        plt.close(fig)


def save_cluster_table_pages(adata, branch: str, branch_dir: Path) -> None:
    pdf_dir, png_dir = ensure_fig_dirs(branch_dir)
    summary_path = branch_dir / "tables" / f"{branch}_cluster_annotation_leiden_scanvi_r1p0.tsv"
    df = pd.read_csv(summary_path, sep="\t")
    show_cols = [
        "cluster",
        "n_cells",
        "dominant_cell_type_L3",
        "dominant_scanvi_pred",
        "dominant_tissue",
        "mismatch_fraction_pct",
    ]
    df = df[show_cols].copy()
    df["dominant_cell_type_L3"] = df["dominant_cell_type_L3"].map(lambda x: wrap_label(x, 18))
    df["dominant_scanvi_pred"] = df["dominant_scanvi_pred"].map(lambda x: wrap_label(x, 18))
    df["dominant_tissue"] = df["dominant_tissue"].map(lambda x: wrap_label(x, 16))
    df["mismatch_fraction_pct"] = df["mismatch_fraction_pct"].map(lambda x: f"{x:.1f}")

    chunk_size = 8
    for page_idx, start in enumerate(range(0, len(df), chunk_size), start=1):
        page = df.iloc[start : start + chunk_size]
        fig, ax = plt.subplots(figsize=(11.69, 8.27))
        ax.axis("off")
        ax.set_title(f"{branch} | readable cluster table | page {page_idx}", fontsize=20, weight="bold", pad=18)
        table = ax.table(
            cellText=page.values.tolist(),
            colLabels=["cluster", "n_cells", "dominant L3", "dominant pred", "dominant tissue", "mismatch %"],
            cellLoc="left",
            colLoc="left",
            colWidths=[0.08, 0.10, 0.26, 0.26, 0.16, 0.14],
            loc="center",
        )
        table.auto_set_font_size(False)
        table.set_fontsize(10)
        table.scale(1.0, 2.4)
        fig.tight_layout()
        stem = f"{branch}_A4_readable_cluster_table_p{page_idx}"
        fig.savefig(pdf_dir / f"{stem}.pdf", dpi=300, bbox_inches="tight")
        fig.savefig(png_dir / f"{stem}.png", dpi=300, bbox_inches="tight")
        plt.close(fig)


def save_root_contact_sheet(output_root: Path) -> None:
    figure_dir_pdf = output_root / "figures" / "pdf"
    figure_dir_png = output_root / "figures" / "png"
    figure_dir_pdf.mkdir(parents=True, exist_ok=True)
    figure_dir_png.mkdir(parents=True, exist_ok=True)

    image_paths = []
    for branch in BRANCHES:
        path = output_root / branch / "figures" / "png" / f"{branch}_A4_readable_overview_context.png"
        if path.exists():
            image_paths.append(path)
    if not image_paths:
        return

    fig, axes = plt.subplots(len(image_paths), 1, figsize=(11.69, 8.27 * len(image_paths)))
    if len(image_paths) == 1:
        axes = [axes]
    for ax, path in zip(axes, image_paths):
        img = plt.imread(path)
        ax.imshow(img)
        ax.set_title(path.stem, fontsize=14, weight="bold")
        ax.axis("off")
    fig.tight_layout()
    fig.savefig(figure_dir_pdf / "all_branches_A4_readable_context_contact_sheet.pdf", dpi=260, bbox_inches="tight")
    fig.savefig(figure_dir_png / "all_branches_A4_readable_context_contact_sheet.png", dpi=260, bbox_inches="tight")
    plt.close(fig)


def render_branch(branch: str) -> None:
    branch_dir = OUTPUT_ROOT / branch
    h5ad_path = branch_dir / f"adata_{branch}_reference_v1_5_branchwise_l3override_r50_20260708.h5ad"
    if not h5ad_path.exists():
        raise FileNotFoundError(h5ad_path)
    adata = sc.read_h5ad(h5ad_path)
    if UMAP_KEY not in adata.obsm:
        raise KeyError(f"{h5ad_path} missing {UMAP_KEY}")
    ensure_leiden(adata)

    save_overview_pages(adata, branch, branch_dir)
    save_override_pages(adata, branch, branch_dir)
    save_heatmap_pages(adata, branch, branch_dir)
    save_cluster_table_pages(adata, branch, branch_dir)


def main() -> None:
    for branch in BRANCHES:
        render_branch(branch)
    save_root_contact_sheet(OUTPUT_ROOT)


if __name__ == "__main__":
    main()
