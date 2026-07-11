#!/usr/bin/env python3
"""Build review-ready visualization bundles for non-stromal L2 reruns."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import seaborn as sns


EXP_ROOT = Path(
    "/home/h2048/docs/experiments/EXP-20260708-airway-nonstromal-l2-rerun-after-review"
)
RUNTIME_ROOT = EXP_ROOT / "runtime" / "nonstromal_l2_review_visuals_20260710"
RUNTIME_ROOT.mkdir(parents=True, exist_ok=True)


@dataclass(frozen=True)
class LineageConfig:
    lineage: str
    h5ad_path: Path
    output_root: Path


CONFIGS = [
    LineageConfig(
        lineage="myeloid",
        h5ad_path=Path(
            "/home/h2048/data/py/0708/myeloid_scvi_scanvi_l2_review_rerun_20260708/adata_myeloid_refined_FINAL.h5ad"
        ),
        output_root=Path("/home/h2048/data/py/0708/myeloid_scvi_scanvi_l2_review_rerun_20260708"),
    ),
    LineageConfig(
        lineage="tnk",
        h5ad_path=Path(
            "/home/h2048/data/py/0708/tnk_scvi_scanvi_l2_review_rerun_20260708/adata_tnk_scanvi_l2_review_rerun_20260708.h5ad"
        ),
        output_root=Path("/home/h2048/data/py/0708/tnk_scvi_scanvi_l2_review_rerun_20260708"),
    ),
    LineageConfig(
        lineage="epithelial",
        h5ad_path=Path(
            "/home/h2048/data/py/0708/epithelial_scvi_scanvi_l2_review_rerun_20260708/epithelial_scanvi_l2_review_rerun_20260708_SELF_for_R.h5ad"
        ),
        output_root=Path("/home/h2048/data/py/0708/epithelial_scvi_scanvi_l2_review_rerun_20260708"),
    ),
]


REVIEWED_L2_COL = "cell_type_L2_reviewed_20260708"
PRED_L2_COL = "scanvi_pred_L2_reviewed"
REVIEWED_L3_COL = "cell_type_L3_reviewed_20260708"
REVIEWED_L3_HAT_COL = "cell_type_L3_reviewed_hat_20260708"
PRE_L2_COL = "pre_review_l2_20260708"
PRE_L3_COL = "pre_review_l3_20260708"
TISSUE_COL = "tissue"
SAMPLE_COL = "sample"
LEIDEN_COL = "leiden_r1_0_review_20260708"
OVERRIDE_FLAG_COL = "review_override_flag_20260708"
OVERRIDE_CLUSTER_COL = "review_override_cluster_20260708"


def ensure_panel_dirs(root: Path) -> dict[str, Path]:
    panel_dirs = {
        "root": root,
        "pdf": root / "figures" / "pdf",
        "png": root / "figures" / "png",
        "jpg": root / "figures" / "jpg",
        "tables": root / "tables",
    }
    for path in panel_dirs.values():
        path.mkdir(parents=True, exist_ok=True)
    return panel_dirs


def save_figure(fig: plt.Figure, out_dirs: dict[str, Path], stem: str) -> dict[str, Path]:
    paths = {
        "pdf": out_dirs["pdf"] / f"{stem}.pdf",
        "png": out_dirs["png"] / f"{stem}.png",
        "jpg": out_dirs["jpg"] / f"{stem}.jpg",
    }
    fig.savefig(paths["pdf"], bbox_inches="tight", facecolor="white")
    fig.savefig(paths["png"], dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(paths["jpg"], dpi=220, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return paths


def resolve_umap_key(adata_obj: ad.AnnData) -> str:
    for key in [
        "X_umap_review_20260708",
        "X_umap_scanvi",
        "X_umap_refined",
        "X_umap_major",
        "X_umap_fine",
        "X_umap",
        "X_umap_scvi",
    ]:
        if key in adata_obj.obsm:
            return key
    raise KeyError("No usable UMAP embedding found.")


def build_palette(values: pd.Series, preferred: list[str] | None = None) -> dict[str, tuple[float, float, float]]:
    categories = preferred[:] if preferred else sorted(values.astype(str).unique().tolist())
    observed = set(values.astype(str).unique().tolist())
    categories = [cat for cat in categories if cat in observed]
    extras = sorted(observed.difference(categories))
    categories.extend(extras)
    colors = sns.color_palette("tab20", n_colors=max(len(categories), 3))
    return {cat: colors[i] for i, cat in enumerate(categories)}


def prepare_preview_df(cfg: LineageConfig, max_cells: int | None = None) -> tuple[pd.DataFrame, dict[str, object]]:
    adata_obj = ad.read_h5ad(cfg.h5ad_path, backed="r")
    umap_key = resolve_umap_key(adata_obj)
    coords = np.asarray(adata_obj.obsm[umap_key])
    obs = adata_obj.obs[
        [
            REVIEWED_L2_COL,
            PRED_L2_COL,
            REVIEWED_L3_COL,
            REVIEWED_L3_HAT_COL,
            PRE_L2_COL,
            PRE_L3_COL,
            TISSUE_COL,
            SAMPLE_COL,
            LEIDEN_COL,
            OVERRIDE_FLAG_COL,
            OVERRIDE_CLUSTER_COL,
        ]
    ].copy()
    obs["cell_id"] = obs.index.astype(str)
    obs["umap_1"] = coords[:, 0]
    obs["umap_2"] = coords[:, 1]
    obs[OVERRIDE_FLAG_COL] = obs[OVERRIDE_FLAG_COL].astype(str)
    obs["override_applied"] = obs[OVERRIDE_FLAG_COL].eq("override_20260708")
    obs["review_pred_match"] = obs[REVIEWED_L2_COL].astype(str).eq(obs[PRED_L2_COL].astype(str))
    obs["review_status"] = np.where(
        obs["override_applied"] & obs["review_pred_match"],
        "override_match",
        np.where(
            obs["override_applied"] & ~obs["review_pred_match"],
            "override_mismatch",
            "unchanged",
        ),
    )

    n_total = int(obs.shape[0])
    override_df = obs.loc[obs["override_applied"]].copy()
    unchanged_df = obs.loc[~obs["override_applied"]].copy()
    if max_cells is not None and n_total > max_cells and unchanged_df.shape[0] > 0:
        keep_n = max(max_cells - override_df.shape[0], 20000)
        keep_n = min(keep_n, unchanged_df.shape[0])
        sampled_unchanged = unchanged_df.sample(n=keep_n, random_state=42)
        preview_df = pd.concat([override_df, sampled_unchanged], axis=0)
        preview_downsampled = True
    else:
        preview_df = obs.copy()
        preview_downsampled = False
    preview_df = preview_df.sort_values("cell_id").reset_index(drop=True)

    metrics = {
        "lineage": cfg.lineage,
        "umap_key_used": umap_key,
        "n_total_cells": n_total,
        "n_preview_cells": int(preview_df.shape[0]),
        "preview_downsampled": preview_downsampled,
        "n_override_cells": int(obs["override_applied"].sum()),
        "override_concordance_rate": float(
            obs.loc[obs["override_applied"], "review_pred_match"].mean()
        ),
        "all_cell_concordance_rate": float(obs["review_pred_match"].mean()),
    }
    adata_obj.file.close()
    return preview_df, metrics


def plot_umap_panel(
    ax: plt.Axes,
    df: pd.DataFrame,
    color_col: str,
    title: str,
    palette: dict[str, tuple[float, float, float]],
) -> None:
    for category, sub_df in df.groupby(color_col, sort=False, observed=True):
        ax.scatter(
            sub_df["umap_1"],
            sub_df["umap_2"],
            s=2,
            alpha=0.72,
            linewidths=0,
            rasterized=True,
            color=palette[str(category)],
            label=str(category),
        )
    ax.set_title(title, fontsize=11)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def add_axis_legend(
    ax: plt.Axes,
    palette: dict[str, tuple[float, float, float]],
    max_items: int | None = None,
) -> None:
    items = list(palette.items())
    if max_items is not None:
        items = items[:max_items]
    handles = [
        Line2D([0], [0], marker="o", color=color, linestyle="", markersize=5, label=label)
        for label, color in items
    ]
    ax.legend(
        handles=handles,
        loc="upper left",
        bbox_to_anchor=(1.01, 1.0),
        frameon=False,
        fontsize=7,
        borderaxespad=0,
    )


def render_contact_sheet(
    lineage: str,
    df: pd.DataFrame,
    out_dirs: dict[str, Path],
    metrics: dict[str, object],
) -> dict[str, Path]:
    reviewed_palette = build_palette(df[REVIEWED_L2_COL])
    pred_palette = {k: reviewed_palette.get(k, v) for k, v in build_palette(df[PRED_L2_COL]).items()}
    tissue_palette = build_palette(
        df[TISSUE_COL],
        preferred=["nose", "sinus", "respiratory airway", "lung parenchyma"],
    )
    leiden_palette = build_palette(df[LEIDEN_COL].astype(str))
    status_palette = {
        "override_match": sns.color_palette("Set2", 3)[0],
        "override_mismatch": sns.color_palette("Set2", 3)[1],
        "unchanged": (0.78, 0.78, 0.78),
    }

    fig, axes = plt.subplots(2, 3, figsize=(18, 11))
    panels = [
        (REVIEWED_L2_COL, "Reviewed L2", reviewed_palette),
        (PRED_L2_COL, "Predicted L2", pred_palette),
        ("review_status", "Override Status", status_palette),
        (TISSUE_COL, "Tissue", tissue_palette),
        (LEIDEN_COL, "Leiden r=1.0", leiden_palette),
        (REVIEWED_L3_HAT_COL, "Reviewed L3 Hat", build_palette(df[REVIEWED_L3_HAT_COL])),
    ]
    for ax, (col, title, palette) in zip(axes.flatten(), panels):
        plot_umap_panel(ax, df, col, title, palette)
        add_axis_legend(ax, palette, max_items=12 if col == REVIEWED_L3_HAT_COL else None)

    fig.suptitle(
        (
            f"{lineage} L2 review rerun overview\n"
            f"preview_cells={metrics['n_preview_cells']}/{metrics['n_total_cells']}, "
            f"override_cells={metrics['n_override_cells']}, "
            f"override_concordance={metrics['override_concordance_rate']:.3f}"
        ),
        fontsize=14,
        y=1.02,
    )
    return save_figure(fig, out_dirs, f"{lineage}_l2_review_overview_contact_sheet_20260710")


def render_review_vs_pred_heatmap(
    lineage: str,
    full_df: pd.DataFrame,
    out_dirs: dict[str, Path],
) -> dict[str, Path]:
    counts = pd.crosstab(full_df[REVIEWED_L2_COL].astype(str), full_df[PRED_L2_COL].astype(str))
    row_frac = counts.div(counts.sum(axis=1), axis=0).fillna(0.0)
    fig, axes = plt.subplots(1, 2, figsize=(16, 6))
    sns.heatmap(counts, cmap="YlGnBu", ax=axes[0], annot=True, fmt="d", cbar_kws={"shrink": 0.7})
    axes[0].set_title("Reviewed vs predicted counts")
    axes[0].set_xlabel("Predicted L2")
    axes[0].set_ylabel("Reviewed L2")

    sns.heatmap(
        row_frac,
        cmap="mako",
        ax=axes[1],
        annot=True,
        fmt=".2f",
        vmin=0.0,
        vmax=1.0,
        cbar_kws={"shrink": 0.7},
    )
    axes[1].set_title("Reviewed vs predicted row fraction")
    axes[1].set_xlabel("Predicted L2")
    axes[1].set_ylabel("Reviewed L2")
    fig.suptitle(f"{lineage} L2 concordance matrix", fontsize=14)

    counts.to_csv(out_dirs["tables"] / f"{lineage}_reviewed_vs_predicted_counts_20260710.tsv", sep="\t")
    row_frac.to_csv(out_dirs["tables"] / f"{lineage}_reviewed_vs_predicted_row_fraction_20260710.tsv", sep="\t")
    return save_figure(fig, out_dirs, f"{lineage}_l2_reviewed_vs_predicted_heatmap_20260710")


def render_tissue_composition(
    lineage: str,
    full_df: pd.DataFrame,
    out_dirs: dict[str, Path],
) -> dict[str, Path]:
    counts = pd.crosstab(full_df[TISSUE_COL].astype(str), full_df[REVIEWED_L2_COL].astype(str))
    props = counts.div(counts.sum(axis=1), axis=0).fillna(0.0)
    palette = build_palette(
        pd.Series(props.columns),
        preferred=sorted(props.columns.tolist()),
    )

    fig, ax = plt.subplots(figsize=(13, 6))
    left = np.zeros(props.shape[0], dtype=float)
    y = np.arange(props.shape[0])
    for column in props.columns:
        values = props[column].values
        ax.barh(
            y,
            values,
            left=left,
            color=palette[column],
            edgecolor="white",
            linewidth=0.6,
            label=column,
        )
        left += values
    ax.set_yticks(y)
    ax.set_yticklabels(props.index.tolist())
    ax.set_xlim(0, 1.0)
    ax.set_xlabel("Proportion within tissue")
    ax.set_ylabel("Tissue")
    ax.set_title(f"{lineage} reviewed L2 composition by tissue")
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False, fontsize=8)
    ax.grid(axis="x", alpha=0.25, linewidth=0.5)

    counts.to_csv(out_dirs["tables"] / f"{lineage}_tissue_by_reviewed_l2_counts_20260710.tsv", sep="\t")
    props.to_csv(out_dirs["tables"] / f"{lineage}_tissue_by_reviewed_l2_fraction_20260710.tsv", sep="\t")
    return save_figure(fig, out_dirs, f"{lineage}_tissue_reviewed_l2_composition_20260710")


def render_override_summary(
    lineage: str,
    full_df: pd.DataFrame,
    out_dirs: dict[str, Path],
) -> dict[str, Path]:
    override_df = full_df.loc[full_df["override_applied"]].copy()
    override_df = override_df.loc[override_df[OVERRIDE_CLUSTER_COL].notna()].copy()
    override_df[OVERRIDE_CLUSTER_COL] = override_df[OVERRIDE_CLUSTER_COL].astype(str)
    if override_df.empty:
        fig, ax = plt.subplots(figsize=(8, 3))
        ax.text(0.5, 0.5, "No override cells available", ha="center", va="center", fontsize=12)
        ax.axis("off")
        pd.DataFrame(
            columns=[
                "review_cluster",
                "n_cells",
                "concordance_rate",
                "dominant_reviewed_l2",
                "dominant_reviewed_l3",
                "dominant_tissue",
            ]
        ).to_csv(out_dirs["tables"] / f"{lineage}_override_cluster_summary_20260710.tsv", sep="\t", index=False)
        return save_figure(fig, out_dirs, f"{lineage}_override_cluster_summary_20260710")

    summary = (
        override_df.groupby(OVERRIDE_CLUSTER_COL, observed=True)
        .agg(
            n_cells=("cell_id", "size"),
            concordance_rate=("review_pred_match", "mean"),
            dominant_reviewed_l2=(REVIEWED_L2_COL, lambda x: x.astype(str).value_counts().index[0]),
            dominant_reviewed_l3=(REVIEWED_L3_HAT_COL, lambda x: x.astype(str).value_counts().index[0]),
            dominant_tissue=(TISSUE_COL, lambda x: x.astype(str).value_counts().index[0]),
        )
        .reset_index()
        .rename(columns={OVERRIDE_CLUSTER_COL: "review_cluster"})
        .sort_values("review_cluster", key=lambda s: s.astype(str))
    )
    concordance_counts = (
        override_df.groupby([OVERRIDE_CLUSTER_COL, "review_pred_match"], observed=True).size().unstack(fill_value=0)
    )
    tissue_props = (
        pd.crosstab(override_df[OVERRIDE_CLUSTER_COL].astype(str), override_df[TISSUE_COL].astype(str))
        .pipe(lambda x: x.div(x.sum(axis=1), axis=0).fillna(0.0))
    )

    fig, axes = plt.subplots(1, 2, figsize=(15, 5.5))
    plot_df = concordance_counts.rename(columns={False: "mismatch", True: "match"}).reindex(
        columns=["match", "mismatch"], fill_value=0
    )
    plot_df.plot(
        kind="bar",
        stacked=True,
        ax=axes[0],
        color={"match": "#4daf4a", "mismatch": "#e41a1c"},
        edgecolor="white",
        linewidth=0.5,
    )
    axes[0].set_title("Override cluster concordance")
    axes[0].set_xlabel("Review cluster")
    axes[0].set_ylabel("Cells")
    axes[0].legend(frameon=False)

    sns.heatmap(
        tissue_props,
        cmap="crest",
        annot=True,
        fmt=".2f",
        vmin=0.0,
        vmax=1.0,
        ax=axes[1],
        cbar_kws={"shrink": 0.7},
    )
    axes[1].set_title("Override cluster tissue fraction")
    axes[1].set_xlabel("Tissue")
    axes[1].set_ylabel("Review cluster")

    summary.to_csv(out_dirs["tables"] / f"{lineage}_override_cluster_summary_20260710.tsv", sep="\t", index=False)
    concordance_counts.to_csv(
        out_dirs["tables"] / f"{lineage}_override_cluster_concordance_counts_20260710.tsv", sep="\t"
    )
    tissue_props.to_csv(
        out_dirs["tables"] / f"{lineage}_override_cluster_tissue_fraction_20260710.tsv", sep="\t"
    )
    return save_figure(fig, out_dirs, f"{lineage}_override_cluster_summary_20260710")


def render_global_contact_sheet(manifest: pd.DataFrame, out_dirs: dict[str, Path]) -> dict[str, Path]:
    fig, axes = plt.subplots(len(manifest), 3, figsize=(18, 6 * len(manifest)))
    if len(manifest) == 1:
        axes = np.asarray([axes])
    columns = [
        ("overview_png", "Overview"),
        ("heatmap_png", "Concordance"),
        ("override_png", "Override Summary"),
    ]
    for row_idx, (_, row) in enumerate(manifest.iterrows()):
        for col_idx, (field, title) in enumerate(columns):
            ax = axes[row_idx, col_idx]
            image = mpimg.imread(row[field])
            ax.imshow(image)
            ax.set_title(f"{row['lineage']} | {title}", fontsize=12)
            ax.axis("off")
    fig.suptitle("Non-stromal L2 review rerun visual bundle", fontsize=16, y=1.01)
    return save_figure(fig, out_dirs, "all_lineages_contact_sheet_20260710")


def write_status(manifest: pd.DataFrame, out_root: Path) -> None:
    lines = [
        "# Non-stromal L2 review visual bundle 20260710",
        "",
        "- 状态: completed",
        "- 范围: myeloid / tnk / epithelial",
        "- 来源对象: 20260708 L2 review rerun final h5ad",
        "- 说明: UMAP contact sheet 为 review-ready 可视化；当 preview_downsampled=True 时，仅对非 override 背景细胞做预览下采样，统计图仍基于全量细胞。",
        "",
    ]
    for _, row in manifest.iterrows():
        lines.extend(
            [
                f"## {row['lineage']}",
                f"- final_h5ad: {row['h5ad_path']}",
                f"- umap_key_used: {row['umap_key_used']}",
                f"- preview_cells: {row['n_preview_cells']} / {row['n_total_cells']}",
                f"- preview_downsampled: {row['preview_downsampled']}",
                f"- override_cells: {row['n_override_cells']}",
                f"- override_concordance_rate: {row['override_concordance_rate']:.4f}",
                f"- all_cell_concordance_rate: {row['all_cell_concordance_rate']:.4f}",
                "",
            ]
        )
    (out_root / "status_zh.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    runtime_dirs = ensure_panel_dirs(RUNTIME_ROOT)
    manifest_rows: list[dict[str, object]] = []

    for cfg in CONFIGS:
        lineage_root = RUNTIME_ROOT / cfg.lineage
        lineage_dirs = ensure_panel_dirs(lineage_root)
        preview_df, metrics = prepare_preview_df(cfg)

        adata_obj = ad.read_h5ad(cfg.h5ad_path, backed="r")
        full_obs = adata_obj.obs[
            [
                REVIEWED_L2_COL,
                PRED_L2_COL,
                REVIEWED_L3_COL,
                REVIEWED_L3_HAT_COL,
                PRE_L2_COL,
                PRE_L3_COL,
                TISSUE_COL,
                SAMPLE_COL,
                LEIDEN_COL,
                OVERRIDE_FLAG_COL,
                OVERRIDE_CLUSTER_COL,
            ]
        ].copy()
        full_obs["cell_id"] = full_obs.index.astype(str)
        full_obs[OVERRIDE_FLAG_COL] = full_obs[OVERRIDE_FLAG_COL].astype(str)
        full_obs["override_applied"] = full_obs[OVERRIDE_FLAG_COL].eq("override_20260708")
        full_obs["review_pred_match"] = full_obs[REVIEWED_L2_COL].astype(str).eq(full_obs[PRED_L2_COL].astype(str))
        full_obs["review_status"] = np.where(
            full_obs["override_applied"] & full_obs["review_pred_match"],
            "override_match",
            np.where(
                full_obs["override_applied"] & ~full_obs["review_pred_match"],
                "override_mismatch",
                "unchanged",
            ),
        )
        full_obs.to_csv(lineage_dirs["tables"] / f"{cfg.lineage}_preview_metadata_20260710.tsv", sep="\t", index=False)
        adata_obj.file.close()

        overview_paths = render_contact_sheet(cfg.lineage, preview_df, lineage_dirs, metrics)
        heatmap_paths = render_review_vs_pred_heatmap(cfg.lineage, full_obs, lineage_dirs)
        composition_paths = render_tissue_composition(cfg.lineage, full_obs, lineage_dirs)
        override_paths = render_override_summary(cfg.lineage, full_obs, lineage_dirs)

        row = {
            "lineage": cfg.lineage,
            "h5ad_path": str(cfg.h5ad_path),
            **metrics,
            "overview_pdf": str(overview_paths["pdf"]),
            "overview_png": str(overview_paths["png"]),
            "overview_jpg": str(overview_paths["jpg"]),
            "heatmap_png": str(heatmap_paths["png"]),
            "composition_png": str(composition_paths["png"]),
            "override_png": str(override_paths["png"]),
        }
        manifest_rows.append(row)

    manifest = pd.DataFrame(manifest_rows)
    manifest.to_csv(runtime_dirs["tables"] / "nonstromal_l2_review_visual_manifest_20260710.tsv", sep="\t", index=False)
    global_paths = render_global_contact_sheet(manifest, runtime_dirs)
    manifest["global_contact_sheet_png"] = str(global_paths["png"])
    manifest.to_csv(runtime_dirs["tables"] / "nonstromal_l2_review_visual_manifest_20260710.tsv", sep="\t", index=False)
    write_status(manifest, RUNTIME_ROOT)


if __name__ == "__main__":
    main()
