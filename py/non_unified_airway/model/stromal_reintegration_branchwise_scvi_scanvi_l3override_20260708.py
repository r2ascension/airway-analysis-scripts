#!/usr/bin/env python3
"""Retrain stromal branch-wise scVI/scANVI with cell-level L3 overrides."""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import sys
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns


BASE_SCRIPT = Path("/home/h2048/script/py/stromal_reintegration_branchwise_scvi_scanvi_20260407_v1_5.py")
LEGACY_HAT_TABLE = Path(
    "/home/h2048/docs/experiments/EXP-20260707-airway-fig2-5-full-panel-review/runtime/"
    "stromal_review_findallmarker_20260708/review_cluster_legacy_style_new_hats_20260708.tsv"
)
DEFAULT_INPUT_H5AD = Path(
    "/home/h2048/data/py/0120/stromal_analysis_unified/results/subcluster_unified_v2_20260128/"
    "adata_stromal_subclustered_FINAL_v2_20260128.h5ad"
)
DEFAULT_OUTPUT_DIR = Path(
    "/home/h2048/data/py/0708/stromal_reintegration_v1_5_branchwise_l3override_r50_20260708"
)

PIPELINE_VERSION = "v1.5-branchwise-l3override"
PIPELINE_DATE = "2026-07-08"
PIPELINE_TAG = "v1_5_branchwise_l3override_r50_20260708"
OVERRIDE_FLAG_COL = "l3_override_flag_20260708"
OVERRIDE_LINEAGE_COL = "l3_override_lineage_20260708"
OVERRIDE_CLUSTER_COL = "l3_override_review_cluster_20260708"
PRE_L2_COL = "cell_type_L2_pre_override_20260708"
PRE_L3_COL = "cell_type_L3_pre_override_20260708"

REVIEW_LINEAGES = {
    "stromal_fibroblast": {
        "core_path": Path("/home/h2048/data/coredata0524/stromal_fibroblast_tissue_comparison_final_fullgene.h5ad"),
    },
    "stromal_smc": {
        "core_path": Path("/home/h2048/data/coredata0524/stromal_smc_tissue_comparison_final_fullgene.h5ad"),
    },
}


def load_base_module():
    spec = importlib.util.spec_from_file_location("stromal_branchwise_base_20260407", BASE_SCRIPT)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Unable to load base script: {BASE_SCRIPT}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


base = load_base_module()
base.PIPELINE_VERSION = PIPELINE_VERSION
base.PIPELINE_DATE = PIPELINE_DATE
base.PIPELINE_TAG = PIPELINE_TAG


def ensure_dirs(root: Path) -> dict[str, Path]:
    dirs = {
        "root": root,
        "tables": root / "tables",
        "fig_pdf": root / "figures" / "pdf",
        "fig_png": root / "figures" / "png",
    }
    for path in dirs.values():
        path.mkdir(parents=True, exist_ok=True)
    return dirs


def infer_l2_from_l3(label: str) -> str:
    if label.startswith("Fibro_"):
        return "Fibroblast"
    if label.startswith("Muscle_pericyte"):
        return "Pericyte"
    if label.startswith("Muscle_smooth") or label.startswith("Muscle_perivascular"):
        return "Smooth_Muscle"
    if label.startswith("Endothelia_"):
        return "Endothelial"
    return "Unresolved"


def compute_review_clusters(adata) -> str:
    key = "leiden_scanvi_r1p0"
    if key in adata.obs.columns:
        return key
    tmp = sc.AnnData(X=adata.obsm["X_scanvi"])
    old_n_jobs = sc.settings.n_jobs
    try:
        # Keep this step single-threaded so the review-cluster carrier matches
        # the already-audited 20260707/20260708 stromal review package.
        sc.settings.n_jobs = 1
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
    finally:
        sc.settings.n_jobs = old_n_jobs
    return key


def load_override_specs() -> pd.DataFrame:
    df = pd.read_csv(LEGACY_HAT_TABLE, sep="\t")
    df["cluster"] = df["cluster"].astype(str)
    df["new_cell_type_L3"] = df["legacy_style_new_hat"].astype(str)
    df["new_cell_type_L2"] = df["new_cell_type_L3"].map(infer_l2_from_l3)
    return df[["lineage", "cluster", "new_cell_type_L2", "new_cell_type_L3", "rationale_zh"]].copy()


def build_override_table(output_dir: Path) -> pd.DataFrame:
    dirs = ensure_dirs(output_dir)
    spec_df = load_override_specs()
    rows: list[pd.DataFrame] = []

    for lineage, cfg in REVIEW_LINEAGES.items():
        adata = sc.read_h5ad(cfg["core_path"])
        key = compute_review_clusters(adata)
        lineage_specs = spec_df[spec_df["lineage"] == lineage].copy()
        for _, spec in lineage_specs.iterrows():
            mask = adata.obs[key].astype(str) == str(spec["cluster"])
            if int(mask.sum()) == 0:
                continue
            sub = adata.obs.loc[
                mask,
                [
                    "cell_type_L2",
                    "cell_type_L3",
                    "cell_type_scanvi_pred",
                    "source_cluster_id",
                    "sample",
                    "dataset",
                    "tissue",
                ],
            ].copy()
            sub["lineage"] = lineage
            sub["review_cluster"] = str(spec["cluster"])
            sub["new_cell_type_L2"] = spec["new_cell_type_L2"]
            sub["new_cell_type_L3"] = spec["new_cell_type_L3"]
            sub["override_reason_zh"] = spec["rationale_zh"]
            sub["core_obs_name"] = sub.index.astype(str)
            rows.append(sub.reset_index(drop=False).rename(columns={"index": "obs_name"}))

    if not rows:
        raise RuntimeError("No override cells were collected from coredata0524.")

    override_df = pd.concat(rows, ignore_index=True)
    override_df["obs_name"] = override_df["obs_name"].astype(str)
    override_df = override_df.rename(
        columns={
            "cell_type_L2": "core_cell_type_L2",
            "cell_type_L3": "core_cell_type_L3",
            "cell_type_scanvi_pred": "core_scanvi_pred",
        }
    )
    override_df["changed_vs_core_L3"] = override_df["core_cell_type_L3"].astype(str) != override_df["new_cell_type_L3"].astype(str)
    override_df = override_df.sort_values(["lineage", "review_cluster", "obs_name"]).reset_index(drop=True)
    override_df.to_csv(dirs["tables"] / "cell_level_l3_overrides_20260708.tsv", sep="\t", index=False)

    summary = (
        override_df.groupby(["lineage", "review_cluster", "new_cell_type_L2", "new_cell_type_L3", "tissue"], dropna=False)
        .size()
        .rename("n_cells")
        .reset_index()
        .sort_values(["lineage", "review_cluster", "n_cells"], ascending=[True, True, False])
    )
    summary.to_csv(dirs["tables"] / "cell_level_l3_overrides_summary_20260708.tsv", sep="\t", index=False)

    source_mix = (
        override_df.groupby(["lineage", "review_cluster", "source_cluster_id", "new_cell_type_L3"], dropna=False)
        .size()
        .rename("n_cells")
        .reset_index()
        .sort_values(["lineage", "review_cluster", "n_cells"], ascending=[True, True, False])
    )
    source_mix.to_csv(dirs["tables"] / "cell_level_l3_overrides_by_source_cluster_20260708.tsv", sep="\t", index=False)
    return override_df.set_index("obs_name")


def apply_cell_level_overrides(adata, override_df: pd.DataFrame, output_dir: Path) -> dict[str, int]:
    dirs = ensure_dirs(output_dir)
    adata.obs[PRE_L2_COL] = adata.obs[base.OUT_L2].astype(str).values
    adata.obs[PRE_L3_COL] = adata.obs[base.OUT_L3].astype(str).values
    adata.obs[OVERRIDE_FLAG_COL] = "no_override"
    adata.obs[OVERRIDE_LINEAGE_COL] = ""
    adata.obs[OVERRIDE_CLUSTER_COL] = ""

    matched = pd.Index(adata.obs_names.astype(str)).intersection(override_df.index.astype(str))
    if len(matched) == 0:
        raise RuntimeError("Override table has zero overlap with training input.")

    adata.obs.loc[matched, base.OUT_L2] = override_df.loc[matched, "new_cell_type_L2"].astype(str).values
    adata.obs.loc[matched, base.OUT_L3] = override_df.loc[matched, "new_cell_type_L3"].astype(str).values
    adata.obs.loc[matched, base.OUT_L1] = "Stromal"
    adata.obs.loc[matched, "annot_action"] = "OVERRIDE_20260708"
    adata.obs.loc[matched, OVERRIDE_FLAG_COL] = "override_20260708"
    adata.obs.loc[matched, OVERRIDE_LINEAGE_COL] = override_df.loc[matched, "lineage"].astype(str).values
    adata.obs.loc[matched, OVERRIDE_CLUSTER_COL] = override_df.loc[matched, "review_cluster"].astype(str).values

    for col in [base.OUT_L1, base.OUT_L2, base.OUT_L3, PRE_L2_COL, PRE_L3_COL, OVERRIDE_FLAG_COL, OVERRIDE_LINEAGE_COL, OVERRIDE_CLUSTER_COL]:
        adata.obs[col] = pd.Categorical(adata.obs[col].astype(str))

    summary = (
        adata.obs.loc[matched, [PRE_L2_COL, PRE_L3_COL, base.OUT_L2, base.OUT_L3, "source_cluster_id", "tissue", OVERRIDE_LINEAGE_COL, OVERRIDE_CLUSTER_COL]]
        .copy()
        .groupby([OVERRIDE_LINEAGE_COL, OVERRIDE_CLUSTER_COL, PRE_L3_COL, base.OUT_L3, "source_cluster_id", "tissue"], dropna=False)
        .size()
        .rename("n_cells")
        .reset_index()
        .sort_values([OVERRIDE_LINEAGE_COL, OVERRIDE_CLUSTER_COL, "n_cells"], ascending=[True, True, False])
    )
    summary.to_csv(dirs["tables"] / "override_applied_summary_from_training_input_20260708.tsv", sep="\t", index=False)
    return {"n_override_cells": int(len(matched)), "n_input_cells": int(adata.n_obs)}


def compute_umap_named(adata, rep_key: str, random_seed: int = base.RANDOM_SEED) -> None:
    neighbors_key = f"neighbors_{rep_key}"
    sc.pp.neighbors(adata, use_rep=rep_key, n_neighbors=30, random_state=random_seed, key_added=neighbors_key)
    sc.tl.umap(adata, neighbors_key=neighbors_key, random_state=random_seed)
    coords = np.asarray(adata.obsm["X_umap"]).copy()
    if rep_key == "X_scvi":
        adata.obsm["X_umap_scvi"] = coords
    elif rep_key == "X_scanvi":
        adata.obsm["X_umap_scanvi"] = coords
        adata.obsm["X_umap_scanvi_corrected"] = coords
    else:
        adata.obsm[f"X_umap_{rep_key.lower().replace('x_', '')}"] = coords


def compute_cluster_annotation_table(adata) -> pd.DataFrame:
    key = compute_review_clusters(adata)
    rows = []
    cluster_series = adata.obs[key].astype(str)
    for cluster in sorted(cluster_series.unique(), key=lambda x: (len(x), x)):
        mask = cluster_series == cluster
        sub = adata.obs.loc[mask]
        dominant_l3 = sub[base.OUT_L3].astype(str).value_counts()
        dominant_pred = sub["cell_type_scanvi_pred"].astype(str).value_counts()
        dominant_tissue = sub["tissue"].astype(str).value_counts() if "tissue" in sub.columns else pd.Series(dtype=int)
        mismatch = np.mean(sub[base.OUT_L3].astype(str).values != sub["cell_type_scanvi_pred"].astype(str).values) * 100.0
        rows.append(
            {
                "cluster": cluster,
                "n_cells": int(mask.sum()),
                "mismatch_fraction_pct": float(mismatch),
                "dominant_cell_type_L3": dominant_l3.index[0] if not dominant_l3.empty else "",
                "dominant_cell_type_L3_frac_pct": float(dominant_l3.iloc[0] / len(sub) * 100.0) if not dominant_l3.empty else 0.0,
                "dominant_scanvi_pred": dominant_pred.index[0] if not dominant_pred.empty else "",
                "dominant_scanvi_pred_frac_pct": float(dominant_pred.iloc[0] / len(sub) * 100.0) if not dominant_pred.empty else 0.0,
                "dominant_tissue": dominant_tissue.index[0] if not dominant_tissue.empty else "",
                "dominant_tissue_frac_pct": float(dominant_tissue.iloc[0] / len(sub) * 100.0) if not dominant_tissue.empty else 0.0,
                "top3_cell_type_L3": "; ".join(f"{k}:{v}" for k, v in dominant_l3.head(3).items()),
                "top3_scanvi_pred": "; ".join(f"{k}:{v}" for k, v in dominant_pred.head(3).items()),
                "top3_tissue": "; ".join(f"{k}:{v}" for k, v in dominant_tissue.head(3).items()),
            }
        )
    return pd.DataFrame(rows).sort_values("n_cells", ascending=False).reset_index(drop=True)


def save_umap_grid(adata, branch_name: str, branch_dir: Path) -> None:
    basis = "umap_scanvi" if "X_umap_scanvi" in adata.obsm else "umap"
    fig, axes = plt.subplots(2, 3, figsize=(11.69, 8.27))
    panels = [
        ("tissue", "Tissue"),
        (PRE_L3_COL, "Pre-override L3"),
        (base.OUT_L3, "Override-applied L3"),
        ("scanvi_label", "scANVI train label"),
        ("cell_type_scanvi_pred", "scANVI prediction"),
        ("leiden_scanvi_r1p0", "scanvi Leiden r1.0"),
    ]
    for ax, (color, title) in zip(axes.flat, panels):
        sc.pl.embedding(
            adata,
            basis=basis,
            color=color,
            ax=ax,
            show=False,
            frameon=False,
            size=5,
            legend_loc="right margin",
            legend_fontsize=6,
            title=title,
        )
    fig.suptitle(f"{branch_name} | scanvi UMAP A4 overview", fontsize=14, weight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.985])
    fig.savefig(branch_dir / "figures" / "pdf" / f"{branch_name}_A4_scanvi_overview.pdf", dpi=260, bbox_inches="tight")
    fig.savefig(branch_dir / "figures" / "png" / f"{branch_name}_A4_scanvi_overview.png", dpi=260, bbox_inches="tight")
    plt.close(fig)


def save_override_focus_page(adata, branch_name: str, branch_dir: Path) -> None:
    basis = "umap_scanvi" if "X_umap_scanvi" in adata.obsm else "umap"
    coords = np.asarray(adata.obsm["X_umap_scanvi"] if "X_umap_scanvi" in adata.obsm else adata.obsm["X_umap"])
    override_mask = adata.obs[OVERRIDE_FLAG_COL].astype(str) == "override_20260708"
    if int(override_mask.sum()) == 0:
        return

    fig = plt.figure(figsize=(11.69, 8.27))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.1, 1.0], width_ratios=[1.15, 1.0])
    ax0 = fig.add_subplot(gs[0, 0])
    ax1 = fig.add_subplot(gs[0, 1])
    ax2 = fig.add_subplot(gs[1, 0])
    ax3 = fig.add_subplot(gs[1, 1])

    ax0.scatter(coords[:, 0], coords[:, 1], c="#d9d9d9", s=5, alpha=0.12, linewidths=0, rasterized=True)
    sub = adata.obs.loc[override_mask, [base.OUT_L3, "tissue", "source_cluster_id"]].copy()
    labels = sub[base.OUT_L3].astype(str)
    palette = sns.color_palette("Set2", n_colors=max(3, labels.nunique()))
    color_map = dict(zip(sorted(labels.unique()), palette))
    for label in sorted(labels.unique()):
        mask = override_mask & (adata.obs[base.OUT_L3].astype(str) == label)
        ax0.scatter(coords[mask, 0], coords[mask, 1], s=8, alpha=0.95, linewidths=0, rasterized=True, c=[color_map[label]], label=label)
    ax0.set_title("Override cells highlighted", fontsize=12, weight="bold")
    ax0.set_xticks([])
    ax0.set_yticks([])
    ax0.legend(frameon=False, fontsize=7, loc="upper left", bbox_to_anchor=(1.01, 1.0))

    sc.pl.embedding(
        adata[override_mask].copy(),
        basis=basis,
        color="tissue",
        ax=ax1,
        show=False,
        frameon=False,
        size=16,
        legend_loc="right margin",
        legend_fontsize=7,
        title="Override cells by tissue",
    )

    source_counts = sub["source_cluster_id"].astype(str).value_counts().head(10).sort_values(ascending=True)
    ax2.barh(source_counts.index, source_counts.values, color="#6baed6")
    ax2.set_title("Top source clusters among override cells", fontsize=12, weight="bold")
    ax2.set_xlabel("Cells")
    ax2.tick_params(axis="y", labelsize=8)

    flow = (
        adata.obs.loc[override_mask, [PRE_L3_COL, base.OUT_L3, "cell_type_scanvi_pred"]]
        .astype(str)
        .groupby([PRE_L3_COL, base.OUT_L3, "cell_type_scanvi_pred"], dropna=False)
        .size()
        .rename("n_cells")
        .reset_index()
        .sort_values("n_cells", ascending=False)
        .head(12)
    )
    ax3.axis("off")
    ax3.set_title("Top old -> new -> pred flows", fontsize=12, weight="bold")
    table_rows = [
        [row[PRE_L3_COL], row[base.OUT_L3], row["cell_type_scanvi_pred"], int(row["n_cells"])]
        for _, row in flow.iterrows()
    ]
    table = ax3.table(
        cellText=table_rows,
        colLabels=["Pre-L3", "New L3", "Prediction", "n"],
        cellLoc="left",
        loc="center",
    )
    table.auto_set_font_size(False)
    table.set_fontsize(7)
    table.scale(1, 1.15)

    fig.suptitle(f"{branch_name} | override-focused review", fontsize=14, weight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.985])
    fig.savefig(branch_dir / "figures" / "pdf" / f"{branch_name}_A4_override_focus.pdf", dpi=260, bbox_inches="tight")
    fig.savefig(branch_dir / "figures" / "png" / f"{branch_name}_A4_override_focus.png", dpi=260, bbox_inches="tight")
    plt.close(fig)


def save_confusion_heatmaps(adata, branch_name: str, branch_dir: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(11.69, 5.2))
    crosstab1 = pd.crosstab(
        adata.obs[base.OUT_L3].astype(str),
        adata.obs["cell_type_scanvi_pred"].astype(str),
        normalize="index",
    )
    sns.heatmap(crosstab1, cmap="Blues", ax=axes[0], cbar=True, vmin=0, vmax=1)
    axes[0].set_title("New L3 vs scANVI prediction", fontsize=12, weight="bold")
    axes[0].set_xlabel("Prediction")
    axes[0].set_ylabel("Override-applied L3")

    crosstab2 = pd.crosstab(
        adata.obs["tissue"].astype(str),
        adata.obs["cell_type_scanvi_pred"].astype(str),
        normalize="index",
    )
    sns.heatmap(crosstab2, cmap="Greens", ax=axes[1], cbar=True, vmin=0, vmax=1)
    axes[1].set_title("Tissue vs scANVI prediction", fontsize=12, weight="bold")
    axes[1].set_xlabel("Prediction")
    axes[1].set_ylabel("Tissue")

    fig.tight_layout()
    fig.savefig(branch_dir / "figures" / "pdf" / f"{branch_name}_prediction_heatmaps.pdf", dpi=260, bbox_inches="tight")
    fig.savefig(branch_dir / "figures" / "png" / f"{branch_name}_prediction_heatmaps.png", dpi=260, bbox_inches="tight")
    plt.close(fig)


def save_cluster_table_page(summary_df: pd.DataFrame, branch_name: str, branch_dir: Path) -> None:
    show_cols = [
        "cluster",
        "n_cells",
        "dominant_cell_type_L3",
        "dominant_scanvi_pred",
        "dominant_tissue",
        "mismatch_fraction_pct",
    ]
    df = summary_df[show_cols].copy().head(16)
    df["mismatch_fraction_pct"] = df["mismatch_fraction_pct"].map(lambda x: f"{x:.1f}")

    fig, ax = plt.subplots(figsize=(11.69, 8.27))
    ax.axis("off")
    ax.set_title(f"{branch_name} | scanvi Leiden r1.0 cluster summary", fontsize=14, weight="bold", pad=18)
    table = ax.table(
        cellText=df.values.tolist(),
        colLabels=["cluster", "n_cells", "dominant L3", "dominant pred", "dominant tissue", "mismatch %"],
        cellLoc="left",
        loc="center",
    )
    table.auto_set_font_size(False)
    table.set_fontsize(8)
    table.scale(1.0, 1.35)
    fig.tight_layout()
    fig.savefig(branch_dir / "figures" / "pdf" / f"{branch_name}_A4_cluster_table.pdf", dpi=260, bbox_inches="tight")
    fig.savefig(branch_dir / "figures" / "png" / f"{branch_name}_A4_cluster_table.png", dpi=260, bbox_inches="tight")
    plt.close(fig)


def save_branch_figures_rich(adata, branch_name: str, branch_dir: Path, skip_figures: bool) -> None:
    if skip_figures:
        return
    ensure_dirs(branch_dir)
    compute_review_clusters(adata)
    summary_df = compute_cluster_annotation_table(adata)
    tables_dir = branch_dir / "tables"
    tables_dir.mkdir(parents=True, exist_ok=True)
    summary_df.to_csv(tables_dir / f"{branch_name}_cluster_annotation_leiden_scanvi_r1p0.tsv", sep="\t", index=False)

    save_umap_grid(adata, branch_name, branch_dir)
    save_override_focus_page(adata, branch_name, branch_dir)
    save_confusion_heatmaps(adata, branch_name, branch_dir)
    save_cluster_table_page(summary_df, branch_name, branch_dir)


def write_root_closeout(output_dir: Path, manifest: dict[str, object], override_summary: dict[str, int]) -> None:
    dirs = ensure_dirs(output_dir)
    lines = [
        f"# Stromal branchwise scVI/scANVI rerun with cell-level L3 overrides ({PIPELINE_DATE})",
        "",
        f"- input: `{manifest['input_h5ad']}`",
        f"- output_dir: `{output_dir}`",
        f"- n_latent: `{manifest['config']['n_latent']}`",
        f"- override_cells: `{override_summary['n_override_cells']}`",
        f"- source_l3_col_used: `{manifest['source_l3_col_used']}`",
        "",
        "## Branches",
    ]
    for branch_name, info in manifest["branches"].items():
        lines.append(
            f"- `{branch_name}`: cells={info['n_cells']}, scanvi_trained={info['scanvi_trained']}, "
            f"reference=`{info['reference_h5ad']}`"
        )
    (dirs["root"] / "README.md").write_text("\n".join(lines) + "\n")


def build_contact_sheet(output_dir: Path, branch_names: list[str]) -> None:
    ensure_dirs(output_dir)
    image_paths = []
    for branch in branch_names:
        path = output_dir / branch / "figures" / "png" / f"{branch}_A4_scanvi_overview.png"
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
        ax.set_title(path.stem, fontsize=12, weight="bold")
        ax.axis("off")
    fig.tight_layout()
    fig.savefig(output_dir / "figures" / "pdf" / "all_branches_contact_sheet.pdf", dpi=220, bbox_inches="tight")
    fig.savefig(output_dir / "figures" / "png" / "all_branches_contact_sheet.png", dpi=220, bbox_inches="tight")
    plt.close(fig)


def run_pipeline(cfg) -> dict[str, object]:
    base.set_seed(base.RANDOM_SEED)
    cfg.output_dir.mkdir(parents=True, exist_ok=True)
    ensure_dirs(cfg.output_dir)

    adata_clean, src_l3_col, tissue_key_available, n_input = base.load_and_clean_input(cfg)
    if cfg.smoke_test:
        override_summary = {"n_override_cells": 0, "n_input_cells": int(adata_clean.n_obs)}
        note = cfg.output_dir / "tables" / "smoke_test_override_note_20260708.txt"
        note.write_text(
            "smoke-test uses synthetic input, so real coredata0524 cell-level overrides were skipped.\n"
        )
    else:
        override_df = build_override_table(cfg.output_dir)
        override_summary = apply_cell_level_overrides(adata_clean, override_df, cfg.output_dir)

    branch_results = {}
    for branch_name, branch_cfg in base.BRANCH_CONFIGS.items():
        branch_results[branch_name] = base.branch_train_and_save(
            adata_clean=adata_clean,
            branch_name=branch_name,
            branch_cfg=branch_cfg,
            cfg=cfg,
            tissue_key_available=tissue_key_available,
        )

    summary_df = pd.DataFrame(branch_results.values()).sort_values("branch")
    summary_df.to_csv(cfg.output_dir / "branch_training_summary.csv", index=False)

    manifest = {
        "pipeline_version": PIPELINE_VERSION,
        "pipeline_date": PIPELINE_DATE,
        "pipeline_tag": PIPELINE_TAG,
        "input_h5ad": str(cfg.input_h5ad),
        "output_dir": str(cfg.output_dir),
        "source_l3_col_used": src_l3_col,
        "tissue_key": cfg.tissue_key,
        "tissue_key_available": tissue_key_available,
        "n_input_cells": int(n_input),
        "n_clean_cells": int(adata_clean.n_obs),
        "override_summary": override_summary,
        "config": {
            "n_hvg": cfg.n_hvg,
            "n_latent": cfg.n_latent,
            "n_hidden": cfg.n_hidden,
            "n_layers": cfg.n_layers,
            "dropout": cfg.dropout,
            "max_epochs_scvi": cfg.max_epochs_scvi,
            "max_epochs_scanvi": cfg.max_epochs_scanvi,
            "batch_size": cfg.batch_size,
            "use_gpu": cfg.use_gpu,
        },
        "branches": branch_results,
    }
    with open(cfg.output_dir / "branch_reference_manifest.json", "w") as fh:
        json.dump(manifest, fh, indent=2, ensure_ascii=False)

    write_root_closeout(cfg.output_dir, manifest, override_summary)
    build_contact_sheet(cfg.output_dir, sorted(branch_results))
    return manifest


def parse_args():
    parser = argparse.ArgumentParser(description="Retrain stromal branchwise scVI/scANVI with cell-level L3 overrides")
    parser.add_argument("--input-h5ad", type=Path, default=DEFAULT_INPUT_H5AD)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--n-hvg", type=int, default=4000)
    parser.add_argument("--n-latent", type=int, default=50)
    parser.add_argument("--n-hidden", type=int, default=128)
    parser.add_argument("--n-layers", type=int, default=2)
    parser.add_argument("--dropout", type=float, default=0.2)
    parser.add_argument("--max-epochs-scvi", type=int, default=400)
    parser.add_argument("--max-epochs-scanvi", type=int, default=200)
    parser.add_argument("--batch-size", type=int, default=256)
    parser.add_argument("--min-cells-batch", type=int, default=3)
    parser.add_argument("--purity-k", type=int, default=30)
    parser.add_argument("--purity-threshold", type=float, default=0.5)
    parser.add_argument("--source-l3-col", type=str, default=base.SRC_L3_COL_DEFAULT)
    parser.add_argument("--cpu-only", action="store_true")
    parser.add_argument("--skip-figures", action="store_true")
    parser.add_argument("--smoke-test", action="store_true")
    args = parser.parse_args()

    return base.PipelineConfig(
        input_h5ad=args.input_h5ad,
        output_dir=args.output_dir,
        n_hvg=args.n_hvg,
        n_latent=args.n_latent,
        n_hidden=args.n_hidden,
        n_layers=args.n_layers,
        dropout=args.dropout,
        max_epochs_scvi=args.max_epochs_scvi,
        max_epochs_scanvi=args.max_epochs_scanvi,
        batch_size=args.batch_size,
        min_cells_batch=args.min_cells_batch,
        purity_k=args.purity_k,
        purity_threshold=args.purity_threshold,
        source_l3_col=args.source_l3_col,
        use_gpu=(not args.cpu_only) and base.torch.cuda.is_available(),
        skip_figures=args.skip_figures,
        smoke_test=args.smoke_test,
    )


def main() -> None:
    cfg = parse_args()
    base.compute_umap = compute_umap_named
    base.save_branch_figures = save_branch_figures_rich

    if cfg.smoke_test:
        cfg.output_dir.mkdir(parents=True, exist_ok=True)
        smoke_input = base.generate_synthetic_input(cfg.output_dir / "smoke_test")
        cfg.input_h5ad = smoke_input
        cfg.n_hvg = min(cfg.n_hvg, 64)
        cfg.n_latent = min(cfg.n_latent, 8)
        cfg.n_hidden = min(cfg.n_hidden, 32)
        cfg.max_epochs_scvi = min(cfg.max_epochs_scvi, 1)
        cfg.max_epochs_scanvi = min(cfg.max_epochs_scanvi, 1)
        cfg.batch_size = min(cfg.batch_size, 64)
        cfg.skip_figures = True
        cfg.use_gpu = False

    start = time.time()
    manifest = run_pipeline(cfg)
    elapsed = (time.time() - start) / 60.0
    print("\n" + "=" * 80)
    print(f"PIPELINE COMPLETE ({elapsed:.1f} min)")
    print("=" * 80)
    for branch_name, info in manifest["branches"].items():
        print(
            f"  {branch_name:<12} cells={info['n_cells']:,} "
            f"scanvi_trained={info['scanvi_trained']} reference={info['reference_h5ad']}"
        )
    print(f"  override_cells={manifest['override_summary']['n_override_cells']}")


if __name__ == "__main__":
    main()
