#!/usr/bin/env python3
"""
Marker Validation For Cluster Annotation — 2026-06-14
======================================================
Whole-atlas + per-lineage marker evidence generation.

Follows: ssh_goal_marker_validation_execution_zh_20260614.md
Output: data/py/20260614/marker_validation_20260614/
"""
from __future__ import annotations

import gc
import json
import sys
from pathlib import Path
from datetime import datetime
from typing import Optional, Dict, List, Tuple

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from scipy.sparse import issparse
from matplotlib.colors import ListedColormap

# ── paths ──────────────────────────────────────────────────────────────
REPO_ROOT = Path("/home/h2048")
WHOLE_ATLAS_PATH = REPO_ROOT / "data/py/20260319/allcells_combined_scanvi/allcells_combined_20260319_v1_10_L1.h5ad"
OUTPUT_ROOT = REPO_ROOT / "data/py/20260614/marker_validation_20260614"

LINEAGE_PATHS = {
    "epithelial": REPO_ROOT / "data/core20260322/epithelial_scanvi_v2_7_HOTFIX_SELF_final.h5ad",
    "stromal": REPO_ROOT / "data/core20260322/stromal_reintegrated_scvi_scanvi_v1_3.h5ad",
    "myeloid": REPO_ROOT / "data/core20260322/adata_myeloid_refined_FINAL.h5ad",
    "tnk": REPO_ROOT / "data/core20260322/adata_tnk_scanvi_ref_retrain_v1_2.h5ad",
    "bcell": REPO_ROOT / "data/core20260322/bcell_reference_20260203.h5ad",
}

# ── colour palettes ────────────────────────────────────────────────────
MAJOR_LINEAGE_COLORS = {
    "Epithelial": "#1f77b4",
    "Stromal": "#ff7f0e",
    "Myeloid": "#2ca02c",
    "T/NK": "#d62728",
    "B/Plasma": "#9467bd",
}

TAB20_COLORS = plt.cm.tab20.colors
TAB20B_COLORS = plt.cm.tab20b.colors


def ensure_dir(path: Path) -> Path:
    path.mkdir(parents=True, exist_ok=True)
    return path


def get_major_lineage_group(cell_type: str) -> str:
    """Map whole-atlas cell_type to major lineage group."""
    if cell_type == "Epithelial":
        return "Epithelial"
    if cell_type in ("Endothelial", "Fibroblast", "SMC"):
        return "Stromal"
    if cell_type == "Myeloid":
        return "Myeloid"
    if cell_type == "T":
        return "T/NK"
    if cell_type == "B":
        return "B/Plasma"
    return "Other"


def make_cluster_palette(n: int) -> Dict[str, str]:
    """Generate a color palette for n clusters."""
    all_colors = list(TAB20_COLORS) + list(TAB20B_COLORS)
    palette = {}
    for i in range(n):
        palette[str(i)] = matplotlib.colors.rgb2hex(all_colors[i % len(all_colors)])
    return palette


def save_fig(fig, outpath: Path, dpi: int = 150):
    outpath.parent.mkdir(parents=True, exist_ok=True)
    for fmt in ("png", "pdf"):
        fpath = outpath.with_suffix(f".{fmt}")
        fig.savefig(fpath, dpi=dpi, bbox_inches="tight", facecolor="white")
    print(f"  → {outpath}.png/pdf")


def _get_umap_key(adata) -> Optional[str]:
    """Find a UMAP embedding key."""
    for key in ("X_umap_scanvi", "X_umap_scvi", "X_umap"):
        if key in adata.obsm:
            return key
    for key in adata.obsm.keys():
        if "umap" in key.lower():
            return key
    return None


def _find_annotation_column(adata, preferred: List[str]) -> Optional[str]:
    """Find the best annotation column."""
    for col in preferred:
        if col in adata.obs.columns:
            return col
    # fallback: any column with < 100 unique values that looks like annotation
    for col in adata.obs.columns:
        try:
            if adata.obs[col].nunique() < 100 and adata.obs[col].nunique() > 1:
                if col not in ("batch", "sample", "dataset", "donor_id", "leiden"):
                    return col
        except Exception:
            pass
    return None


def _get_expression(adata, gene: str) -> np.ndarray:
    """Get expression for a gene. Fall back to raw if not in var."""
    if gene in adata.var_names:
        x = adata[:, gene].X
        if issparse(x):
            x = x.toarray().ravel()
        else:
            x = np.asarray(x).ravel()
        return x
    if adata.raw is not None and gene in adata.raw.var_names:
        x = adata.raw[:, gene].X
        if issparse(x):
            x = x.toarray().ravel()
        else:
            x = np.asarray(x).ravel()
        return x
    return None


def _check_gene_availability(adata, genes: List[str]) -> Tuple[List[str], List[str], List[str]]:
    """Split genes into: in X, in raw only, missing."""
    in_x = []
    in_raw = []
    missing = []
    for g in genes:
        if g in adata.var_names:
            in_x.append(g)
        elif adata.raw is not None and g in adata.raw.var_names:
            in_raw.append(g)
        else:
            missing.append(g)
    return in_x, in_raw, missing


# ══════════════════════════════════════════════════════════════════════
#  WHOLE-ATLAS PLOTS
# ══════════════════════════════════════════════════════════════════════

def plot_whole_atlas_umap_major_lineages(adata, outdir: Path):
    """S1_whole_atlas_umap_major_lineages — UMAP colored by major lineage."""
    print("\n=== S1: Whole-atlas UMAP major lineages ===")
    umap_key = _get_umap_key(adata)
    if umap_key is None:
        print("  SKIP: no UMAP found")
        return

    # Build major lineage column
    adata.obs["_major_lineage"] = adata.obs["cell_type"].apply(get_major_lineage_group)

    fig, ax = plt.subplots(figsize=(10, 8))
    order = ["Epithelial", "Stromal", "Myeloid", "T/NK", "B/Plasma"]

    for lineage in order:
        mask = adata.obs["_major_lineage"] == lineage
        if not mask.any():
            continue
        coords = adata.obsm[umap_key][mask.values]
        ax.scatter(coords[:, 0], coords[:, 1], s=0.3, c=MAJOR_LINEAGE_COLORS[lineage],
                   label=lineage, rasterized=True, alpha=0.7)

    ax.set_title("Whole-Atlas UMAP — Major Lineages", fontsize=14, fontweight="bold")
    ax.set_xlabel("UMAP 1")
    ax.set_ylabel("UMAP 2")
    ax.legend(markerscale=8, fontsize=9, loc="lower left", frameon=True)
    save_fig(fig, outdir / "S1_whole_atlas_umap_major_lineages")
    plt.close(fig)
    del adata.obs["_major_lineage"]


def plot_whole_atlas_dotplot(adata, outdir: Path):
    """S1_whole_atlas_dotplot_major_markers — DotPlot of major lineage markers."""
    print("\n=== S1: Whole-atlas DotPlot major markers ===")

    major_markers = [
        # Epithelial
        "EPCAM", "KRT8", "KRT18", "KRT19",
        # Stromal
        "COL1A1", "COL3A1", "DCN", "LUM",
        # Endothelial / vascular
        "VWF", "EMCN", "KDR", "ACKR1",
        # Myeloid
        "LST1", "TYROBP", "C5AR1", "FCER1A",
        # T/NK
        "CD3D", "IL7R", "NKG7",
        # B/plasma
        "MS4A1", "CD79A", "MZB1", "JCHAIN",
    ]

    in_x, in_raw, missing = _check_gene_availability(adata, major_markers)
    if missing:
        print(f"  WARNING: genes missing entirely: {missing}")
    # DotPlot can only use genes in var_names (backed mode)
    plot_genes = [g for g in in_x if g in adata.var_names]
    if not plot_genes:
        print("  SKIP: no genes available in var_names")
        return

    # Build major_lineage grouping
    adata.obs["_major_lineage"] = adata.obs["cell_type"].apply(get_major_lineage_group)

    # For genes only in raw, temporarily add expression to adata
    temp_adata = adata[:, plot_genes].to_memory() if plot_genes else adata.to_memory()
    gc.collect()

    fig, ax = plt.subplots(figsize=(max(14, len(plot_genes) * 0.55), 6))
    try:
        sc.pl.dotplot(temp_adata, var_names=plot_genes, groupby="_major_lineage",
                       standard_scale="var", ax=ax, show=False)
        ax.set_title("Whole-Atlas Major Lineage Markers", fontsize=13, fontweight="bold")
        save_fig(fig, outdir / "S1_whole_atlas_dotplot_major_markers")
    except Exception as e:
        print(f"  DotPlot failed: {e}")
    finally:
        plt.close(fig)
        del temp_adata
        gc.collect()


def plot_whole_atlas_heatmap(adata, outdir: Path):
    """S1_whole_atlas_heatmap_major_markers — per-cell heatmap (subsampled)."""
    print("\n=== S1: Whole-atlas heatmap major markers ===")

    heatmap_markers = [
        "EPCAM", "KRT18", "COL1A1", "DCN", "VWF", "EMCN",
        "LST1", "TYROBP", "CD3D", "NKG7", "MS4A1", "MZB1",
    ]

    in_x, in_raw, missing = _check_gene_availability(adata, heatmap_markers)
    plot_genes = in_x + in_raw
    if missing:
        print(f"  WARNING: genes missing: {missing}")

    adata.obs["_major_lineage"] = adata.obs["cell_type"].apply(get_major_lineage_group)

    # Subsample to ~3000 cells for heatmap
    n_sample = min(3000, adata.n_obs)
    rng = np.random.default_rng(42)
    idx = rng.choice(adata.n_obs, size=n_sample, replace=False)
    sub = adata[idx, :].to_memory()

    # Order by major lineage
    order = ["Epithelial", "Stromal", "Myeloid", "T/NK", "B/Plasma"]
    sub.obs["_sort_key"] = sub.obs["_major_lineage"].apply(
        lambda x: order.index(x) if x in order else 99)
    sort_idx = np.argsort(sub.obs["_sort_key"])

    # Build expression matrix
    expr = np.zeros((n_sample, len(plot_genes)))
    for j, gene in enumerate(plot_genes):
        x = _get_expression(sub, gene)
        if x is not None:
            expr[:, j] = x
    expr = expr[sort_idx, :]

    # Log1p normalize
    expr = np.log1p(expr)

    # Z-score per gene
    for j in range(expr.shape[1]):
        col = expr[:, j]
        std = col.std()
        if std > 0:
            expr[:, j] = (col - col.mean()) / std

    fig, ax = plt.subplots(figsize=(10, 8))
    im = ax.imshow(expr.T, aspect="auto", cmap="RdBu_r", vmin=-2, vmax=2, interpolation="none")
    ax.set_yticks(range(len(plot_genes)))
    ax.set_yticklabels(plot_genes, fontsize=8)
    ax.set_xticks([])
    ax.set_title("Whole-Atlas Per-Cell Heatmap — Major Markers", fontsize=13, fontweight="bold")

    # Add lineage color bar
    lineage_labels = sub.obs["_major_lineage"].values[sort_idx]
    lineage_cmap = {k: MAJOR_LINEAGE_COLORS.get(k, "#999999") for k in order}
    color_strip = np.array([matplotlib.colors.to_rgb(lineage_cmap.get(ll, "#999999"))
                            for ll in lineage_labels])
    ax_color = fig.add_axes([0.92, 0.15, 0.015, 0.7])
    ax_color.imshow(color_strip[np.newaxis, :, :], aspect="auto")
    ax_color.set_xticks([])
    ax_color.set_yticks([])

    plt.colorbar(im, ax=ax, shrink=0.6, label="Z-score")
    save_fig(fig, outdir / "S1_whole_atlas_heatmap_major_markers")
    plt.close(fig)
    del sub, adata.obs["_major_lineage"]
    gc.collect()


# ══════════════════════════════════════════════════════════════════════
#  LINEAGE-SPECIFIC PLOTS
# ══════════════════════════════════════════════════════════════════════

def plot_lineage_umap(adata, annotation_col: str, lineage_name: str, outdir: Path):
    """UMAP colored by subcluster annotation."""
    print(f"\n--- {lineage_name}: UMAP subclusters ---")
    umap_key = _get_umap_key(adata)
    if umap_key is None:
        print("  SKIP: no UMAP found")
        return

    cats = adata.obs[annotation_col].cat.categories
    n_cats = len(cats)
    all_colors = list(TAB20_COLORS) + list(TAB20B_COLORS)

    fig, ax = plt.subplots(figsize=(12, 10))
    for i, cat in enumerate(cats):
        mask = adata.obs[annotation_col] == cat
        coords = adata.obsm[umap_key][mask.values]
        color = all_colors[i % len(all_colors)]
        ax.scatter(coords[:, 0], coords[:, 1], s=0.5, c=[color],
                   label=str(cat), rasterized=True, alpha=0.7)

    ax.set_title(f"{lineage_name.title()} — UMAP Subclusters", fontsize=14, fontweight="bold")
    ax.set_xlabel("UMAP 1")
    ax.set_ylabel("UMAP 2")
    ax.legend(markerscale=6, fontsize=7, loc="lower left",
              ncol=max(1, n_cats // 15), frameon=True,
              bbox_to_anchor=(1.01, 0), borderaxespad=0)
    save_fig(fig, outdir / f"S2_{lineage_name}_umap_subclusters")
    plt.close(fig)


def plot_lineage_dotplot(adata, annotation_col: str, markers: List[str],
                         lineage_name: str, outdir: Path):
    """DotPlot of core markers per subcluster."""
    print(f"\n--- {lineage_name}: DotPlot core markers ---")

    in_x, in_raw, missing = _check_gene_availability(adata, markers)
    if missing:
        print(f"  WARNING: genes missing: {missing}")
    # DotPlot requires genes in var_names
    plot_genes = [g for g in in_x if g in adata.var_names]
    if not plot_genes:
        print("  SKIP: no genes available in var_names")
        return

    temp = adata[:, plot_genes].to_memory()
    gc.collect()

    n_genes = len(plot_genes)
    fig_width = max(14, n_genes * 0.5)

    fig, ax = plt.subplots(figsize=(fig_width, max(5, len(adata.obs[annotation_col].cat.categories) * 0.3)))
    try:
        sc.pl.dotplot(temp, var_names=plot_genes, groupby=annotation_col,
                       standard_scale="var", ax=ax, show=False)
        ax.set_title(f"{lineage_name.title()} — Core Markers", fontsize=13, fontweight="bold")
        save_fig(fig, outdir / f"S2_{lineage_name}_dotplot_core_markers")
    except Exception as e:
        print(f"  DotPlot failed: {e}")
    finally:
        plt.close(fig)
        del temp
        gc.collect()


def plot_lineage_heatmap(adata, annotation_col: str, markers: List[str],
                         lineage_name: str, outdir: Path, n_sample: int = 2000):
    """Per-cell heatmap of core markers, ordered by subcluster."""
    print(f"\n--- {lineage_name}: Per-cell heatmap ---")

    in_x, in_raw, missing = _check_gene_availability(adata, markers)
    plot_genes = in_x + in_raw
    if not plot_genes:
        print("  SKIP: no genes available")
        return

    n_sample = min(n_sample, adata.n_obs)
    rng = np.random.default_rng(42)
    idx = rng.choice(adata.n_obs, size=n_sample, replace=False)
    sub = adata[idx, :].to_memory()

    # Order by annotation
    cats = list(adata.obs[annotation_col].cat.categories)
    sub.obs["_sort_key"] = sub.obs[annotation_col].apply(
        lambda x: cats.index(x) if x in cats else 99)
    sort_idx = np.argsort(sub.obs["_sort_key"])

    expr = np.zeros((n_sample, len(plot_genes)))
    for j, gene in enumerate(plot_genes):
        x = _get_expression(sub, gene)
        if x is not None:
            expr[:, j] = x
    expr = expr[sort_idx, :]
    expr = np.log1p(expr)
    for j in range(expr.shape[1]):
        col = expr[:, j]
        std = col.std()
        if std > 0:
            expr[:, j] = (col - col.mean()) / std

    fig, ax = plt.subplots(figsize=(max(10, len(plot_genes) * 0.5), 8))
    im = ax.imshow(expr.T, aspect="auto", cmap="RdBu_r", vmin=-2, vmax=2, interpolation="none")
    ax.set_yticks(range(len(plot_genes)))
    ax.set_yticklabels(plot_genes, fontsize=8)
    ax.set_xticks([])
    ax.set_title(f"{lineage_name.title()} — Per-Cell Heatmap", fontsize=13, fontweight="bold")

    # Color strip for annotation
    annot_labels = sub.obs[annotation_col].values[sort_idx]
    cat_to_idx = {c: i for i, c in enumerate(cats)}
    all_colors = list(TAB20_COLORS) + list(TAB20B_COLORS)
    color_strip = np.array([matplotlib.colors.to_rgb(all_colors[cat_to_idx.get(ll, 0) % len(all_colors)])
                            for ll in annot_labels])
    ax_color = fig.add_axes([0.92, 0.15, 0.015, 0.7])
    ax_color.imshow(color_strip[np.newaxis, :, :], aspect="auto")
    ax_color.set_xticks([])
    ax_color.set_yticks([])

    plt.colorbar(im, ax=ax, shrink=0.6, label="Z-score")
    save_fig(fig, outdir / f"S2_{lineage_name}_percell_heatmap_core_markers")
    plt.close(fig)
    del sub
    gc.collect()


def plot_feature_umap(adata, genes: List[str], lineage_name: str, outdir: Path):
    """FeaturePlot on UMAP for selected genes."""
    print(f"\n--- {lineage_name}: FeaturePlot ---")
    umap_key = _get_umap_key(adata)
    if umap_key is None:
        return

    available = [g for g in genes if g in adata.var_names or (adata.raw is not None and g in adata.raw.var_names)]
    if not available:
        return

    n_cols = min(3, len(available))
    n_rows = (len(available) + n_cols - 1) // n_cols
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(5 * n_cols, 5 * n_rows))
    if n_rows == 1 and n_cols == 1:
        axes = np.array([[axes]])
    elif n_rows == 1:
        axes = axes[np.newaxis, :]
    elif n_cols == 1:
        axes = axes[:, np.newaxis]

    coords = adata.obsm[umap_key]
    for idx, gene in enumerate(available):
        r, c = idx // n_cols, idx % n_cols
        ax = axes[r, c]
        expr = _get_expression(adata, gene)
        if expr is None:
            continue
        expr = np.log1p(expr)
        order = np.argsort(expr)
        ax.scatter(coords[order, 0], coords[order, 1], s=0.3,
                   c=expr[order], cmap="viridis", rasterized=True)
        ax.set_title(gene, fontsize=10)
        ax.set_xticks([])
        ax.set_yticks([])

    for idx in range(len(available), n_rows * n_cols):
        r, c = idx // n_cols, idx % n_cols
        axes[r, c].set_visible(False)

    fig.suptitle(f"{lineage_name.title()} — Feature Plots", fontsize=13, fontweight="bold")
    save_fig(fig, outdir / f"S2_{lineage_name}_featureplot")
    plt.close(fig)


def plot_violin(adata, annotation_col: str, genes: List[str],
                lineage_name: str, outdir: Path):
    """Violin plot of key markers per subcluster."""
    print(f"\n--- {lineage_name}: Violin ---")
    available = [g for g in genes if g in adata.var_names or (adata.raw is not None and g in adata.raw.var_names)]
    if not available:
        return

    n_cols = min(2, len(available))
    n_rows = (len(available) + n_cols - 1) // n_cols
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(6 * n_cols, 4 * n_rows))
    if n_rows == 1 and n_cols == 1:
        axes = [axes]
    elif n_rows == 1:
        axes = list(axes)
    else:
        axes = axes.flatten()

    for idx, gene in enumerate(available):
        ax = axes[idx]
        expr = _get_expression(adata, gene)
        if expr is None:
            continue
        df = pd.DataFrame({"expr": np.log1p(expr), "cluster": adata.obs[annotation_col].values})
        order = list(adata.obs[annotation_col].cat.categories)
        sns.violinplot(data=df, x="cluster", y="expr", order=order,
                       scale="width", inner="quartile", ax=ax, palette="tab20")
        ax.set_title(gene, fontsize=11, fontweight="bold")
        ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha="right", fontsize=8)
        ax.set_ylabel("log1p(expr)")
        ax.set_xlabel("")

    for idx in range(len(available), len(axes)):
        axes[idx].set_visible(False)

    fig.suptitle(f"{lineage_name.title()} — Violin Plots", fontsize=13, fontweight="bold")
    fig.tight_layout()
    save_fig(fig, outdir / f"S2_{lineage_name}_violin")
    plt.close(fig)


# ══════════════════════════════════════════════════════════════════════
#  MARKER PANELS PER LINEAGE
# ══════════════════════════════════════════════════════════════════════

LINEAGE_MARKERS = {
    "epithelial": {
        "basal": ["KRT5", "KRT14", "KRT15", "KRT17", "TP63", "MKI67", "TOP2A", "PMAIP1", "MT1X", "TNC", "COL7A1"],
        "secretory": ["MUC5AC", "CEACAM5", "DUOX2", "DUOXA2", "SCGB3A1", "BPIFA1", "LTF", "STATH", "PRR4", "C6orf58"],
        "ciliated": ["FOXJ1", "TPPP3", "PIFO", "CFTR", "BSND", "CDC20B", "CCNO", "DEUP1"],
        "rare": ["ASCL3", "POU2F3", "CLCNKB"],
    },
    "stromal": {
        "endothelial": ["VWF", "EMCN", "KDR", "RAMP2", "ACKR1", "SELE", "PLVAP", "CDH10", "APOLD1"],
        "fibroblast": ["COL1A1", "COL3A1", "DCN", "LUM", "KIAA1199", "FIGF", "COL15A1", "TWIST1"],
        "mural": ["RGS5", "MCAM", "ACTA2", "TAGLN", "MYH11", "DGKB"],
    },
    "myeloid": {
        "macrophage": ["C5AR1", "CD55", "APOE", "C1QC", "FABP4", "CD163L1", "LITAF"],
        "monocyte": ["S100A8", "S100A9", "FCN1", "CTSS", "FCGR3B", "LILRB2", "CFP", "VAMP5"],
        "dc": ["FCER1A", "CLEC10A", "CD1C", "CD1A", "CD207", "LILRA4", "GZMB"],
        "mast_baso": ["TPSAB1", "TPSB2", "CPA3", "CSF3R", "CXCR2"],
    },
    "tnk": {
        "all": ["CD3D", "CD3E", "IL7R", "LTB", "CD4", "ITGA1", "CD8B", "GZMK",
                "NKG7", "TYROBP", "FCER1G", "FCGR3A", "FGFBP2", "CCL3"],
    },
    "bcell": {
        "naive_memory": ["MS4A1", "CD79A", "CD79B", "IGHM", "IGHD", "CXCR4", "CCR7",
                         "GPR183", "CD69", "BACH2", "EBF1", "BANK1"],
        "plasma": ["MZB1", "JCHAIN", "SDC1", "IGHA1", "IGHG1", "STATH", "BPIFA1", "ZG16B", "PRR4"],
    },
}

# Ambiguous group marker genes for violin/featureplot — annotation-agnostic.
# Each lineage has a list of gene panels.  The violin/featureplot will use
# the actual annotation column discovered at runtime.
AMBIGUOUS_GENE_PANELS = {
    "epithelial": [
        (["KRT5", "MKI67", "PMAIP1", "TNC"], "basal_cycling_inflammatory"),
        (["MUC5AC", "DUOX2", "BPIFA1"], "goblet_defense"),
        (["LTF", "STATH", "PRR4"], "smg_serous_mucous"),
        (["FOXJ1", "MKI67", "CDC20B"], "ciliated_states"),
    ],
    "myeloid": [
        (["C5AR1", "APOE", "C1QC"], "macrophage_subtypes"),
        (["S100A8", "FCGR3B", "LILRB2"], "monocyte_subtypes"),
        (["FCER1A", "CD207", "LILRA4"], "dc_subtypes"),
    ],
    "tnk": [
        (["IL7R", "LTB", "NKG7", "FGFBP2"], "cd4_cd8_nk"),
    ],
    "bcell": [
        (["MS4A1", "BACH2", "MZB1", "IGHA1"], "naive_memory_plasma"),
    ],
}

CONFLICT_REPORT = []


def record_conflict(cluster: str, expected: List[str], issue: str,
                    explanation: str, review: bool = True):
    CONFLICT_REPORT.append({
        "cluster/state": cluster,
        "expected markers": ", ".join(expected),
        "observed issue": issue,
        "possible explanation": explanation,
        "review needed": "yes" if review else "no",
    })


# ══════════════════════════════════════════════════════════════════════
#  MAIN
# ══════════════════════════════════════════════════════════════════════

def main():
    start_time = datetime.now()
    print(f"Marker Validation started: {start_time.isoformat()}")
    print(f"Output: {OUTPUT_ROOT}")

    # ── 1. Whole-atlas ──────────────────────────────────────────────
    print("\n" + "=" * 60)
    print("LOADING WHOLE-ATLAS")
    print("=" * 60)
    whole_atlas = ad.read_h5ad(WHOLE_ATLAS_PATH, backed="r")
    print(f"  Shape: {whole_atlas.shape}")
    print(f"  cell_type values: {whole_atlas.obs['cell_type'].value_counts().to_dict()}")

    whole_out = ensure_dir(OUTPUT_ROOT / "whole_atlas")
    plot_whole_atlas_umap_major_lineages(whole_atlas, whole_out)
    plot_whole_atlas_dotplot(whole_atlas, whole_out)
    plot_whole_atlas_heatmap(whole_atlas, whole_out)

    # ── 2. Per-lineage ──────────────────────────────────────────────
    lineage_annot_cols = {
        "epithelial": ["cell_type_L3", "cell_type_L3_refined", "cell_type_scanvi_pred", "ann_finest_level", "cell_type_L2"],
        "stromal": ["cell_type_L3", "cell_type_scanvi_pred", "ann_finest_level", "cell_type_L2"],
        "myeloid": ["cell_type_L3", "cell_type_L3_refined", "cell_type_scanvi_pred", "ann_finest_level"],
        "tnk": ["cell_type_L3", "cell_type_scanvi_pred", "ann_finest_level", "cell_type_L2"],
        "bcell": ["cell_type_L3", "cell_type_scanvi_pred", "ann_finest_level"],
    }

    for lineage_name, h5ad_path in LINEAGE_PATHS.items():
        print("\n" + "=" * 60)
        print(f"LINEAGE: {lineage_name}")
        print("=" * 60)
        if not h5ad_path.exists():
            print(f"  SKIP: file not found at {h5ad_path}")
            record_conflict(lineage_name, [], f"h5ad not found: {h5ad_path}",
                            "missing lineage file", review=True)
            continue

        try:
            adata = ad.read_h5ad(h5ad_path, backed="r")
        except Exception as e:
            print(f"  ERROR loading: {e}")
            record_conflict(lineage_name, [], f"load error: {e}",
                            "h5ad read failure", review=True)
            continue

        print(f"  Shape: {adata.shape}")
        print(f"  Has raw: {adata.raw is not None}")

        annot_col = _find_annotation_column(adata, lineage_annot_cols.get(lineage_name, []))
        if annot_col is None:
            print(f"  SKIP: no annotation column found in {lineage_name}")
            record_conflict(lineage_name, [], "no annotation column found",
                            "missing obs annotation", review=True)
            continue
        print(f"  Using annotation: {annot_col} ({adata.obs[annot_col].nunique()} categories)")
        categories = adata.obs[annot_col].cat.categories.tolist()
        print(f"  Categories: {categories[:10]}..." if len(categories) > 10 else f"  Categories: {categories}")

        lineage_out = ensure_dir(OUTPUT_ROOT / lineage_name)

        # UMAP
        plot_lineage_umap(adata, annot_col, lineage_name, lineage_out)

        # DotPlot: flatten marker lists
        marker_sets = LINEAGE_MARKERS.get(lineage_name, {})
        all_markers = []
        for panel_name, genes in marker_sets.items():
            all_markers.extend(genes)
        if not all_markers:
            all_markers = list(adata.var_names[:30])  # fallback
        plot_lineage_dotplot(adata, annot_col, all_markers, lineage_name, lineage_out)

        # Heatmap: use top markers only
        heatmap_genes = all_markers[:20] if len(all_markers) > 20 else all_markers
        plot_lineage_heatmap(adata, annot_col, heatmap_genes, lineage_name, lineage_out)

        # ── Ambiguous group validation ──
        gene_panels = AMBIGUOUS_GENE_PANELS.get(lineage_name, [])
        if gene_panels:
            conflict_out = ensure_dir(OUTPUT_ROOT / "conflict_review")
            for panel_genes, panel_name in gene_panels:
                plot_feature_umap(adata, panel_genes,
                                  f"{lineage_name}_conflict_{panel_name}", conflict_out)
                plot_violin(adata, annot_col, panel_genes,
                            f"{lineage_name}_conflict_{panel_name}", conflict_out)

        # Check for missing genes
        in_x, in_raw, missing = _check_gene_availability(adata, all_markers)
        if missing:
            record_conflict(
                f"{lineage_name} (general)",
                missing,
                f"genes missing from both X and raw: {missing}",
                "HVG-only subset, genes not in var_names",
                review=True,
            )
        if in_raw:
            print(f"  NOTE: {len(in_raw)} genes only in raw (fallback used): {in_raw[:10]}...")

    # ── 3. Conflict report ─────────────────────────────────────────
    print("\n" + "=" * 60)
    print("CONFLICT REPORT")
    print("=" * 60)
    conflict_out = ensure_dir(OUTPUT_ROOT / "conflict_review")
    if CONFLICT_REPORT:
        df_conf = pd.DataFrame(CONFLICT_REPORT)
        tsv_path = conflict_out / "marker_validation_conflicts_20260614.tsv"
        df_conf.to_csv(tsv_path, sep="\t", index=False)
        md_path = conflict_out / "marker_validation_conflicts_20260614.md"
        with open(md_path, "w") as f:
            f.write("# Marker Validation Conflicts — 2026-06-14\n\n")
            f.write(df_conf.to_markdown(index=False))
        print(f"  {len(CONFLICT_REPORT)} conflict(s) recorded")
        print(f"  → {tsv_path}")
    else:
        print("  No conflicts detected")

    # ── 4. Directory manifest ──────────────────────────────────────
    manifest_path = OUTPUT_ROOT / "MANIFEST.md"
    with open(manifest_path, "w") as f:
        f.write("# Marker Validation Output Manifest — 2026-06-14\n\n")
        f.write(f"Generated: {datetime.now().isoformat()}\n\n")
        f.write("## Whole-Atlas\n")
        f.write("- `whole_atlas/S1_whole_atlas_umap_major_lineages.png`\n")
        f.write("- `whole_atlas/S1_whole_atlas_dotplot_major_markers.png`\n")
        f.write("- `whole_atlas/S1_whole_atlas_heatmap_major_markers.png`\n\n")
        for ln in ["epithelial", "stromal", "myeloid", "tnk", "bcell"]:
            f.write(f"## {ln.title()}\n")
            f.write(f"- `{ln}/S2_{ln}_umap_subclusters.png`\n")
            f.write(f"- `{ln}/S2_{ln}_dotplot_core_markers.png`\n")
            f.write(f"- `{ln}/S2_{ln}_percell_heatmap_core_markers.png`\n")
            amb = AMBIGUOUS_GENE_PANELS.get(ln)
            if amb:
                for _, panel_name in amb:
                    f.write(f"- `conflict_review/S2_{ln}_conflict_{panel_name}_featureplot.png`\n")
                    f.write(f"- `conflict_review/S2_{ln}_conflict_{panel_name}_violin.png`\n")
            f.write("\n")

    elapsed = (datetime.now() - start_time).total_seconds()
    print(f"\n{'='*60}")
    print(f"DONE in {elapsed:.1f}s")
    print(f"Output: {OUTPUT_ROOT}")
    print(f"Manifest: {manifest_path}")


if __name__ == "__main__":
    main()
