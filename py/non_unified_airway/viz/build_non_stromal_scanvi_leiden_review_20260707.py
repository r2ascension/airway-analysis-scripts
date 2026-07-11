#!/usr/bin/env python3
"""Build non-stromal scanvi/leiden review bundles for TNK, myeloid, and epithelial."""

from __future__ import annotations

import argparse
import os
from anndata import AnnData
from pathlib import Path
import textwrap

os.environ.setdefault("OMP_NUM_THREADS", "8")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "8")
os.environ.setdefault("MKL_NUM_THREADS", "8")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "8")

import matplotlib
matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns


EXP_ROOT = Path("/home/h2048/docs/experiments/EXP-20260707-airway-fig2-5-full-panel-review")
OUT_ROOT = EXP_ROOT / "runtime" / "non_stromal_scanvi_leiden_review_20260707"
OUT_ROOT.mkdir(parents=True, exist_ok=True)


LINEAGE_CONFIGS = {
    "myeloid": {
        "source_h5ad": "/home/h2048/data/py/0416/adata_myeloid_L3refined_tissueaware_patched_v1.h5ad",
        "mismatch_tsv": str(EXP_ROOT / "runtime" / "coredata_mismatch_details_20260707" / "myeloid" / "myeloid_mismatch_details.tsv"),
        "source_l2_col": "cell_type_L2",
        "source_l3_col": "cell_type_L3",
        "scanvi_col": "scanvi_predictions",
        "scanvi_rep_keys": ["X_scanvi"],
        "umap_keys": ["X_umap_scanvi", "X_umap", "X_umap_scvi"],
        "marker_groups": {
            "neutrophil": ["S100A8", "S100A9", "FCGR3B", "CSF3R", "CXCL8", "FPR1", "MNDA"],
            "classical_monocyte": ["FCN1", "CTSS", "TYMP", "VCAN", "SAT1", "LST1", "CLEC4E"],
            "macrophage": ["C1QA", "C1QB", "FABP4", "MARCO", "APOE", "MSR1", "INHBA"],
            "dc": ["FCER1A", "CLEC10A", "CD1C", "HLA-DRA", "HLA-DPA1", "IRF7", "GZMB"],
            "mast": ["TPSAB1", "KIT", "HDC", "MS4A2", "CPA3"],
        },
        "focus_genes": [
            "S100A8", "S100A9", "FCN1", "CTSS", "VCAN", "LST1",
            "CXCL8", "FCGR3B", "CSF3R", "C1QA", "FABP4", "FCER1A", "TPSAB1",
        ],
        "suspicious_state_pairs": [
            ("Classical monocytes_c0", "Neutrophils"),
            ("Classical monocytes_c1", "Typical Classical monocytes"),
        ],
        "suspicious_l2_pairs": [("Classical monocytes", "Neutrophil")],
    },
    "tnk": {
        "source_h5ad": "/home/h2048/data/py/0508/tnk_scvi_scanvi_refined_rerun_rm_choir23_28_31_41_ofa41_66_20260508/adata_tnk_scanvi_refined_rerun_rm_choir23_28_31_41_ofa41_66_20260508.h5ad",
        "mismatch_tsv": str(EXP_ROOT / "runtime" / "coredata_mismatch_details_20260707" / "tnk" / "tnk_mismatch_details.tsv"),
        "source_l2_col": "cell_type_L2",
        "source_l3_col": "cell_type_L3",
        "scanvi_col": "scanvi_pred_refined",
        "scanvi_rep_keys": ["X_scanvi_refined", "X_scanvi"],
        "umap_keys": ["X_umap_refined", "X_umap", "X_umap_scanvi"],
        "marker_groups": {
            "nk": ["NKG7", "GNLY", "PRF1", "KLRD1", "FCGR3A", "TYROBP", "FGFBP2"],
            "tcell": ["CD3D", "CD3E", "TRAC", "LTB", "IL7R", "MALAT1"],
            "cd8_effector": ["CD8A", "CD8B", "CCL5", "GZMK", "FGFBP2"],
            "trm": ["ITGAE", "CXCR6", "ZNF683", "XCL1", "XCL2"],
            "gdt": ["TRDC", "TRGC1", "TRGC2", "KLRD1"],
            "mait": ["KLRB1", "SLC4A10", "TRAV1-2", "ZBTB16"],
        },
        "focus_genes": [
            "NKG7", "GNLY", "PRF1", "KLRD1", "FCGR3A",
            "CD3D", "CD3E", "TRAC", "CD8A", "CD8B",
            "TRDC", "TRGC1", "TRGC2", "KLRB1", "SLC4A10",
            "ITGAE", "CXCR6", "ZNF683", "CCL5", "GZMK",
        ],
        "suspicious_state_pairs": [
            ("NK Cytotoxic", "gdT"),
            ("NK Cytotoxic", "CD8 Teff"),
            ("NK Inflammatory", "CD8 Trm"),
            ("NK Inflammatory", "gdT"),
            ("NK Inflammatory", "CD8 Teff"),
        ],
        "suspicious_l2_pairs": [("NK cells", "CD8 T cells")],
    },
    "epithelial": {
        "source_h5ad": "/home/h2048/data/py/0508/epithelial_scanvi_rm_leiden14_17_20260508/epithelial_scanvi_rm_leiden14_17_SELF_for_R.h5ad",
        "mismatch_tsv": str(EXP_ROOT / "runtime" / "coredata_mismatch_details_20260707" / "epithelial" / "epithelial_mismatch_details.tsv"),
        "source_l2_col": "cell_type_L2",
        "source_l3_col": "cell_type_L3",
        "scanvi_col": "cell_type_scanvi_pred",
        "scanvi_rep_keys": ["X_scanvi_fine", "X_scanvi", "X_scvi"],
        "umap_keys": ["X_umap", "X_umap_scanvi", "X_umap_scvi"],
        "marker_groups": {
            "ionocyte": ["FOXI1", "CFTR", "ATP6V1B1", "ATP6V0D2"],
            "brush_tuft": ["POU2F3", "TRPM5", "AVIL", "GFI1B", "ASCL2"],
            "neuroendocrine": ["CHGA", "CHGB", "CALCA", "ASCL1", "INSM1", "SCG5"],
        },
        "focus_genes": [
            "FOXI1", "CFTR", "ATP6V1B1", "ATP6V0D2",
            "POU2F3", "TRPM5", "AVIL",
            "CHGA", "CHGB", "CALCA", "ASCL1", "INSM1", "SCG5",
        ],
        "suspicious_state_pairs": [
            ("Ionocyte_Brush", "Ionocyte"),
            ("Ionocyte_Brush", "Neuroendocrine"),
        ],
        "suspicious_l2_pairs": [],
    },
}


def save_figure(fig: plt.Figure, out_dir: Path, stem: str) -> None:
    pdf_dir = out_dir / "figures" / "pdf"
    png_dir = out_dir / "figures" / "png"
    pdf_dir.mkdir(parents=True, exist_ok=True)
    png_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(pdf_dir / f"{stem}.pdf", dpi=160, bbox_inches="tight", facecolor="white")
    fig.savefig(png_dir / f"{stem}.png", dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def log_step(lineage: str, message: str) -> None:
    print(f"[{lineage}] {message}", flush=True)


def resolve_umap_key(adata, preferred: list[str]) -> str:
    for key in preferred:
        if key in adata.obsm:
            return key
    for key in ["X_umap_refined", "X_umap_scanvi", "X_umap", "X_umap_scvi"]:
        if key in adata.obsm:
            return key
    raise KeyError("No usable UMAP key found.")


def resolve_rep_key(adata, preferred: list[str]) -> str:
    for key in preferred:
        if key in adata.obsm:
            return key
    for key in ["X_scanvi_refined", "X_scanvi_fine", "X_scanvi", "X_scvi"]:
        if key in adata.obsm:
            return key
    raise KeyError("No usable scanvi/scvi latent rep found.")


def gene_vector_from_raw(adata, mask, gene: str) -> np.ndarray:
    if isinstance(mask, pd.Series):
        mask = mask.to_numpy()
    mask = np.asarray(mask)
    selector = np.flatnonzero(mask) if mask.dtype == bool else mask
    if adata.raw is not None and gene in adata.raw.var_names:
        sub = adata.raw[selector, gene].X
    elif gene in adata.var_names:
        sub = adata[selector, gene].X
    else:
        return np.array([])
    if hasattr(sub, "to_memory"):
        sub = sub.to_memory()
    elif not hasattr(sub, "toarray") and hasattr(sub, "__getitem__"):
        try:
            sub = sub[:]
        except Exception:
            pass
    arr = sub.toarray().ravel() if hasattr(sub, "toarray") else np.asarray(sub).ravel()
    if len(arr) and np.nanmax(arr) > 30:
        arr = np.log1p(arr)
    return arr


def build_gene_cache(adata, genes: list[str]) -> dict[str, np.ndarray]:
    cache = {}
    raw_genes = [gene for gene in genes if adata.raw is not None and gene in adata.raw.var_names]
    var_genes = [gene for gene in genes if gene not in raw_genes and gene in adata.var_names]

    if raw_genes:
        sub = adata.raw[:, raw_genes].X
        if hasattr(sub, "to_memory"):
            sub = sub.to_memory()
        elif not hasattr(sub, "toarray") and hasattr(sub, "__getitem__"):
            try:
                sub = sub[:]
            except Exception:
                pass
        mat = sub.toarray() if hasattr(sub, "toarray") else np.asarray(sub)
        for i, gene in enumerate(raw_genes):
            arr = np.asarray(mat[:, i]).ravel()
            if len(arr) and np.nanmax(arr) > 30:
                arr = np.log1p(arr)
            cache[gene] = arr

    if var_genes:
        sub = adata[:, var_genes].X
        if hasattr(sub, "to_memory"):
            sub = sub.to_memory()
        elif not hasattr(sub, "toarray") and hasattr(sub, "__getitem__"):
            try:
                sub = sub[:]
            except Exception:
                pass
        mat = sub.toarray() if hasattr(sub, "toarray") else np.asarray(sub)
        for i, gene in enumerate(var_genes):
            arr = np.asarray(mat[:, i]).ravel()
            if len(arr) and np.nanmax(arr) > 30:
                arr = np.log1p(arr)
            cache[gene] = arr

    missing = [gene for gene in genes if gene not in cache]
    full_selector = np.arange(adata.n_obs)
    for gene in missing:
        vals = gene_vector_from_raw(adata, full_selector, gene)
        if len(vals):
            cache[gene] = vals
    return cache


def gene_values_from_cache_or_source(
    adata,
    mask,
    gene: str,
    gene_cache: dict[str, np.ndarray] | None = None,
) -> np.ndarray:
    if gene_cache and gene in gene_cache:
        vals = gene_cache[gene]
        if isinstance(mask, pd.Series):
            mask = mask.to_numpy()
        mask = np.asarray(mask)
        selector = np.flatnonzero(mask) if mask.dtype == bool else mask
        return vals[selector]
    return gene_vector_from_raw(adata, mask, gene)


def build_full_core_labels(obs_names: pd.Index, source_l2: pd.Series, source_l3: pd.Series, mismatch: pd.DataFrame) -> pd.DataFrame:
    full = pd.DataFrame(index=obs_names)
    full["core_l2_full"] = source_l2.astype(str).reindex(obs_names).astype(str)
    full["core_l3_full"] = source_l3.astype(str).reindex(obs_names).astype(str)
    full["is_mismatch"] = False
    overlap = [idx for idx in mismatch.index if idx in full.index]
    full.loc[overlap, "core_l2_full"] = mismatch.loc[overlap, "core_l2_compare"].astype(str)
    full.loc[overlap, "core_l3_full"] = mismatch.loc[overlap, "core_l3_compare"].astype(str)
    full.loc[overlap, "is_mismatch"] = True
    return full


def pick_available_genes(adata, genes: list[str]) -> list[str]:
    available = set(adata.var_names)
    if adata.raw is not None:
        available |= set(adata.raw.var_names)
    return [gene for gene in genes if gene in available]


def build_suspicious_mask(mismatch: pd.DataFrame, cfg: dict) -> pd.Series:
    mask = pd.Series(False, index=mismatch.index)
    for src_l3, core_l3 in cfg["suspicious_state_pairs"]:
        mask |= (mismatch["source_l3"].astype(str) == src_l3) & (mismatch["core_l3_compare"].astype(str) == core_l3)
    for src_l2, core_l2 in cfg["suspicious_l2_pairs"]:
        mask |= (mismatch["source_l2"].astype(str) == src_l2) & (mismatch["core_l2_compare"].astype(str) == core_l2)
    return mask


def family_scores_for_mask(
    adata,
    mask: np.ndarray,
    marker_groups: dict[str, list[str]],
    gene_cache: dict[str, np.ndarray] | None = None,
) -> dict[str, float]:
    scores = {}
    for family, genes in marker_groups.items():
        vals = []
        for gene in genes:
            arr = gene_values_from_cache_or_source(adata, mask, gene, gene_cache=gene_cache)
            if len(arr):
                vals.append(float(np.mean(arr)))
        scores[family] = float(np.mean(vals)) if vals else np.nan
    return scores


def choose_annotation(lineage: str, top_source: str, top_core: str, scores: dict[str, float], mismatch_fraction: float) -> str:
    if lineage == "myeloid":
        neut = scores.get("neutrophil", np.nan)
        mono = scores.get("classical_monocyte", np.nan)
        macro = scores.get("macrophage", np.nan)
        mast = scores.get("mast", np.nan)
        if np.isfinite(mast) and mast > max(neut, mono, macro):
            return "Mast cells"
        if np.isfinite(neut) and np.isfinite(mono) and neut > mono * 1.15 and ("Neutroph" in top_core or mismatch_fraction > 0.4):
            return "Neutrophil-like"
        if np.isfinite(mono) and mono >= max(neut, macro):
            return "Classical monocyte-like"
        if np.isfinite(macro) and macro > max(neut, mono):
            return "Macrophage-like"
        return top_core if mismatch_fraction > 0.5 else top_source
    if lineage == "tnk":
        nk = scores.get("nk", np.nan)
        tcell = scores.get("tcell", np.nan)
        gdt = scores.get("gdt", np.nan)
        mait = scores.get("mait", np.nan)
        trm = scores.get("trm", np.nan)
        if np.isfinite(gdt) and "gdT" in top_core and gdt > max((nk if np.isfinite(nk) else -np.inf), (tcell if np.isfinite(tcell) else -np.inf)) * 0.8:
            return "gdT-like"
        if np.isfinite(mait) and mait > max((nk if np.isfinite(nk) else -np.inf), (tcell if np.isfinite(tcell) else -np.inf)) * 0.9 and "MAIT" in top_core:
            return "MAIT-like"
        if np.isfinite(trm) and "Trm" in top_core:
            return "CD8 Trm-like"
        if (
            "NK" in top_source
            and mismatch_fraction > 0.25
            and ("gdT" in top_core or "CD8" in top_core or "MAIT" in top_core)
            and np.isfinite(nk)
            and np.isfinite(tcell)
            and abs(nk - tcell) < 0.35
        ):
            return "NK/T boundary"
        return top_core if mismatch_fraction > 0.5 else top_source
    if lineage == "epithelial":
        ion = scores.get("ionocyte", np.nan)
        brush = scores.get("brush_tuft", np.nan)
        neuro = scores.get("neuroendocrine", np.nan)
        if np.isfinite(neuro) and neuro > max((ion if np.isfinite(ion) else -np.inf), (brush if np.isfinite(brush) else -np.inf)) * 0.9:
            return "Neuroendocrine-like"
        if np.isfinite(brush) and brush > max((ion if np.isfinite(ion) else -np.inf), (neuro if np.isfinite(neuro) else -np.inf)) * 0.9:
            return "Brush/Tuft-like"
        return "Ionocyte-like" if np.isfinite(ion) else top_core
    return top_source


def normalize_rows(df: pd.DataFrame) -> pd.DataFrame:
    row_sums = df.sum(axis=1).replace(0, np.nan)
    return df.div(row_sums, axis=0).fillna(0)


def plot_heatmap(df: pd.DataFrame, title: str, out_dir: Path, stem: str, cmap: str = "mako") -> None:
    fig_h = max(4.5, 0.42 * df.shape[0] + 1.2)
    fig_w = max(7.5, 0.38 * df.shape[1] + 2.5)
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    sns.heatmap(df, cmap=cmap, linewidths=0.2, linecolor="white", ax=ax)
    ax.set_title(title, fontsize=14, weight="bold")
    ax.set_xlabel("")
    ax.set_ylabel("")
    fig.tight_layout()
    save_figure(fig, out_dir, stem)


def plot_marker_umap_strip(
    adata,
    umap_key: str,
    genes: list[str],
    out_dir: Path,
    stem: str,
    title: str,
    gene_cache: dict[str, np.ndarray] | None = None,
) -> None:
    coords = adata.obsm[umap_key]
    if adata.n_obs > 160000:
        rng = np.random.default_rng(20260707)
        keep_idx = np.sort(rng.choice(np.arange(adata.n_obs), size=140000, replace=False))
        coords = coords[keep_idx, :]
    else:
        keep_idx = np.arange(adata.n_obs)
    n_cols = 4
    n_rows = int(np.ceil(len(genes) / n_cols))
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(n_cols * 3.7, max(3.3, n_rows * 3.2)))
    axes = np.ravel(axes)
    for i, gene in enumerate(genes):
        ax = axes[i]
        full_vals = gene_values_from_cache_or_source(
            adata,
            np.arange(adata.n_obs),
            gene,
            gene_cache=gene_cache,
        )
        vals = full_vals[keep_idx] if len(full_vals) else full_vals
        if not len(vals):
            ax.axis("off")
            continue
        order = np.argsort(vals)
        ax.scatter(coords[order, 0], coords[order, 1], c=vals[order], cmap="magma", s=4, linewidths=0, alpha=0.85, rasterized=True)
        ax.set_title(gene, fontsize=10, weight="bold")
        ax.set_xticks([])
        ax.set_yticks([])
    for j in range(len(genes), len(axes)):
        axes[j].axis("off")
    fig.suptitle(title, fontsize=14, weight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    save_figure(fig, out_dir, stem)


def plot_categorical_umap(adata, umap_key: str, color_values: pd.Series, out_dir: Path, stem: str, title: str, top_n: int = 10) -> None:
    coords = adata.obsm[umap_key]
    plot_index = adata.obs_names
    values = color_values.astype(str).fillna("NA")
    top_cats = list(values.value_counts().head(top_n).index)
    mapped = values.where(values.isin(top_cats), "Other")
    order = mapped.map(mapped.value_counts()).fillna(0).sort_values().index
    if len(order) > 140000:
        keep = list(order[:140000])
        coords = coords[adata.obs_names.get_indexer(keep), :]
        mapped = mapped.loc[keep]
        plot_index = pd.Index(keep)
        order = mapped.map(mapped.value_counts()).fillna(0).sort_values().index
    palette = sns.color_palette("tab20", n_colors=len(mapped.unique()))
    color_map = {cat: palette[i] for i, cat in enumerate(sorted(mapped.unique()))}
    fig, ax = plt.subplots(figsize=(8.4, 7.0))
    for cat in sorted(mapped.unique()):
        idx = order[mapped.loc[order] == cat]
        local_idx = plot_index.get_indexer(idx)
        ax.scatter(coords[local_idx, 0], coords[local_idx, 1], s=4, linewidths=0, alpha=0.8, rasterized=True, c=[color_map[cat]], label=cat)
    ax.set_title(title, fontsize=14, weight="bold")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.legend(frameon=False, fontsize=7, markerscale=2.3, bbox_to_anchor=(1.02, 1), loc="upper left")
    fig.tight_layout()
    save_figure(fig, out_dir, stem)


def plot_suspicious_umap(adata, umap_key: str, suspicious_cells: pd.Index, out_dir: Path, stem: str, title: str) -> None:
    coords = adata.obsm[umap_key]
    mask = adata.obs_names.isin(suspicious_cells)
    if adata.n_obs > 160000:
        background_idx = np.where(~mask)[0]
        rng = np.random.default_rng(20260707)
        sample_bg = rng.choice(background_idx, size=min(120000, len(background_idx)), replace=False)
        keep_idx = np.sort(np.concatenate([sample_bg, np.where(mask)[0]]))
        coords = coords[keep_idx, :]
        mask = mask[keep_idx]
    fig, ax = plt.subplots(figsize=(8.2, 7.0))
    ax.scatter(coords[:, 0], coords[:, 1], c="#d7d7d7", s=4, linewidths=0, alpha=0.35, rasterized=True)
    ax.scatter(coords[mask, 0], coords[mask, 1], c="#d94841", s=5.5, linewidths=0, alpha=0.9, rasterized=True)
    ax.set_title(title, fontsize=14, weight="bold")
    ax.set_xticks([])
    ax.set_yticks([])
    fig.tight_layout()
    save_figure(fig, out_dir, stem)


def plot_leiden_dotplot(summary_df: pd.DataFrame, genes: list[str], out_dir: Path, stem: str, title: str) -> None:
    plot_df = summary_df[summary_df["gene"].isin(genes)].copy()
    leiden_order = list(dict.fromkeys(plot_df["leiden"].astype(str).tolist()))
    x_map = {g: i for i, g in enumerate(genes)}
    y_map = {g: i for i, g in enumerate(leiden_order)}
    fig_h = max(4.6, 0.55 * len(leiden_order) + 1.2)
    fig_w = max(10.0, 0.55 * len(genes) + 4.0)
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    scatter = ax.scatter(
        plot_df["gene"].map(x_map),
        plot_df["leiden"].astype(str).map(y_map),
        c=plot_df["mean_expr"],
        s=np.clip(plot_df["pct_expr_gt0"], 1, 100) * 2.8,
        cmap="crest",
        edgecolors="none",
    )
    ax.set_xticks(range(len(genes)))
    ax.set_xticklabels(genes, rotation=45, ha="right")
    ax.set_yticks(range(len(leiden_order)))
    ax.set_yticklabels(leiden_order)
    ax.set_title(title, fontsize=14, weight="bold")
    ax.set_xlabel("")
    ax.set_ylabel("")
    cbar = fig.colorbar(scatter, ax=ax, fraction=0.032, pad=0.03)
    cbar.set_label("mean expr", fontsize=9)
    fig.tight_layout()
    save_figure(fig, out_dir, stem)


def build_marker_summary_by_leiden(
    adata,
    leiden_values: pd.Series,
    review_clusters: list[str],
    genes: list[str],
    gene_cache: dict[str, np.ndarray] | None = None,
) -> pd.DataFrame:
    rows = []
    for cluster in review_clusters:
        mask = leiden_values.astype(str) == str(cluster)
        n_cells = int(mask.sum())
        if n_cells == 0:
            continue
        for gene in genes:
            vals = gene_values_from_cache_or_source(adata, mask.to_numpy(), gene, gene_cache=gene_cache)
            if not len(vals):
                continue
            rows.append({
                "leiden": str(cluster),
                "n_cells": n_cells,
                "gene": gene,
                "mean_expr": float(np.mean(vals)),
                "pct_expr_gt0": float(np.mean(vals > 0) * 100),
            })
    return pd.DataFrame(rows)


def compute_codex_leiden(adata, rep_key: str, resolution: float = 1.0) -> pd.Series:
    rep = np.asarray(adata.obsm[rep_key])
    tmp = AnnData(X=rep)
    tmp.obs_names = adata.obs_names.copy()
    sc.pp.neighbors(tmp, n_neighbors=15, method="gauss", use_rep="X")
    sc.tl.leiden(
        tmp,
        resolution=resolution,
        key_added="codex_leiden_r1.0",
        flavor="igraph",
        directed=False,
        n_iterations=2,
    )
    return tmp.obs["codex_leiden_r1.0"].astype(str).copy()


def build_cluster_review_table(
    lineage: str,
    adata,
    cfg: dict,
    mismatch: pd.DataFrame,
    full_core: pd.DataFrame,
    scanvi_series: pd.Series,
    leiden_series: pd.Series,
    suspicious_cells: pd.Index,
    gene_cache: dict[str, np.ndarray] | None = None,
) -> pd.DataFrame:
    rows = []
    suspicious_set = set(suspicious_cells)
    for cluster, idx in leiden_series.astype(str).groupby(leiden_series.astype(str)).groups.items():
        cells = pd.Index(idx)
        total = len(cells)
        source_labels = adata.obs.loc[cells, cfg["source_l3_col"]].astype(str)
        scanvi_labels = scanvi_series.loc[cells].astype(str)
        tissues = adata.obs.loc[cells, "tissue"].astype(str)
        core_labels = full_core.loc[cells, "core_l3_full"].astype(str)
        mismatch_fraction = float(full_core.loc[cells, "is_mismatch"].mean() * 100)
        cluster_suspicious = [cell for cell in cells if cell in suspicious_set]
        scores = family_scores_for_mask(
            adata,
            adata.obs_names.isin(cells),
            cfg["marker_groups"],
            gene_cache=gene_cache,
        )
        mismatch_cluster = mismatch.loc[mismatch.index.intersection(cells)]
        if len(mismatch_cluster):
            route_counts = (
                mismatch_cluster.groupby(["source_l3", "core_l3_compare"], dropna=False)
                .size()
                .rename("n_cells")
                .reset_index()
                .sort_values("n_cells", ascending=False)
            )
            top_route = route_counts.iloc[0]
            top_route_str = f"{top_route['source_l3']} -> {top_route['core_l3_compare']}"
        else:
            top_route_str = "matched_or_minor_shift"
        top_source = source_labels.value_counts().index[0]
        top_core = core_labels.value_counts().index[0]
        rows.append({
            "leiden": str(cluster),
            "n_cells": total,
            "top_tissue": tissues.value_counts().index[0],
            "top_tissue_pct": float(tissues.value_counts(normalize=True).iloc[0] * 100),
            "top_source_l3": top_source,
            "top_source_l3_pct": float(source_labels.value_counts(normalize=True).iloc[0] * 100),
            "top_scanvi_label": scanvi_labels.value_counts().index[0],
            "top_scanvi_label_pct": float(scanvi_labels.value_counts(normalize=True).iloc[0] * 100),
            "top_core_l3": top_core,
            "top_core_l3_pct": float(core_labels.value_counts(normalize=True).iloc[0] * 100),
            "mismatch_fraction_pct": mismatch_fraction,
            "n_suspicious_cells": len(cluster_suspicious),
            "top_mismatch_route": top_route_str,
            **scores,
        })
    review = pd.DataFrame(rows).sort_values(["n_suspicious_cells", "mismatch_fraction_pct", "n_cells"], ascending=[False, False, False]).reset_index(drop=True)
    review["provisional_annotation"] = review.apply(
        lambda row: choose_annotation(
            lineage,
            str(row["top_source_l3"]),
            str(row["top_core_l3"]),
            {k: row[k] for k in cfg["marker_groups"]},
            float(row["mismatch_fraction_pct"]) / 100,
        ),
        axis=1,
    )
    return review


def build_contact_sheet(out_dir: Path, stems: list[str], stem: str) -> None:
    img_paths = [(out_dir / "figures" / "png" / f"{s}.png") for s in stems]
    existing = [p for p in img_paths if p.exists()]
    if not existing:
        return
    n_cols = 2
    n_rows = int(np.ceil(len(existing) / n_cols))
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(16, max(7.0, 5.2 * n_rows)))
    axes = np.ravel(axes)
    for ax, img_path in zip(axes, existing):
        ax.imshow(mpimg.imread(img_path))
        ax.set_title(img_path.stem, fontsize=10, weight="bold")
        ax.axis("off")
    for ax in axes[len(existing):]:
        ax.axis("off")
    fig.suptitle(f"{out_dir.name} contact sheet", fontsize=16, weight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.985])
    save_figure(fig, out_dir, stem)


def write_judgment_md(lineage: str, out_dir: Path, review: pd.DataFrame, suspicious_routes: pd.DataFrame) -> None:
    top = review.head(5)
    lines = [
        f"# {lineage} scanvi/leiden review judgment (2026-07-07)",
        "",
        "## 核心判断",
        "",
    ]
    if lineage == "myeloid":
        lines.extend([
            "- 当前最值得人工复核的是 `Classical monocytes -> Neutrophil` 这条边界，而不是整条 myeloid 线。",
            "- 肺实质中的 alveolar/interstitial macrophage 大块 mismatch 更像命名粒度统一；`nose/sinus` 的 monocyte/neutrophil 切换更像需要重新列注释的 cluster。",
        ])
    elif lineage == "tnk":
        lines.extend([
            "- TNK 的主问题更像 `NK / CD8 / gdT / MAIT` 的边界漂移，而不是完全跨谱系错误。",
            "- 这条线需要 Leiden-split UMAP + marker 复核来决定哪些 cluster 应保持 `NK`，哪些应改成 `gdT` 或 `CD8 effector/TRM-like`。",
        ])
    else:
        lines.extend([
            "- epithelial 当前更像轻量级命名收敛，主问题集中在 `Ionocyte_Brush -> Ionocyte`，只有很小一部分流向 `Neuroendocrine`。",
            "- 这条线仍然值得做 Leiden 级别的对照，但优先级低于 myeloid 和 TNK。",
        ])
    lines.extend([
        "",
        "## 优先看的 clusters",
        "",
    ])
    for _, row in top.iterrows():
        lines.append(
            f"- Leiden `{row['leiden']}`: `{row['top_source_l3']}` -> `{row['top_core_l3']}`，"
            f"`mismatch={row['mismatch_fraction_pct']:.1f}%`，"
            f"`suspicious_cells={int(row['n_suspicious_cells'])}`，"
            f"建议 `{row['provisional_annotation']}`"
        )
    lines.extend([
        "",
        "## 关键文件",
        "",
        "- `csv/*_cluster_review_table.tsv`：每个 Leiden cluster 的 provisional annotation 与 marker family score",
        "- `csv/*_leiden_by_scanvi_label.tsv`：Leiden 与 scanvi label 的交叉表",
        "- `csv/*_suspicious_routes.tsv`：本轮重点关注的 routes",
        "- `figures/png/*_source_scanvi_umap.png`：scanvi label 对应的 UMAP",
        "- `figures/png/*_leiden_umap.png`：Leiden 分群 UMAP",
        "- `figures/png/*_suspicious_cells_umap.png`：可疑 route cell 的 UMAP",
    ])
    (out_dir / "judgment_zh.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def process_lineage(lineage: str, cfg: dict) -> None:
    out_dir = OUT_ROOT / lineage
    for sub in ["csv", "logs", "figures/pdf", "figures/png"]:
        (out_dir / sub).mkdir(parents=True, exist_ok=True)

    backed_mode = "r" if lineage == "epithelial" else None
    log_step(lineage, f"read_h5ad start backed={backed_mode!r}")
    if backed_mode is None:
        adata = sc.read_h5ad(cfg["source_h5ad"])
    else:
        adata = sc.read_h5ad(cfg["source_h5ad"], backed=backed_mode)
    log_step(lineage, f"read_h5ad done n_obs={adata.n_obs} n_vars={adata.n_vars}")
    mismatch = pd.read_csv(cfg["mismatch_tsv"], sep="\t", index_col=0)
    log_step(lineage, f"loaded mismatch rows={len(mismatch)}")

    umap_key = resolve_umap_key(adata, cfg["umap_keys"])
    rep_key = resolve_rep_key(adata, cfg["scanvi_rep_keys"])
    source_l2 = adata.obs[cfg["source_l2_col"]].astype(str)
    source_l3 = adata.obs[cfg["source_l3_col"]].astype(str)
    scanvi_series = adata.obs[cfg["scanvi_col"]].astype(str) if cfg["scanvi_col"] in adata.obs.columns else source_l3
    leiden_label = "codex_leiden_r1.0"
    leiden_cache_path = out_dir / "csv" / f"{lineage}_cell_leiden_assignments.tsv"
    if leiden_cache_path.exists():
        cached = pd.read_csv(leiden_cache_path, sep="\t", index_col=0)
        if list(cached.index) == list(adata.obs_names) and leiden_label in cached.columns:
            leiden_series = cached[leiden_label].astype(str)
            log_step(lineage, f"reused cached Leiden from {leiden_cache_path.name} n_clusters={leiden_series.nunique()}")
        else:
            log_step(lineage, f"cached Leiden mismatch; recomputing from {rep_key}")
            leiden_series = compute_codex_leiden(adata, rep_key, resolution=1.0)
            pd.DataFrame({leiden_label: leiden_series}, index=adata.obs_names).to_csv(leiden_cache_path, sep="\t")
            log_step(lineage, f"compute Leiden done n_clusters={leiden_series.nunique()} and cached")
    else:
        log_step(lineage, f"compute Leiden start rep={rep_key} resolution=1.0")
        leiden_series = compute_codex_leiden(adata, rep_key, resolution=1.0)
        pd.DataFrame({leiden_label: leiden_series}, index=adata.obs_names).to_csv(leiden_cache_path, sep="\t")
        log_step(lineage, f"compute Leiden done n_clusters={leiden_series.nunique()} and cached")

    full_core = build_full_core_labels(adata.obs_names, source_l2, source_l3, mismatch)
    suspicious_mask = build_suspicious_mask(mismatch, cfg)
    suspicious_routes = mismatch.loc[suspicious_mask].copy()
    suspicious_routes.to_csv(out_dir / "csv" / f"{lineage}_suspicious_routes.tsv", sep="\t", index=True)
    log_step(lineage, f"wrote suspicious routes n={len(suspicious_routes)}")

    tissue_cross = (
        adata.obs.assign(leiden=leiden_series, tissue=adata.obs["tissue"].astype(str))
        .groupby(["leiden", "tissue"], observed=True)
        .size()
        .unstack(fill_value=0)
        .sort_index()
    )
    tissue_cross.to_csv(out_dir / "csv" / f"{lineage}_leiden_by_tissue.tsv", sep="\t")

    scanvi_cross = (
        pd.DataFrame({"leiden": leiden_series, "scanvi_label": scanvi_series})
        .groupby(["leiden", "scanvi_label"], observed=True)
        .size()
        .unstack(fill_value=0)
        .sort_index()
    )
    scanvi_cross.to_csv(out_dir / "csv" / f"{lineage}_leiden_by_scanvi_label.tsv", sep="\t")

    source_cross = (
        pd.DataFrame({"leiden": leiden_series, "source_l3": source_l3})
        .groupby(["leiden", "source_l3"], observed=True)
        .size()
        .unstack(fill_value=0)
        .sort_index()
    )
    source_cross.to_csv(out_dir / "csv" / f"{lineage}_leiden_by_source_l3.tsv", sep="\t")

    core_cross = (
        pd.DataFrame({"leiden": leiden_series, "core_l3": full_core["core_l3_full"]})
        .groupby(["leiden", "core_l3"], observed=True)
        .size()
        .unstack(fill_value=0)
        .sort_index()
    )
    core_cross.to_csv(out_dir / "csv" / f"{lineage}_leiden_by_core_l3.tsv", sep="\t")
    log_step(lineage, "wrote leiden cross tables")

    genes = pick_available_genes(adata, cfg["focus_genes"])
    cache_genes = pick_available_genes(
        adata,
        sorted(set(genes).union({gene for gene_list in cfg["marker_groups"].values() for gene in gene_list})),
    )
    log_step(lineage, f"marker genes available n={len(genes)}; cache genes n={len(cache_genes)}")
    gene_cache = build_gene_cache(adata, cache_genes)
    log_step(lineage, f"gene cache built n={len(gene_cache)}")
    log_step(lineage, "build cluster review table start")
    review = build_cluster_review_table(
        lineage,
        adata,
        cfg,
        mismatch,
        full_core,
        scanvi_series,
        leiden_series,
        suspicious_routes.index,
        gene_cache=gene_cache,
    )
    review.to_csv(out_dir / "csv" / f"{lineage}_cluster_review_table.tsv", sep="\t", index=False)
    log_step(lineage, f"build cluster review table done rows={len(review)}")
    review_clusters = [str(x) for x in review.head(8)["leiden"].tolist()]
    marker_summary = build_marker_summary_by_leiden(
        adata,
        leiden_series,
        review_clusters,
        genes,
        gene_cache=gene_cache,
    )
    marker_summary.to_csv(out_dir / "csv" / f"{lineage}_marker_summary_by_leiden.tsv", sep="\t", index=False)
    log_step(lineage, f"marker summary done rows={len(marker_summary)}")

    log_step(lineage, "plotting heatmaps and UMAPs start")
    plot_heatmap(
        normalize_rows(scanvi_cross.loc[review_clusters] if all(c in scanvi_cross.index for c in review_clusters) else scanvi_cross.head(12)),
        f"{lineage} Leiden by scanvi label (row-normalized)",
        out_dir,
        f"{lineage}_leiden_by_scanvi_heatmap",
    )
    plot_heatmap(
        normalize_rows(core_cross.loc[review_clusters] if all(c in core_cross.index for c in review_clusters) else core_cross.head(12)),
        f"{lineage} Leiden by core compare label (row-normalized)",
        out_dir,
        f"{lineage}_leiden_by_core_heatmap",
        cmap="rocket",
    )
    plot_categorical_umap(
        adata,
        umap_key,
        scanvi_series,
        out_dir,
        f"{lineage}_source_scanvi_umap",
        f"{lineage} source scanvi label UMAP ({cfg['scanvi_col']})",
    )
    plot_categorical_umap(
        adata,
        umap_key,
        leiden_series,
        out_dir,
        f"{lineage}_leiden_umap",
        f"{lineage} Leiden UMAP ({leiden_label} on {rep_key})",
        top_n=12,
    )
    plot_suspicious_umap(
        adata,
        umap_key,
        suspicious_routes.index,
        out_dir,
        f"{lineage}_suspicious_cells_umap",
        f"{lineage} suspicious route cells on UMAP",
    )
    if genes:
        plot_marker_umap_strip(
            adata,
            umap_key,
            genes[:16],
            out_dir,
            f"{lineage}_marker_umap_strip",
            f"{lineage} marker UMAP strip",
            gene_cache=gene_cache,
        )
    if len(marker_summary):
        plot_leiden_dotplot(
            marker_summary,
            genes,
            out_dir,
            f"{lineage}_review_leiden_marker_dotplot",
            f"{lineage} review Leiden clusters marker dotplot",
        )
    log_step(lineage, "plotting primary figures done")

    build_contact_sheet(
        out_dir,
        [
            f"{lineage}_source_scanvi_umap",
            f"{lineage}_leiden_umap",
            f"{lineage}_suspicious_cells_umap",
            f"{lineage}_marker_umap_strip",
            f"{lineage}_leiden_by_scanvi_heatmap",
            f"{lineage}_leiden_by_core_heatmap",
            f"{lineage}_review_leiden_marker_dotplot",
        ],
        f"{lineage}_contact_sheet",
    )
    log_step(lineage, "contact sheet done")

    write_judgment_md(lineage, out_dir, review, suspicious_routes)
    note = textwrap.dedent(
        f"""\
        {lineage} non-stromal scanvi/leiden review

        Key files:
        - csv/{lineage}_cluster_review_table.tsv
        - csv/{lineage}_leiden_by_scanvi_label.tsv
        - csv/{lineage}_leiden_by_core_l3.tsv
        - csv/{lineage}_marker_summary_by_leiden.tsv
        - figures/png/{lineage}_contact_sheet.png
        - leiden was recomputed as {leiden_label} from {rep_key} at resolution 1.0
        """
    )
    (out_dir / "README.txt").write_text(note, encoding="utf-8")
    log_step(lineage, "README and judgment written")
    if getattr(adata, "isbacked", False):
        adata.file.close()
        log_step(lineage, "backed file closed")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Build non-stromal scanvi/leiden review bundles.")
    parser.add_argument("--lineages", nargs="*", choices=sorted(LINEAGE_CONFIGS.keys()), help="Optional subset of lineages to process.")
    return parser.parse_args()


def main() -> None:
    sns.set_theme(style="white")
    args = parse_args()
    target_lineages = args.lineages if args.lineages else list(LINEAGE_CONFIGS.keys())
    for lineage in target_lineages:
        cfg = LINEAGE_CONFIGS[lineage]
        process_lineage(lineage, cfg)


if __name__ == "__main__":
    main()
