#!/usr/bin/env python3
"""Targeted epithelial review focused on Ionocyte_Brush / Ionocyte / Neuroendocrine."""

from __future__ import annotations

from anndata import AnnData
from pathlib import Path
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns


EXP_ROOT = Path("/home/h2048/docs/experiments/EXP-20260707-airway-fig2-5-full-panel-review")
OUT_DIR = EXP_ROOT / "runtime" / "non_stromal_scanvi_leiden_review_20260707" / "epithelial"
for sub in ["csv", "figures/pdf", "figures/png", "logs"]:
    (OUT_DIR / sub).mkdir(parents=True, exist_ok=True)

SRC_H5AD = "/home/h2048/data/py/0508/epithelial_scanvi_rm_leiden14_17_20260508/epithelial_scanvi_rm_leiden14_17_SELF_for_R.h5ad"
MISMATCH_TSV = str(EXP_ROOT / "runtime" / "coredata_mismatch_details_20260707" / "epithelial" / "epithelial_mismatch_details.tsv")
SCANVI_COL = "cell_type_scanvi_pred"
SOURCE_L3_COL = "cell_type_L3"
SOURCE_L2_COL = "cell_type_L2"
REP_KEY = "X_scanvi_fine"
UMAP_KEY = "X_umap"
FOCUS_GENES = [
    "FOXI1", "CFTR", "ATP6V1B1", "ATP6V0D2",
    "POU2F3", "TRPM5", "AVIL",
    "CHGA", "CHGB", "CALCA", "ASCL1", "INSM1", "SCG5",
]
MARKER_GROUPS = {
    "ionocyte": ["FOXI1", "CFTR", "ATP6V1B1", "ATP6V0D2"],
    "brush_tuft": ["POU2F3", "TRPM5", "AVIL"],
    "neuroendocrine": ["CHGA", "CHGB", "CALCA", "ASCL1", "INSM1", "SCG5"],
}


def save_figure(fig: plt.Figure, stem: str) -> None:
    fig.savefig(OUT_DIR / "figures" / "pdf" / f"{stem}.pdf", dpi=160, bbox_inches="tight", facecolor="white")
    fig.savefig(OUT_DIR / "figures" / "png" / f"{stem}.png", dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def gene_vector(adata, gene: str, keep_idx: np.ndarray | None = None) -> np.ndarray:
    if gene in adata.var_names:
        x = adata[:, gene].X
    elif adata.raw is not None and gene in adata.raw.var_names:
        x = adata.raw[:, gene].X
    else:
        return np.array([])
    arr = x.toarray().ravel() if hasattr(x, "toarray") else np.asarray(x).ravel()
    if len(arr) and np.nanmax(arr) > 30:
        arr = np.log1p(arr)
    return arr if keep_idx is None else arr[keep_idx]


def compute_leiden(rep: np.ndarray, obs_names: pd.Index) -> pd.Series:
    tmp = AnnData(X=np.asarray(rep))
    tmp.obs_names = obs_names.copy()
    sc.pp.neighbors(tmp, n_neighbors=15, method="gauss", use_rep="X")
    sc.tl.leiden(tmp, resolution=1.0, key_added="codex_leiden_r1.0")
    return tmp.obs["codex_leiden_r1.0"].astype(str).copy()


def downsample_indices(n_obs: int, keep_n: int = 140000) -> np.ndarray:
    if n_obs <= keep_n:
        return np.arange(n_obs)
    rng = np.random.default_rng(20260707)
    return np.sort(rng.choice(np.arange(n_obs), size=keep_n, replace=False))


def family_scores(adata, mask_idx: np.ndarray) -> dict[str, float]:
    out = {}
    for family, genes in MARKER_GROUPS.items():
        vals = []
        for gene in genes:
            arr = gene_vector(adata, gene)
            if len(arr):
                vals.append(float(np.mean(arr[mask_idx])))
        out[family] = float(np.mean(vals)) if vals else np.nan
    return out


def choose_annotation(scores: dict[str, float]) -> str:
    ion = scores.get("ionocyte", np.nan)
    brush = scores.get("brush_tuft", np.nan)
    neuro = scores.get("neuroendocrine", np.nan)
    if np.isfinite(neuro) and neuro > max((ion if np.isfinite(ion) else -np.inf), (brush if np.isfinite(brush) else -np.inf)) * 0.9:
        return "Neuroendocrine-like"
    if np.isfinite(brush) and brush > max((ion if np.isfinite(ion) else -np.inf), (neuro if np.isfinite(neuro) else -np.inf)) * 0.9:
        return "Brush/Tuft-like"
    return "Ionocyte-like"


def plot_categorical(coords: np.ndarray, values: pd.Series, stem: str, title: str, top_n: int = 10) -> None:
    vals = values.astype(str)
    top_cats = list(vals.value_counts().head(top_n).index)
    mapped = vals.where(vals.isin(top_cats), "Other")
    if len(mapped) > 140000:
        keep = downsample_indices(len(mapped), 140000)
        coords = coords[keep, :]
        mapped = mapped.iloc[keep]
    order = mapped.map(mapped.value_counts()).sort_values().index
    palette = sns.color_palette("tab20", n_colors=len(mapped.unique()))
    cmap = {cat: palette[i] for i, cat in enumerate(sorted(mapped.unique()))}
    fig, ax = plt.subplots(figsize=(8.4, 7.0))
    for cat in sorted(mapped.unique()):
        idx = order[mapped.loc[order] == cat]
        loc = mapped.index.get_indexer(idx)
        ax.scatter(coords[loc, 0], coords[loc, 1], s=4, linewidths=0, alpha=0.8, rasterized=True, c=[cmap[cat]], label=cat)
    ax.set_title(title, fontsize=14, weight="bold")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.legend(frameon=False, fontsize=7, markerscale=2.3, bbox_to_anchor=(1.02, 1), loc="upper left")
    fig.tight_layout()
    save_figure(fig, stem)


def plot_suspicious(coords: np.ndarray, suspicious_mask: np.ndarray, stem: str, title: str) -> None:
    if len(coords) > 160000:
        bg_idx = np.where(~suspicious_mask)[0]
        rng = np.random.default_rng(20260707)
        bg_keep = rng.choice(bg_idx, size=min(120000, len(bg_idx)), replace=False)
        keep_idx = np.sort(np.concatenate([bg_keep, np.where(suspicious_mask)[0]]))
        coords = coords[keep_idx, :]
        suspicious_mask = suspicious_mask[keep_idx]
    fig, ax = plt.subplots(figsize=(8.2, 7.0))
    ax.scatter(coords[:, 0], coords[:, 1], c="#d7d7d7", s=4, linewidths=0, alpha=0.35, rasterized=True)
    ax.scatter(coords[suspicious_mask, 0], coords[suspicious_mask, 1], c="#d94841", s=5.5, linewidths=0, alpha=0.9, rasterized=True)
    ax.set_title(title, fontsize=14, weight="bold")
    ax.set_xticks([])
    ax.set_yticks([])
    fig.tight_layout()
    save_figure(fig, stem)


def plot_gene_strip(adata, coords: np.ndarray, genes: list[str], stem: str, title: str) -> None:
    keep_idx = downsample_indices(adata.n_obs, 140000)
    sub_coords = coords[keep_idx, :]
    n_cols = 4
    n_rows = int(np.ceil(len(genes) / n_cols))
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(n_cols * 3.7, max(3.3, n_rows * 3.2)))
    axes = np.ravel(axes)
    for i, gene in enumerate(genes):
        ax = axes[i]
        vals = gene_vector(adata, gene, keep_idx=keep_idx)
        if not len(vals):
            ax.axis("off")
            continue
        order = np.argsort(vals)
        ax.scatter(sub_coords[order, 0], sub_coords[order, 1], c=vals[order], cmap="magma", s=4, linewidths=0, alpha=0.85, rasterized=True)
        ax.set_title(gene, fontsize=10, weight="bold")
        ax.set_xticks([])
        ax.set_yticks([])
    for j in range(len(genes), len(axes)):
        axes[j].axis("off")
    fig.suptitle(title, fontsize=14, weight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    save_figure(fig, stem)


def plot_heatmap(df: pd.DataFrame, stem: str, title: str, cmap: str = "mako") -> None:
    fig_h = max(4.5, 0.42 * df.shape[0] + 1.2)
    fig_w = max(7.5, 0.38 * df.shape[1] + 2.5)
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    sns.heatmap(df, cmap=cmap, linewidths=0.2, linecolor="white", ax=ax)
    ax.set_title(title, fontsize=14, weight="bold")
    ax.set_xlabel("")
    ax.set_ylabel("")
    fig.tight_layout()
    save_figure(fig, stem)


def plot_dotplot(summary: pd.DataFrame, genes: list[str], stem: str, title: str) -> None:
    plot_df = summary[summary["gene"].isin(genes)].copy()
    leiden_order = list(dict.fromkeys(plot_df["leiden"].astype(str).tolist()))
    x_map = {g: i for i, g in enumerate(genes)}
    y_map = {g: i for i, g in enumerate(leiden_order)}
    fig_h = max(4.6, 0.55 * len(leiden_order) + 1.2)
    fig_w = max(10.0, 0.55 * len(genes) + 4.0)
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    sca = ax.scatter(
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
    fig.colorbar(sca, ax=ax, fraction=0.032, pad=0.03)
    fig.tight_layout()
    save_figure(fig, stem)


def build_contact_sheet(stems: list[str]) -> None:
    imgs = [(OUT_DIR / "figures" / "png" / f"{stem}.png") for stem in stems if (OUT_DIR / "figures" / "png" / f"{stem}.png").exists()]
    if not imgs:
        return
    n_cols = 2
    n_rows = int(np.ceil(len(imgs) / n_cols))
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(16, max(7.0, 5.2 * n_rows)))
    axes = np.ravel(axes)
    for ax, img in zip(axes, imgs):
        ax.imshow(mpimg.imread(img))
        ax.set_title(img.stem, fontsize=10, weight="bold")
        ax.axis("off")
    for ax in axes[len(imgs):]:
        ax.axis("off")
    fig.suptitle("epithelial targeted review contact sheet", fontsize=16, weight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.985])
    save_figure(fig, "epithelial_contact_sheet")


def main() -> None:
    sns.set_theme(style="white")
    adata = sc.read_h5ad(SRC_H5AD, backed="r")
    mismatch = pd.read_csv(MISMATCH_TSV, sep="\t", index_col=0)

    obs = adata.obs.copy()
    obs["source_l2"] = obs[SOURCE_L2_COL].astype(str)
    obs["source_l3"] = obs[SOURCE_L3_COL].astype(str)
    obs["scanvi_label"] = obs[SCANVI_COL].astype(str)
    rep = np.asarray(adata.obsm[REP_KEY])
    coords = np.asarray(adata.obsm[UMAP_KEY])
    obs["codex_leiden_r1.0"] = compute_leiden(rep, obs.index)

    full_core = pd.DataFrame(index=obs.index)
    full_core["core_l3_full"] = obs["source_l3"]
    overlap = [idx for idx in mismatch.index if idx in full_core.index]
    full_core.loc[overlap, "core_l3_full"] = mismatch.loc[overlap, "core_l3_compare"].astype(str)
    full_core["is_mismatch"] = False
    full_core.loc[overlap, "is_mismatch"] = True

    suspicious_routes = mismatch[
        (mismatch["source_l3"].astype(str) == "Ionocyte_Brush")
        & (mismatch["core_l3_compare"].astype(str).isin(["Ionocyte", "Neuroendocrine"]))
    ].copy()
    suspicious_routes.to_csv(OUT_DIR / "csv" / "epithelial_suspicious_routes.tsv", sep="\t", index=True)

    leiden_series = obs["codex_leiden_r1.0"].astype(str)
    scanvi_cross = (
        pd.DataFrame({"leiden": leiden_series, "scanvi_label": obs["scanvi_label"]})
        .groupby(["leiden", "scanvi_label"], observed=True)
        .size()
        .unstack(fill_value=0)
        .sort_index()
    )
    scanvi_cross.to_csv(OUT_DIR / "csv" / "epithelial_leiden_by_scanvi_label.tsv", sep="\t")

    core_cross = (
        pd.DataFrame({"leiden": leiden_series, "core_l3": full_core["core_l3_full"]})
        .groupby(["leiden", "core_l3"], observed=True)
        .size()
        .unstack(fill_value=0)
        .sort_index()
    )
    core_cross.to_csv(OUT_DIR / "csv" / "epithelial_leiden_by_core_l3.tsv", sep="\t")

    tissue_cross = (
        pd.DataFrame({"leiden": leiden_series, "tissue": obs["tissue"].astype(str)})
        .groupby(["leiden", "tissue"], observed=True)
        .size()
        .unstack(fill_value=0)
        .sort_index()
    )
    tissue_cross.to_csv(OUT_DIR / "csv" / "epithelial_leiden_by_tissue.tsv", sep="\t")

    suspicious_set = set(suspicious_routes.index)
    rows = []
    for cluster, idx in leiden_series.groupby(leiden_series).groups.items():
        cells = pd.Index(idx)
        loc = obs.index.get_indexer(cells)
        scores = family_scores(adata, loc)
        source_labels = obs.loc[cells, "source_l3"].astype(str)
        scanvi_labels = obs.loc[cells, "scanvi_label"].astype(str)
        core_labels = full_core.loc[cells, "core_l3_full"].astype(str)
        tissues = obs.loc[cells, "tissue"].astype(str)
        mismatch_fraction = float(full_core.loc[cells, "is_mismatch"].mean() * 100)
        cluster_mismatch = mismatch.loc[mismatch.index.intersection(cells)]
        if len(cluster_mismatch):
            route_counts = (
                cluster_mismatch.groupby(["source_l3", "core_l3_compare"], dropna=False)
                .size()
                .rename("n_cells")
                .reset_index()
                .sort_values("n_cells", ascending=False)
            )
            top_route = route_counts.iloc[0]
            top_route_str = f"{top_route['source_l3']} -> {top_route['core_l3_compare']}"
        else:
            top_route_str = "matched_or_minor_shift"
        n_suspicious = sum(cell in suspicious_set for cell in cells)
        rows.append({
            "leiden": str(cluster),
            "n_cells": len(cells),
            "top_tissue": tissues.value_counts().index[0],
            "top_tissue_pct": float(tissues.value_counts(normalize=True).iloc[0] * 100),
            "top_source_l3": source_labels.value_counts().index[0],
            "top_source_l3_pct": float(source_labels.value_counts(normalize=True).iloc[0] * 100),
            "top_scanvi_label": scanvi_labels.value_counts().index[0],
            "top_scanvi_label_pct": float(scanvi_labels.value_counts(normalize=True).iloc[0] * 100),
            "top_core_l3": core_labels.value_counts().index[0],
            "top_core_l3_pct": float(core_labels.value_counts(normalize=True).iloc[0] * 100),
            "mismatch_fraction_pct": mismatch_fraction,
            "n_suspicious_cells": n_suspicious,
            "top_mismatch_route": top_route_str,
            **scores,
            "provisional_annotation": choose_annotation(scores),
        })
    review = pd.DataFrame(rows).sort_values(["n_suspicious_cells", "mismatch_fraction_pct", "n_cells"], ascending=[False, False, False]).reset_index(drop=True)
    review.to_csv(OUT_DIR / "csv" / "epithelial_cluster_review_table.tsv", sep="\t", index=False)

    review_clusters = [str(x) for x in review.head(8)["leiden"].tolist()]
    marker_rows = []
    genes = [g for g in FOCUS_GENES if (g in adata.var_names) or (adata.raw is not None and g in adata.raw.var_names)]
    for cluster in review_clusters:
        mask = leiden_series == cluster
        idx = np.where(mask.to_numpy())[0]
        for gene in genes:
            vals = gene_vector(adata, gene)
            if not len(vals):
                continue
            cluster_vals = vals[idx]
            marker_rows.append({
                "leiden": cluster,
                "n_cells": len(idx),
                "gene": gene,
                "mean_expr": float(np.mean(cluster_vals)),
                "pct_expr_gt0": float(np.mean(cluster_vals > 0) * 100),
            })
    marker_summary = pd.DataFrame(marker_rows)
    marker_summary.to_csv(OUT_DIR / "csv" / "epithelial_marker_summary_by_leiden.tsv", sep="\t", index=False)

    plot_heatmap(scanvi_cross.div(scanvi_cross.sum(axis=1).replace(0, np.nan), axis=0).fillna(0), "epithelial_leiden_by_scanvi_heatmap", "epithelial Leiden r1.0 by scanvi label")
    plot_heatmap(core_cross.div(core_cross.sum(axis=1).replace(0, np.nan), axis=0).fillna(0), "epithelial_leiden_by_core_heatmap", "epithelial Leiden r1.0 by core compare label", cmap="rocket")
    plot_categorical(coords, obs["scanvi_label"], "epithelial_source_scanvi_umap", "epithelial source scanvi label UMAP")
    plot_categorical(coords, leiden_series, "epithelial_leiden_umap", "epithelial codex Leiden r1.0 UMAP", top_n=12)
    suspicious_mask = obs.index.isin(suspicious_routes.index)
    plot_suspicious(coords, suspicious_mask, "epithelial_suspicious_cells_umap", "epithelial suspicious route cells on UMAP")
    plot_gene_strip(adata, coords, genes[:16], "epithelial_marker_umap_strip", "epithelial marker UMAP strip")
    if len(marker_summary):
        plot_dotplot(marker_summary, genes, "epithelial_review_leiden_marker_dotplot", "epithelial review Leiden clusters marker dotplot")
    build_contact_sheet([
        "epithelial_source_scanvi_umap",
        "epithelial_leiden_umap",
        "epithelial_suspicious_cells_umap",
        "epithelial_marker_umap_strip",
        "epithelial_leiden_by_scanvi_heatmap",
        "epithelial_leiden_by_core_heatmap",
        "epithelial_review_leiden_marker_dotplot",
    ])

    note = textwrap.dedent(
        """\
        epithelial targeted non-stromal review

        Key files:
        - csv/epithelial_cluster_review_table.tsv
        - csv/epithelial_leiden_by_scanvi_label.tsv
        - csv/epithelial_leiden_by_core_l3.tsv
        - csv/epithelial_marker_summary_by_leiden.tsv
        - figures/png/epithelial_contact_sheet.png
        - Leiden was recomputed as codex_leiden_r1.0 from X_scanvi_fine
        """
    )
    (OUT_DIR / "README.txt").write_text(note, encoding="utf-8")

    judgment = textwrap.dedent(
        """\
        # epithelial targeted review judgment (2026-07-07)

        - 这条线主要还是 `Ionocyte_Brush -> Ionocyte` 的 nomenclature 收敛，不像 TNK 或 myeloid 那样有大块跨谱系边界问题。
        - 但 `Ionocyte_Brush -> Neuroendocrine` 这条小支路值得单独盯住；如果它集中在少数 Leiden r1.0 clusters 且 `CHGA/CHGB/CALCA/ASCL1` 上来，就应优先人工重列注释。
        - 本轮的首要人工入口是 `epithelial_contact_sheet.png` 和 `epithelial_cluster_review_table.tsv`。
        """
    )
    (OUT_DIR / "judgment_zh.md").write_text(judgment, encoding="utf-8")


if __name__ == "__main__":
    main()
