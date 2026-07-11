#!/usr/bin/env python3
"""Repeat mismatch review and scanvi-plus-cluster annotation audit for stromal lineages."""

from __future__ import annotations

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
MISMATCH_ROOT = EXP_ROOT / "runtime" / "coredata_mismatch_details_20260707"
OUT_ROOT = EXP_ROOT / "runtime" / "stromal_lineages_review_20260707"
OUT_ROOT.mkdir(parents=True, exist_ok=True)

UPPER_AIRWAY_TISSUES = ["nose", "sinus", "respiratory airway"]
ALL_TISSUES = ["nose", "sinus", "respiratory airway", "lung parenchyma"]

LINEAGE_CONFIGS = {
    "stromal_smc": {
        "source_path": Path("/home/h2048/data/py/0508/stromal_branch_rerun_rm_endothelial6_52_20260508/smc/adata_smc_reference_v1_5_branchwise.h5ad"),
        "core_path": Path("/home/h2048/data/coredata0524/stromal_smc_tissue_comparison_final_fullgene.h5ad"),
        "markers": [
            "ACTA2", "TAGLN", "MYH11", "DES",
            "RGS5", "PDGFRB", "NOTCH3", "CSPG4",
            "KCNJ8", "ABCC9", "COL4A1", "COL15A1",
            "SOX10", "PLP1", "S100B",
        ],
        "score_sets": {
            "smooth_score": ["ACTA2", "MYH11", "TAGLN"],
            "pericyte_score": ["RGS5", "PDGFRB", "NOTCH3"],
            "neural_score": ["SOX10", "PLP1", "S100B"],
        },
    },
    "stromal_endothelial": {
        "source_path": Path("/home/h2048/data/py/0508/stromal_branch_rerun_rm_endothelial6_52_20260508/endothelial/adata_endothelial_reference_v1_5_branchwise.h5ad"),
        "core_path": Path("/home/h2048/data/coredata0524/stromal_endothelial_tissue_comparison_final_fullgene.h5ad"),
        "markers": [
            "PECAM1", "VWF", "EMCN", "KDR",
            "CA4", "RGCC",
            "GJA5", "EFNB2", "SOX17", "CXCL12",
            "ACKR1", "SELP", "PLVAP",
            "CCL21", "LYVE1", "PDPN", "FLT4",
        ],
        "score_sets": {
            "capillary_score": ["CA4", "RGCC", "EMCN", "KDR"],
            "arterial_score": ["GJA5", "EFNB2", "SOX17", "CXCL12"],
            "venous_score": ["ACKR1", "SELP", "PLVAP", "VWF"],
            "lymphatic_score": ["CCL21", "LYVE1", "PDPN", "FLT4"],
        },
    },
    "stromal_fibroblast": {
        "source_path": Path("/home/h2048/data/py/0508/stromal_branch_rerun_rm_endothelial6_52_20260508/fibroblast/adata_fibroblast_reference_v1_5_branchwise.h5ad"),
        "core_path": Path("/home/h2048/data/coredata0524/stromal_fibroblast_tissue_comparison_final_fullgene.h5ad"),
        "markers": [
            "DCN", "LUM", "COL1A1", "COL3A1", "PI16", "CFD", "C7",
            "COL15A1", "COL13A1", "FBLN1", "CXCL14",
            "ACTA2", "TAGLN", "POSTN", "TNC",
            "PECAM1", "EMCN",
        ],
        "score_sets": {
            "matrix_score": ["DCN", "LUM", "COL1A1", "COL3A1", "PI16", "CFD"],
            "myofibro_score": ["ACTA2", "TAGLN", "POSTN", "TNC"],
            "endothelial_carryover_score": ["PECAM1", "EMCN"],
            "upper_airway_fibro_score": ["C7", "FBLN1", "CXCL14", "COL13A1", "COL15A1"],
        },
    },
}


def save_figure(fig, out_dir: Path, stem: str) -> None:
    (out_dir / "figures" / "pdf").mkdir(parents=True, exist_ok=True)
    (out_dir / "figures" / "png").mkdir(parents=True, exist_ok=True)
    fig.savefig(out_dir / "figures" / "pdf" / f"{stem}.pdf", dpi=160, bbox_inches="tight", facecolor="white")
    fig.savefig(out_dir / "figures" / "png" / f"{stem}.png", dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def resolve_umap_key(adata) -> str:
    for key in ["X_umap_scanvi_corrected", "X_umap_scanvi", "X_umap", "X_umap_scvi", "X_umap_bbknn"]:
        if key in adata.obsm:
            return key
    raise KeyError("No usable UMAP key found.")


def gene_vector_from_source_raw(src, mask, gene: str) -> np.ndarray:
    if src.raw is None or gene not in src.raw.var_names:
        return np.array([])
    sub = src.raw[mask, gene].X
    arr = sub.toarray().ravel() if hasattr(sub, "toarray") else np.asarray(sub).ravel()
    if len(arr) and np.nanmax(arr) > 30:
        arr = np.log1p(arr)
    return arr


def gene_vector_from_core(core, mask, gene: str) -> np.ndarray:
    if gene not in core.var_names:
        return np.array([])
    sub = core[mask, gene].X
    arr = sub.toarray().ravel() if hasattr(sub, "toarray") else np.asarray(sub).ravel()
    if len(arr) and np.nanmax(arr) > 30:
        arr = np.log1p(arr)
    return arr


def compute_scanvi_leiden_r1p0(core) -> str:
    key = "leiden_scanvi_r1p0"
    tmp = sc.AnnData(X=core.obsm["X_scanvi"])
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
    core.obs[key] = tmp.obs[key].astype(str).values
    return key


def write_schema_tables(lineage: str, src, core, out_dir: Path) -> None:
    rows = []
    for role, adata in [("source", src), ("coredata", core)]:
        for obsm_key in adata.obsm.keys():
            rows.append({"dataset": role, "kind": "obsm", "field": obsm_key, "n_unique": np.nan})
        for col in adata.obs.columns:
            if any(k in col.lower() for k in ["scanvi", "leiden", "cell_type", "tissue", "barcode", "batch", "cluster", "ann_level"]):
                try:
                    n_unique = int(adata.obs[col].astype(str).nunique())
                except Exception:
                    n_unique = np.nan
                rows.append({"dataset": role, "kind": "obs", "field": col, "n_unique": n_unique})
    schema_df = pd.DataFrame(rows).sort_values(["dataset", "kind", "field"])
    schema_df.to_csv(out_dir / "csv" / f"{lineage}_schema_inventory.tsv", sep="\t", index=False)

    carriers = []
    for col in [
        "source_cluster_id",
        "__reconstructed_cluster_id",
        "CHOIR_clusters_0.2",
        "leiden_bbknn",
        "leiden_bbknn_res1.0",
        "leiden_bbknn_res1.4",
        "leiden_bbknn_res1.8",
        "leiden_bbknn_res2.2",
        "leiden",
        "leiden_scanvi_r1p0",
        "subcluster_id",
    ]:
        if col in core.obs.columns:
            counts = core.obs[col].astype(str).value_counts(dropna=False)
            carriers.append(
                {
                    "carrier": col,
                    "n_clusters": int(counts.shape[0]),
                    "largest_cluster_n": int(counts.iloc[0]),
                    "largest_cluster_frac_pct": float(counts.iloc[0] / core.n_obs * 100),
                }
            )
    carrier_df = pd.DataFrame(carriers).sort_values(["n_clusters", "largest_cluster_frac_pct"], ascending=[True, True])
    carrier_df.to_csv(out_dir / "csv" / f"{lineage}_carrier_overview.tsv", sep="\t", index=False)


def build_count_tables(lineage: str, mismatch: pd.DataFrame, out_dir: Path) -> pd.DataFrame:
    l3 = (
        mismatch.groupby(["source_tissue", "source_l3", "core_l3_compare"], dropna=False)
        .size()
        .rename("n_cells")
        .reset_index()
        .sort_values(["source_tissue", "n_cells"], ascending=[True, False])
    )
    l3.to_csv(out_dir / "csv" / f"{lineage}_mismatch_counts_by_tissue_source_core_L3.tsv", sep="\t", index=False)

    l2 = (
        mismatch.groupby(["source_tissue", "source_l2", "core_l2_compare"], dropna=False)
        .size()
        .rename("n_cells")
        .reset_index()
        .sort_values(["source_tissue", "n_cells"], ascending=[True, False])
    )
    l2.to_csv(out_dir / "csv" / f"{lineage}_mismatch_counts_by_tissue_source_core_L2.tsv", sep="\t", index=False)

    upper = l3[l3["source_tissue"].isin(UPPER_AIRWAY_TISSUES)].copy()
    upper.to_csv(out_dir / "csv" / f"{lineage}_upper_airway_suspicious_routes.tsv", sep="\t", index=False)
    return l3


def build_state_count_tables(lineage: str, src, core, out_dir: Path) -> None:
    src_counts = (
        src.obs.groupby(["tissue", "cell_type_L3"], observed=True)
        .size()
        .rename("n_cells")
        .reset_index()
        .sort_values(["tissue", "n_cells"], ascending=[True, False])
    )
    src_counts.to_csv(out_dir / "csv" / f"{lineage}_source_state_counts_by_tissue.tsv", sep="\t", index=False)

    core_counts = (
        core.obs.groupby(["tissue", "cell_type_L3"], observed=True)
        .size()
        .rename("n_cells")
        .reset_index()
        .sort_values(["tissue", "n_cells"], ascending=[True, False])
    )
    core_counts.to_csv(out_dir / "csv" / f"{lineage}_core_state_counts_by_tissue.tsv", sep="\t", index=False)


def select_focus_routes(route_counts: pd.DataFrame) -> pd.DataFrame:
    upper = route_counts[route_counts["source_tissue"].isin(UPPER_AIRWAY_TISSUES)].head(10)
    overall = route_counts.head(10)
    selected = pd.concat([upper, overall], ignore_index=True).drop_duplicates()
    return selected.sort_values("n_cells", ascending=False).head(14).reset_index(drop=True)


def build_route_fraction_table(lineage: str, src, focus_routes: pd.DataFrame, out_dir: Path) -> pd.DataFrame:
    src_counts = (
        src.obs.assign(
            source_tissue=src.obs["tissue"].astype(str),
            source_l3=src.obs["cell_type_L3"].astype(str),
        )
        .groupby(["source_tissue", "source_l3"], observed=True)
        .size()
        .rename("total_source_cells")
        .reset_index()
    )
    out = focus_routes.merge(src_counts, on=["source_tissue", "source_l3"], how="left")
    out["route_fraction_within_source_pct"] = np.where(
        out["total_source_cells"] > 0,
        out["n_cells"] / out["total_source_cells"] * 100,
        np.nan,
    )
    out = out.sort_values(["source_tissue", "route_fraction_within_source_pct"], ascending=[True, False]).reset_index(drop=True)
    out.to_csv(out_dir / "csv" / f"{lineage}_suspicious_route_fraction.tsv", sep="\t", index=False)
    return out


def marker_summary_for_groups_src(src, groups, markers):
    rows = []
    for tissue, state in groups:
        mask = (src.obs["tissue"].astype(str) == tissue) & (src.obs["cell_type_L3"].astype(str) == state)
        n = int(mask.sum())
        if n == 0:
            continue
        for gene in markers:
            vals = gene_vector_from_source_raw(src, mask, gene)
            if len(vals) == 0:
                continue
            rows.append(
                {
                    "dataset": "source",
                    "tissue": tissue,
                    "state": state,
                    "n_cells": n,
                    "gene": gene,
                    "mean_expr": float(np.mean(vals)),
                    "pct_expr_gt0": float(np.mean(vals > 0) * 100),
                }
            )
    return pd.DataFrame(rows)


def marker_summary_for_groups_core(core, groups, markers):
    rows = []
    for tissue, state in groups:
        mask = (core.obs["tissue"].astype(str) == tissue) & (core.obs["cell_type_L3"].astype(str) == state)
        n = int(mask.sum())
        if n == 0:
            continue
        for gene in markers:
            vals = gene_vector_from_core(core, mask, gene)
            if len(vals) == 0:
                continue
            rows.append(
                {
                    "dataset": "coredata",
                    "tissue": tissue,
                    "state": state,
                    "n_cells": n,
                    "gene": gene,
                    "mean_expr": float(np.mean(vals)),
                    "pct_expr_gt0": float(np.mean(vals > 0) * 100),
                }
            )
    return pd.DataFrame(rows)


def marker_summary_by_route(src, core, mismatch, focus_routes, markers):
    rows = []
    for _, row in focus_routes.iterrows():
        tissue, src_state, core_state, n_cells = row["source_tissue"], row["source_l3"], row["core_l3_compare"], int(row["n_cells"])
        idx = mismatch.index[
            (mismatch["source_tissue"] == tissue)
            & (mismatch["source_l3"] == src_state)
            & (mismatch["core_l3_compare"] == core_state)
        ]
        if len(idx) == 0:
            continue
        src_mask = src.obs_names.isin(idx)
        core_mask = core.obs_names.isin(idx)
        for gene in markers:
            svals = gene_vector_from_source_raw(src, src_mask, gene)
            cvals = gene_vector_from_core(core, core_mask, gene)
            if len(svals) == 0 and len(cvals) == 0:
                continue
            rows.append(
                {
                    "source_tissue": tissue,
                    "source_l3": src_state,
                    "core_l3_compare": core_state,
                    "n_cells": n_cells,
                    "gene": gene,
                    "source_mean_expr": float(np.mean(svals)) if len(svals) else np.nan,
                    "core_mean_expr": float(np.mean(cvals)) if len(cvals) else np.nan,
                    "source_pct_expr_gt0": float(np.mean(svals > 0) * 100) if len(svals) else np.nan,
                    "core_pct_expr_gt0": float(np.mean(cvals > 0) * 100) if len(cvals) else np.nan,
                }
            )
    return pd.DataFrame(rows)


def heatmap_from_summary(df: pd.DataFrame, value_col: str, title: str, stem: str, markers: list[str], out_dir: Path) -> None:
    if df.empty:
        return
    plot_df = df.copy()
    plot_df["group"] = plot_df["tissue"].astype(str) + " | " + plot_df["state"].astype(str)
    pivot = plot_df.pivot(index="group", columns="gene", values=value_col)
    pivot = pivot.loc[:, [g for g in markers if g in pivot.columns]]
    fig_h = max(4.5, 0.42 * pivot.shape[0] + 1.0)
    fig, ax = plt.subplots(figsize=(max(10.5, 0.55 * len(pivot.columns) + 4.0), fig_h))
    sns.heatmap(pivot, cmap="mako", linewidths=0.2, linecolor="white", ax=ax)
    ax.set_title(title, fontsize=14, weight="bold")
    ax.set_xlabel("")
    ax.set_ylabel("")
    fig.tight_layout()
    save_figure(fig, out_dir, stem)


def route_heatmap(route_df: pd.DataFrame, metric: str, title: str, stem: str, markers: list[str], out_dir: Path) -> None:
    if route_df.empty:
        return
    tmp = route_df.copy()
    tmp["route"] = tmp["source_tissue"].astype(str) + " | " + tmp["source_l3"].astype(str) + " -> " + tmp["core_l3_compare"].astype(str)
    pivot = tmp.pivot(index="route", columns="gene", values=metric)
    pivot = pivot.loc[:, [g for g in markers if g in pivot.columns]]
    fig_h = max(5.0, 0.40 * pivot.shape[0] + 1.2)
    fig, ax = plt.subplots(figsize=(max(11.5, 0.55 * len(pivot.columns) + 5.0), fig_h))
    sns.heatmap(pivot, cmap="rocket", linewidths=0.2, linecolor="white", ax=ax)
    ax.set_title(title, fontsize=14, weight="bold")
    ax.set_xlabel("")
    ax.set_ylabel("")
    fig.tight_layout()
    save_figure(fig, out_dir, stem)


def dotplot_from_summary(
    df: pd.DataFrame,
    mean_col: str,
    pct_col: str,
    label_cols: list[str],
    title: str,
    stem: str,
    markers: list[str],
    out_dir: Path,
) -> None:
    if df.empty:
        return
    plot_df = df.copy()
    plot_df = plot_df[plot_df["gene"].isin(markers)].copy()
    label_parts = [plot_df[col].astype(str) for col in label_cols]
    plot_df["group"] = label_parts[0]
    for part in label_parts[1:]:
        plot_df["group"] = plot_df["group"] + " | " + part
    group_order = list(dict.fromkeys(plot_df["group"].tolist()))
    gene_order = [g for g in markers if g in plot_df["gene"].unique()]
    x_map = {gene: idx for idx, gene in enumerate(gene_order)}
    y_map = {group: idx for idx, group in enumerate(group_order)}

    fig_h = max(4.6, 0.52 * len(group_order) + 1.2)
    fig_w = max(10.5, 0.56 * len(gene_order) + 4.0)
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    size_scale = 3.2
    scatter = ax.scatter(
        plot_df["gene"].map(x_map),
        plot_df["group"].map(y_map),
        c=plot_df[mean_col],
        s=np.clip(plot_df[pct_col], 1, 100) * size_scale,
        cmap="mako",
        edgecolors="none",
    )
    ax.set_xticks(range(len(gene_order)))
    ax.set_xticklabels(gene_order, rotation=45, ha="right")
    ax.set_yticks(range(len(group_order)))
    ax.set_yticklabels(group_order)
    ax.set_title(title, fontsize=14, weight="bold")
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.grid(axis="x", color="#e8e8e8", linewidth=0.5)
    cbar = fig.colorbar(scatter, ax=ax, fraction=0.032, pad=0.03)
    cbar.set_label("mean expr", fontsize=9)
    for pct, label in [(20, "20%"), (50, "50%"), (80, "80%")]:
        ax.scatter([], [], s=pct * size_scale, c="#4a6d7c", alpha=0.8, label=label)
    ax.legend(title="pct expr > 0", frameon=False, fontsize=8, title_fontsize=8, bbox_to_anchor=(1.01, 1), loc="upper left")
    fig.tight_layout()
    save_figure(fig, out_dir, stem)


def categorical_umap(ax, coords: np.ndarray, values: pd.Series, title: str, max_legend: int = 20) -> None:
    vals = values.astype(str).fillna("NA")
    counts = vals.value_counts()
    if counts.shape[0] > max_legend:
        keep = counts.head(max_legend - 1).index
        vals = vals.where(vals.isin(keep), "other")
        counts = vals.value_counts()
    palette = sns.color_palette("tab20", n_colors=max(3, counts.shape[0]))
    color_map = {cat: palette[i % len(palette)] for i, cat in enumerate(counts.index.tolist())}
    ax.scatter(coords[:, 0], coords[:, 1], c="#d9d9d9", s=3, alpha=0.20, linewidths=0, rasterized=True)
    for cat in counts.index.tolist():
        mask = vals == cat
        ax.scatter(coords[mask, 0], coords[mask, 1], c=[color_map[cat]], s=5, alpha=0.9, linewidths=0, rasterized=True, label=f"{cat} (n={int(mask.sum())})")
    ax.set_title(title, fontsize=10, weight="bold")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.legend(frameon=False, fontsize=6, bbox_to_anchor=(1.02, 1), loc="upper left", markerscale=1.8)


def plot_scanvi_umap_bundle(lineage: str, core, mismatch: pd.DataFrame, leiden_col: str, out_dir: Path) -> None:
    umap_key = resolve_umap_key(core)
    coords = core.obsm[umap_key]
    mismatch_flag = pd.Series(core.obs_names.isin(mismatch.index), index=core.obs_names).map({True: "mismatch", False: "matched"})

    panel_specs = [
        ("tissue", core.obs["tissue"]),
        ("cell_type_L3", core.obs["cell_type_L3"]),
        ("cell_type_scanvi_pred", core.obs["cell_type_scanvi_pred"] if "cell_type_scanvi_pred" in core.obs.columns else core.obs["scanvi_label"]),
        ("source_cluster_id", core.obs["source_cluster_id"] if "source_cluster_id" in core.obs.columns else core.obs[leiden_col]),
        (leiden_col, core.obs[leiden_col]),
        ("mismatch_flag", mismatch_flag),
    ]
    fig, axes = plt.subplots(2, 3, figsize=(20, 12))
    for ax, (label, series) in zip(np.ravel(axes), panel_specs):
        categorical_umap(ax, coords, pd.Series(series, index=core.obs_names), f"{lineage} {label}")
    fig.suptitle(f"{lineage} scanvi UMAP bundle", fontsize=16, weight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.985])
    save_figure(fig, out_dir, f"{lineage}_scanvi_umap_bundle")


def plot_route_fraction_bars(lineage: str, route_frac: pd.DataFrame, out_dir: Path) -> None:
    if route_frac.empty:
        return
    plot_df = route_frac.copy()
    plot_df["route"] = plot_df["source_l3"].astype(str) + " -> " + plot_df["core_l3_compare"].astype(str)
    plot_df["route_label"] = plot_df["source_tissue"].astype(str) + " | " + plot_df["route"].astype(str)
    plot_df = plot_df.sort_values("route_fraction_within_source_pct", ascending=True)
    fig_h = max(4.8, 0.42 * len(plot_df) + 1.0)
    fig, ax = plt.subplots(figsize=(13.2, fig_h))
    palette = {
        "nose": "#2f6c8f",
        "sinus": "#b85c38",
        "respiratory airway": "#5f8f3f",
        "lung parenchyma": "#7f7f7f",
    }
    colors = plot_df["source_tissue"].map(palette).fillna("#7f7f7f")
    ax.barh(plot_df["route_label"], plot_df["route_fraction_within_source_pct"], color=colors)
    for y, (_, row) in enumerate(plot_df.iterrows()):
        ax.text(
            row["route_fraction_within_source_pct"] + 0.8,
            y,
            f"{int(row['n_cells'])}/{int(row['total_source_cells'])}",
            va="center",
            fontsize=8,
            color="#333333",
        )
    ax.set_title(f"{lineage} suspicious route fraction within source state", fontsize=14, weight="bold")
    ax.set_xlabel("route fraction within source state (%)")
    ax.set_ylabel("")
    ax.set_xlim(0, max(100, plot_df["route_fraction_within_source_pct"].max() * 1.16))
    fig.tight_layout()
    save_figure(fig, out_dir, f"{lineage}_suspicious_route_bars")


def dominant_label_summary(series: pd.Series) -> tuple[str, float, str]:
    vals = series.astype(str)
    vc = vals.value_counts(dropna=False)
    if vc.empty:
        return "NA", np.nan, ""
    dominant = vc.index[0]
    frac = float(vc.iloc[0] / vc.sum() * 100)
    top3 = "; ".join([f"{idx}:{count}" for idx, count in vc.head(3).items()])
    return dominant, frac, top3


def build_cluster_annotation_tables(lineage: str, core, mismatch: pd.DataFrame, carrier: str, out_dir: Path) -> None:
    rows = []
    label_rows = []
    tissue_rows = []
    df = core.obs[[carrier, "cell_type_L3", "cell_type_scanvi_pred", "tissue"]].copy()
    df["mismatch_flag"] = core.obs_names.isin(mismatch.index)
    if carrier not in df.columns:
        return
    for cluster, sub in df.groupby(carrier, observed=True):
        dom_l3, dom_l3_frac, top3_l3 = dominant_label_summary(sub["cell_type_L3"])
        dom_scanvi, dom_scanvi_frac, top3_scanvi = dominant_label_summary(sub["cell_type_scanvi_pred"])
        dom_tissue, dom_tissue_frac, top3_tissue = dominant_label_summary(sub["tissue"])
        rows.append(
            {
                "cluster": str(cluster),
                "n_cells": int(sub.shape[0]),
                "mismatch_cells": int(sub["mismatch_flag"].sum()),
                "mismatch_fraction_pct": float(sub["mismatch_flag"].mean() * 100),
                "dominant_cell_type_L3": dom_l3,
                "dominant_cell_type_L3_frac_pct": dom_l3_frac,
                "dominant_scanvi_pred": dom_scanvi,
                "dominant_scanvi_pred_frac_pct": dom_scanvi_frac,
                "dominant_tissue": dom_tissue,
                "dominant_tissue_frac_pct": dom_tissue_frac,
                "top3_cell_type_L3": top3_l3,
                "top3_scanvi_pred": top3_scanvi,
                "top3_tissue": top3_tissue,
            }
        )
        for label, count in sub["cell_type_L3"].astype(str).value_counts().items():
            label_rows.append({"cluster": str(cluster), "label_type": "cell_type_L3", "label": label, "n_cells": int(count), "fraction_pct": float(count / sub.shape[0] * 100)})
        for label, count in sub["cell_type_scanvi_pred"].astype(str).value_counts().items():
            label_rows.append({"cluster": str(cluster), "label_type": "cell_type_scanvi_pred", "label": label, "n_cells": int(count), "fraction_pct": float(count / sub.shape[0] * 100)})
        for label, count in sub["tissue"].astype(str).value_counts().items():
            tissue_rows.append({"cluster": str(cluster), "tissue": label, "n_cells": int(count), "fraction_pct": float(count / sub.shape[0] * 100)})

    summary_df = pd.DataFrame(rows).sort_values("n_cells", ascending=False)
    summary_df.to_csv(out_dir / "csv" / f"{lineage}_cluster_annotation_{carrier}.tsv", sep="\t", index=False)
    pd.DataFrame(label_rows).to_csv(out_dir / "csv" / f"{lineage}_cluster_label_composition_{carrier}.tsv", sep="\t", index=False)
    pd.DataFrame(tissue_rows).to_csv(out_dir / "csv" / f"{lineage}_cluster_tissue_composition_{carrier}.tsv", sep="\t", index=False)


def plot_cluster_composition_bars(lineage: str, carrier: str, out_dir: Path) -> None:
    label_path = out_dir / "csv" / f"{lineage}_cluster_label_composition_{carrier}.tsv"
    tissue_path = out_dir / "csv" / f"{lineage}_cluster_tissue_composition_{carrier}.tsv"
    if not label_path.exists() or not tissue_path.exists():
        return
    label_df = pd.read_csv(label_path, sep="\t")
    tissue_df = pd.read_csv(tissue_path, sep="\t")

    for label_type, stem in [("cell_type_L3", "current_l3"), ("cell_type_scanvi_pred", "scanvi_pred")]:
        sub = label_df[label_df["label_type"] == label_type].copy()
        if sub.empty:
            continue
        pivot = sub.pivot(index="cluster", columns="label", values="fraction_pct").fillna(0)
        pivot = pivot.loc[pivot.sum(axis=1).sort_values(ascending=False).index]
        fig, ax = plt.subplots(figsize=(max(10.0, 0.55 * pivot.shape[0] + 4.0), 6.2))
        colors = sns.color_palette("tab20", n_colors=pivot.shape[1])
        bottom = np.zeros(pivot.shape[0])
        for color, col in zip(colors, pivot.columns):
            ax.bar(pivot.index.astype(str), pivot[col].values, bottom=bottom, label=col, color=color, width=0.8)
            bottom += pivot[col].values
        ax.set_title(f"{lineage} {carrier} composition by {label_type}", fontsize=13, weight="bold")
        ax.set_ylabel("fraction within cluster (%)")
        ax.set_xlabel("cluster")
        ax.tick_params(axis="x", rotation=45)
        ax.legend(frameon=False, fontsize=7, bbox_to_anchor=(1.02, 1), loc="upper left")
        fig.tight_layout()
        save_figure(fig, out_dir, f"{lineage}_{carrier}_{stem}_stacked_bar")

    pivot = tissue_df.pivot(index="cluster", columns="tissue", values="fraction_pct").fillna(0)
    pivot = pivot.loc[pivot.sum(axis=1).sort_values(ascending=False).index]
    fig, ax = plt.subplots(figsize=(max(10.0, 0.55 * pivot.shape[0] + 4.0), 6.2))
    colors = sns.color_palette("Set2", n_colors=pivot.shape[1])
    bottom = np.zeros(pivot.shape[0])
    for color, col in zip(colors, pivot.columns):
        ax.bar(pivot.index.astype(str), pivot[col].values, bottom=bottom, label=col, color=color, width=0.8)
        bottom += pivot[col].values
    ax.set_title(f"{lineage} {carrier} tissue composition", fontsize=13, weight="bold")
    ax.set_ylabel("fraction within cluster (%)")
    ax.set_xlabel("cluster")
    ax.tick_params(axis="x", rotation=45)
    ax.legend(frameon=False, fontsize=7, bbox_to_anchor=(1.02, 1), loc="upper left")
    fig.tight_layout()
    save_figure(fig, out_dir, f"{lineage}_{carrier}_tissue_stacked_bar")


def build_focus_state_judgment_summary(lineage: str, src_summary: pd.DataFrame, core_summary: pd.DataFrame, score_sets: dict[str, list[str]], out_dir: Path) -> pd.DataFrame:
    interest = pd.concat([src_summary, core_summary], ignore_index=True)
    if interest.empty:
        out = pd.DataFrame()
        out.to_csv(out_dir / "csv" / f"{lineage}_focus_state_judgment_summary.tsv", sep="\t", index=False)
        return out
    wide = interest.pivot_table(index=["dataset", "tissue", "state", "n_cells"], columns="gene", values="mean_expr").reset_index()
    for genes in score_sets.values():
        for gene in genes:
            if gene not in wide.columns:
                wide[gene] = np.nan
    for score_name, genes in score_sets.items():
        wide[score_name] = wide[genes].mean(axis=1)
    wide.to_csv(out_dir / "csv" / f"{lineage}_focus_state_judgment_summary.tsv", sep="\t", index=False)
    return wide


def plot_score_heatmap(lineage: str, judge: pd.DataFrame, score_cols: list[str], out_dir: Path) -> None:
    if judge.empty:
        return
    plot_df = judge.copy()
    plot_df["group"] = plot_df["dataset"].astype(str) + " | " + plot_df["tissue"].astype(str) + " | " + plot_df["state"].astype(str)
    pivot = plot_df.set_index("group")[score_cols]
    fig_h = max(4.2, 0.43 * pivot.shape[0] + 1.0)
    fig, ax = plt.subplots(figsize=(max(8.5, 1.6 * len(score_cols) + 3.5), fig_h))
    sns.heatmap(pivot, cmap="crest", linewidths=0.25, linecolor="white", annot=True, fmt=".2f", ax=ax)
    ax.set_title(f"{lineage} focus groups score heatmap", fontsize=14, weight="bold")
    ax.set_xlabel("")
    ax.set_ylabel("")
    fig.tight_layout()
    save_figure(fig, out_dir, f"{lineage}_focus_score_heatmap")


def build_contact_sheet(lineage: str, stems: list[str], out_dir: Path) -> None:
    png_dir = out_dir / "figures" / "png"
    existing = [png_dir / f"{stem}.png" for stem in stems if (png_dir / f"{stem}.png").exists()]
    if not existing:
        return
    n_cols = 2
    n_rows = int(np.ceil(len(existing) / n_cols))
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(16, max(7.0, 5.0 * n_rows)))
    axes = np.ravel(axes)
    for ax, img_path in zip(axes, existing):
        img = mpimg.imread(img_path)
        ax.imshow(img)
        ax.set_title(img_path.stem, fontsize=10, weight="bold")
        ax.axis("off")
    for ax in axes[len(existing):]:
        ax.axis("off")
    fig.suptitle(f"{lineage} contact sheet", fontsize=16, weight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.985])
    save_figure(fig, out_dir, f"{lineage}_contact_sheet")


def write_readme(lineage: str, leiden_col: str, out_dir: Path) -> None:
    note = textwrap.dedent(
        f"""\
        {lineage}_review_20260707

        Key reading hints:
        - source_cluster_id and __reconstructed_cluster_id are preserved as the most stable re-annotation carriers.
        - {leiden_col} is the default scanvi-UMAP Leiden-style carrier for this review package.
        - route-level plots focus on mismatch directions rather than whole-lineage averages.
        - the scanvi UMAP bundle is the fastest way to compare tissue, current labels, scanvi predictions, carrier clusters, and mismatch burden.
        """
    )
    (out_dir / "README.txt").write_text(note, encoding="utf-8")


def process_lineage(lineage: str, cfg: dict) -> None:
    out_dir = OUT_ROOT / lineage
    (out_dir / "csv").mkdir(parents=True, exist_ok=True)
    (out_dir / "logs").mkdir(parents=True, exist_ok=True)

    mismatch_path = MISMATCH_ROOT / lineage / f"{lineage}_mismatch_details.tsv"
    mismatch = pd.read_csv(mismatch_path, sep="\t", index_col=0)
    src = sc.read_h5ad(cfg["source_path"])
    core = sc.read_h5ad(cfg["core_path"])

    chosen_leiden = compute_scanvi_leiden_r1p0(core)
    write_schema_tables(lineage, src, core, out_dir)
    route_counts = build_count_tables(lineage, mismatch, out_dir)
    build_state_count_tables(lineage, src, core, out_dir)
    focus_routes = select_focus_routes(route_counts)
    focus_routes.to_csv(out_dir / "csv" / f"{lineage}_focus_routes_selected.tsv", sep="\t", index=False)
    route_fraction = build_route_fraction_table(lineage, src, focus_routes, out_dir)

    source_groups = list(dict.fromkeys(zip(focus_routes["source_tissue"].astype(str), focus_routes["source_l3"].astype(str))))
    core_groups = list(dict.fromkeys(zip(focus_routes["source_tissue"].astype(str), focus_routes["core_l3_compare"].astype(str))))

    src_summary = marker_summary_for_groups_src(src, source_groups, cfg["markers"])
    core_summary = marker_summary_for_groups_core(core, core_groups, cfg["markers"])
    route_summary = marker_summary_by_route(src, core, mismatch, focus_routes, cfg["markers"])
    src_summary.to_csv(out_dir / "csv" / f"{lineage}_source_focus_marker_summary.tsv", sep="\t", index=False)
    core_summary.to_csv(out_dir / "csv" / f"{lineage}_core_focus_marker_summary.tsv", sep="\t", index=False)
    route_summary.to_csv(out_dir / "csv" / f"{lineage}_marker_summary_by_mismatch_route.tsv", sep="\t", index=False)

    plot_scanvi_umap_bundle(lineage, core, mismatch, chosen_leiden, out_dir)
    plot_route_fraction_bars(lineage, route_fraction, out_dir)

    heatmap_from_summary(src_summary, "mean_expr", f"{lineage} source focus marker heatmap", f"{lineage}_source_focus_marker_heatmap", cfg["markers"], out_dir)
    heatmap_from_summary(core_summary, "mean_expr", f"{lineage} core focus marker heatmap", f"{lineage}_core_focus_marker_heatmap", cfg["markers"], out_dir)
    dotplot_from_summary(src_summary, "mean_expr", "pct_expr_gt0", ["tissue", "state"], f"{lineage} source focus marker dotplot", f"{lineage}_source_focus_marker_dotplot", cfg["markers"], out_dir)
    dotplot_from_summary(core_summary, "mean_expr", "pct_expr_gt0", ["tissue", "state"], f"{lineage} core focus marker dotplot", f"{lineage}_core_focus_marker_dotplot", cfg["markers"], out_dir)
    route_heatmap(route_summary, "source_mean_expr", f"{lineage} route source marker heatmap", f"{lineage}_route_source_marker_heatmap", cfg["markers"], out_dir)
    route_heatmap(route_summary, "core_mean_expr", f"{lineage} route core marker heatmap", f"{lineage}_route_core_marker_heatmap", cfg["markers"], out_dir)
    dotplot_from_summary(route_summary, "source_mean_expr", "source_pct_expr_gt0", ["source_tissue", "source_l3", "core_l3_compare"], f"{lineage} route source marker dotplot", f"{lineage}_route_source_marker_dotplot", cfg["markers"], out_dir)
    dotplot_from_summary(route_summary, "core_mean_expr", "core_pct_expr_gt0", ["source_tissue", "source_l3", "core_l3_compare"], f"{lineage} route core marker dotplot", f"{lineage}_route_core_marker_dotplot", cfg["markers"], out_dir)

    judge = build_focus_state_judgment_summary(lineage, src_summary, core_summary, cfg["score_sets"], out_dir)
    plot_score_heatmap(lineage, judge, list(cfg["score_sets"].keys()), out_dir)

    for carrier in [chosen_leiden, "source_cluster_id", "__reconstructed_cluster_id"]:
        if carrier in core.obs.columns:
            build_cluster_annotation_tables(lineage, core, mismatch, carrier, out_dir)
            plot_cluster_composition_bars(lineage, carrier, out_dir)

    build_contact_sheet(
        lineage,
        [
            f"{lineage}_scanvi_umap_bundle",
            f"{lineage}_source_focus_marker_heatmap",
            f"{lineage}_core_focus_marker_heatmap",
            f"{lineage}_source_focus_marker_dotplot",
            f"{lineage}_core_focus_marker_dotplot",
            f"{lineage}_route_source_marker_dotplot",
            f"{lineage}_route_core_marker_dotplot",
            f"{lineage}_suspicious_route_bars",
            f"{lineage}_focus_score_heatmap",
            f"{lineage}_{chosen_leiden}_current_l3_stacked_bar",
            f"{lineage}_{chosen_leiden}_scanvi_pred_stacked_bar",
            f"{lineage}_{chosen_leiden}_tissue_stacked_bar",
        ],
        out_dir,
    )
    write_readme(lineage, chosen_leiden, out_dir)


def build_all_lineage_contact_sheet() -> None:
    stems = []
    for lineage in LINEAGE_CONFIGS:
        png = OUT_ROOT / lineage / "figures" / "png" / f"{lineage}_contact_sheet.png"
        if png.exists():
            stems.append(png)
    if not stems:
        return
    n_cols = 1
    n_rows = len(stems)
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(16, max(8.0, 7.5 * n_rows)))
    if n_rows == 1:
        axes = [axes]
    for ax, img_path in zip(axes, stems):
        img = mpimg.imread(img_path)
        ax.imshow(img)
        ax.set_title(img_path.stem, fontsize=11, weight="bold")
        ax.axis("off")
    fig.suptitle("stromal lineages review contact sheet", fontsize=16, weight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.985])
    save_figure(fig, OUT_ROOT, "stromal_lineages_review_contact_sheet")


def main() -> None:
    for lineage, cfg in LINEAGE_CONFIGS.items():
        process_lineage(lineage, cfg)
    build_all_lineage_contact_sheet()


if __name__ == "__main__":
    main()
