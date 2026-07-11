#!/usr/bin/env python3
"""Focused stromal SMC mismatch analysis with marker visualization and CSV export."""

from __future__ import annotations

from pathlib import Path
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns


EXP_ROOT = Path("/home/h2048/docs/experiments/EXP-20260707-airway-fig2-5-full-panel-review")
OUT_ROOT = EXP_ROOT / "runtime" / "stromal_smc_focus_20260707"
CSV_DIR = OUT_ROOT / "csv"
FIG_PDF_DIR = OUT_ROOT / "figures" / "pdf"
FIG_PNG_DIR = OUT_ROOT / "figures" / "png"
LOG_DIR = OUT_ROOT / "logs"
for p in [CSV_DIR, FIG_PDF_DIR, FIG_PNG_DIR, LOG_DIR]:
    p.mkdir(parents=True, exist_ok=True)

SRC_H5AD = Path("/home/h2048/data/py/0508/stromal_branch_rerun_rm_endothelial6_52_20260508/smc/adata_smc_reference_v1_5_branchwise.h5ad")
CORE_H5AD = Path("/home/h2048/data/coredata0524/stromal_smc_tissue_comparison_final_fullgene.h5ad")
MISMATCH_TSV = EXP_ROOT / "runtime" / "coredata_mismatch_details_20260707" / "stromal_smc" / "stromal_smc_mismatch_details.tsv"

TISSUE_ORDER = ["nose", "sinus", "respiratory airway", "lung parenchyma"]
MARKERS = [
    "ACTA2", "TAGLN", "MYH11", "DES",
    "RGS5", "PDGFRB", "NOTCH3", "CSPG4",
    "KCNJ8", "ABCC9", "COL4A1", "COL15A1",
    "SOX10", "PLP1", "S100B",
]
FOCUS_SOURCE_GROUPS = [
    ("nose", "Muscle_smooth_pulmonary"),
    ("sinus", "Muscle_smooth_arterial_systemic"),
    ("nose", "Muscle_perivascular_immune_recruiting"),
    ("sinus", "Muscle_pericyte_systemic"),
    ("lung parenchyma", "Muscle_smooth_pulmonary"),
    ("lung parenchyma", "Muscle_pericyte_pulmonary"),
    ("respiratory airway", "Muscle_smooth_arterial_systemic"),
]
FOCUS_CORE_GROUPS = [
    ("nose", "Peripheral_neuron_like"),
    ("sinus", "Peripheral_neuron_like"),
    ("nose", "Muscle_perivascular_immune_recruiting"),
    ("nose", "Muscle_pericyte_pulmonary"),
    ("sinus", "Muscle_pericyte_systemic"),
    ("lung parenchyma", "Muscle_smooth_pulmonary"),
    ("lung parenchyma", "Muscle_pericyte_pulmonary"),
]
UPPER_AIRWAY_SUSPICIOUS_SOURCE_STATES = [
    "Muscle_smooth_pulmonary",
    "Muscle_smooth_arterial_systemic",
    "Muscle_pericyte_systemic",
    "Muscle_perivascular_immune_recruiting",
]
UPPER_AIRWAY_SUSPICIOUS_TARGET_STATES = [
    "Peripheral_neuron_like",
    "Muscle_pericyte_pulmonary",
    "Muscle_perivascular_immune_recruiting",
    "Muscle_pericyte_systemic",
    "Muscle_smooth_arterial_systemic",
]


def save_figure(fig, stem: str) -> None:
    fig.savefig(FIG_PDF_DIR / f"{stem}.pdf", dpi=160, bbox_inches="tight", facecolor="white")
    fig.savefig(FIG_PNG_DIR / f"{stem}.png", dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def resolve_umap_key(adata) -> str:
    for key in ["X_umap_scanvi_corrected", "X_umap_scanvi", "X_umap", "X_umap_scvi"]:
        if key in adata.obsm:
            return key
    raise KeyError("No usable UMAP key found.")


def gene_vector_from_source_raw(src, mask, gene: str) -> np.ndarray:
    sub = src.raw[mask, gene].X
    arr = sub.toarray().ravel() if hasattr(sub, "toarray") else np.asarray(sub).ravel()
    if np.nanmax(arr) > 30:
        arr = np.log1p(arr)
    return arr


def gene_vector_from_core(core, mask, gene: str) -> np.ndarray:
    sub = core[mask, gene].X
    arr = sub.toarray().ravel() if hasattr(sub, "toarray") else np.asarray(sub).ravel()
    if np.nanmax(arr) > 30:
        arr = np.log1p(arr)
    return arr


def build_count_tables(mismatch: pd.DataFrame) -> None:
    l3 = (
        mismatch.groupby(["source_tissue", "source_l3", "core_l3_compare"], dropna=False)
        .size()
        .rename("n_cells")
        .reset_index()
        .sort_values(["source_tissue", "n_cells"], ascending=[True, False])
    )
    l3.to_csv(CSV_DIR / "stromal_smc_mismatch_counts_by_tissue_source_core_L3.tsv", sep="\t", index=False)

    l2 = (
        mismatch.groupby(["source_tissue", "source_l2", "core_l2_compare"], dropna=False)
        .size()
        .rename("n_cells")
        .reset_index()
        .sort_values(["source_tissue", "n_cells"], ascending=[True, False])
    )
    l2.to_csv(CSV_DIR / "stromal_smc_mismatch_counts_by_tissue_source_core_L2.tsv", sep="\t", index=False)

    suspicious = l3[
        l3["source_tissue"].isin(["nose", "sinus"])
        & l3["source_l3"].isin(UPPER_AIRWAY_SUSPICIOUS_SOURCE_STATES)
    ].copy()
    suspicious.to_csv(CSV_DIR / "stromal_smc_upper_airway_suspicious_routes.tsv", sep="\t", index=False)
    return suspicious


def build_state_count_tables(src, core) -> None:
    src_counts = (
        src.obs.groupby(["tissue", "cell_type_L3"], observed=True)
        .size()
        .rename("n_cells")
        .reset_index()
        .sort_values(["tissue", "n_cells"], ascending=[True, False])
    )
    src_counts.to_csv(CSV_DIR / "stromal_smc_source_state_counts_by_tissue.tsv", sep="\t", index=False)

    core_counts = (
        core.obs.groupby(["tissue", "cell_type_L3"], observed=True)
        .size()
        .rename("n_cells")
        .reset_index()
        .sort_values(["tissue", "n_cells"], ascending=[True, False])
    )
    core_counts.to_csv(CSV_DIR / "stromal_smc_core_state_counts_by_tissue.tsv", sep="\t", index=False)


def build_key_source_mismatch_fraction(src, mismatch: pd.DataFrame) -> pd.DataFrame:
    src_counts = (
        src.obs.assign(
            tissue=src.obs["tissue"].astype(str),
            source_l3=src.obs["cell_type_L3"].astype(str),
        )
        .groupby(["tissue", "source_l3"], observed=True)
        .size()
        .rename("total_cells")
        .reset_index()
        .rename(columns={"tissue": "source_tissue"})
    )
    mismatch_counts = (
        mismatch.groupby(["source_tissue", "source_l3"], dropna=False)
        .size()
        .rename("mismatch_cells")
        .reset_index()
    )
    summary = src_counts.merge(mismatch_counts, on=["source_tissue", "source_l3"], how="left").fillna({"mismatch_cells": 0})
    summary["mismatch_cells"] = summary["mismatch_cells"].astype(int)
    summary["mismatch_fraction_pct"] = np.where(
        summary["total_cells"] > 0,
        summary["mismatch_cells"] / summary["total_cells"] * 100,
        np.nan,
    )
    keep = [
        ("nose", "Muscle_smooth_pulmonary"),
        ("sinus", "Muscle_smooth_arterial_systemic"),
        ("nose", "Muscle_perivascular_immune_recruiting"),
        ("sinus", "Muscle_pericyte_systemic"),
    ]
    keep_df = pd.DataFrame(keep, columns=["source_tissue", "source_l3"])
    out = (
        keep_df.merge(summary, on=["source_tissue", "source_l3"], how="left")
        .sort_values(["source_tissue", "mismatch_fraction_pct"], ascending=[True, False])
        .reset_index(drop=True)
    )
    out.to_csv(CSV_DIR / "stromal_smc_key_source_state_mismatch_fraction.tsv", sep="\t", index=False)
    return out


def build_peripheral_neuron_source_breakdown(mismatch: pd.DataFrame) -> pd.DataFrame:
    out = mismatch[
        mismatch["source_tissue"].isin(["nose", "sinus"])
        & (mismatch["core_l3_compare"] == "Peripheral_neuron_like")
    ].copy()
    out = (
        out.groupby(["source_tissue", "core_l3_compare", "source_l3"], dropna=False)
        .size()
        .rename("n_cells")
        .reset_index()
        .rename(columns={"source_tissue": "target_tissue"})
    )
    totals = out.groupby(["target_tissue", "core_l3_compare"], dropna=False)["n_cells"].transform("sum")
    out["fraction_within_target_pct"] = np.where(totals > 0, out["n_cells"] / totals * 100, np.nan)
    out = out.sort_values(["target_tissue", "n_cells"], ascending=[True, False]).reset_index(drop=True)
    out.to_csv(CSV_DIR / "stromal_smc_peripheral_neuron_like_source_breakdown.tsv", sep="\t", index=False)
    return out


def build_suspicious_route_fraction_table(src, suspicious_routes: pd.DataFrame) -> pd.DataFrame:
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
    out = suspicious_routes.merge(src_counts, on=["source_tissue", "source_l3"], how="left")
    out = out[
        out["core_l3_compare"].isin(UPPER_AIRWAY_SUSPICIOUS_TARGET_STATES)
    ].copy()
    out["route_fraction_within_source_pct"] = np.where(
        out["total_source_cells"] > 0,
        out["n_cells"] / out["total_source_cells"] * 100,
        np.nan,
    )
    out = out.sort_values(["source_tissue", "route_fraction_within_source_pct"], ascending=[True, False]).reset_index(drop=True)
    out.to_csv(CSV_DIR / "stromal_smc_suspicious_route_fraction.tsv", sep="\t", index=False)
    return out


def marker_summary_for_groups_src(src, groups):
    rows = []
    for tissue, state in groups:
        mask = (src.obs["tissue"].astype(str) == tissue) & (src.obs["cell_type_L3"].astype(str) == state)
        n = int(mask.sum())
        if n == 0:
            continue
        for gene in MARKERS:
            vals = gene_vector_from_source_raw(src, mask, gene)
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


def marker_summary_for_groups_core(core, groups):
    rows = []
    for tissue, state in groups:
        mask = (core.obs["tissue"].astype(str) == tissue) & (core.obs["cell_type_L3"].astype(str) == state)
        n = int(mask.sum())
        if n == 0:
            continue
        for gene in MARKERS:
            if gene not in core.var_names:
                continue
            vals = gene_vector_from_core(core, mask, gene)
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


def marker_summary_by_route(src, core, mismatch):
    groups = (
        mismatch.groupby(["source_tissue", "source_l3", "core_l3_compare"], dropna=False)
        .size()
        .rename("n_cells")
        .reset_index()
        .sort_values("n_cells", ascending=False)
    )
    groups = groups[
        groups["source_tissue"].isin(["nose", "sinus", "lung parenchyma", "respiratory airway"])
    ].head(16)
    rows = []
    for _, row in groups.iterrows():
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
        for gene in MARKERS:
            svals = gene_vector_from_source_raw(src, src_mask, gene)
            cvals = gene_vector_from_core(core, core_mask, gene) if gene in core.var_names else np.array([])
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


def plot_gene_umap_strip(adata, dataset_label: str, genes: list[str], getter, stem: str) -> None:
    umap_key = resolve_umap_key(adata)
    coords = adata.obsm[umap_key]
    n_cols = 4
    n_rows = int(np.ceil(len(genes) / n_cols))
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(n_cols * 3.7, n_rows * 3.4))
    axes = np.ravel(axes)
    for i, gene in enumerate(genes):
        ax = axes[i]
        vals = getter(adata, np.ones(adata.n_obs, dtype=bool), gene)
        order = np.argsort(vals)
        ax.scatter(coords[order, 0], coords[order, 1], c=vals[order], cmap="magma", s=4, linewidths=0, alpha=0.85, rasterized=True)
        ax.set_title(gene, fontsize=10, weight="bold")
        ax.set_xticks([])
        ax.set_yticks([])
    for j in range(len(genes), len(axes)):
        axes[j].axis("off")
    fig.suptitle(f"stromal_smc {dataset_label} marker UMAP strip", fontsize=14, weight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    save_figure(fig, stem)


def plot_focus_state_umap(adata, state_col: str, focus_states: list[str], title: str, stem: str) -> None:
    umap_key = resolve_umap_key(adata)
    coords = adata.obsm[umap_key]
    fig, ax = plt.subplots(figsize=(8, 7))
    ax.scatter(coords[:, 0], coords[:, 1], c="#d9d9d9", s=4, alpha=0.35, linewidths=0, rasterized=True)
    colors = sns.color_palette("tab10", n_colors=len(focus_states))
    for color, state in zip(colors, focus_states):
        mask = adata.obs[state_col].astype(str) == state
        ax.scatter(coords[mask, 0], coords[mask, 1], c=[color], s=6, alpha=0.9, linewidths=0, rasterized=True, label=state)
    ax.set_title(title, fontsize=14, weight="bold")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.legend(frameon=False, fontsize=8, markerscale=2, bbox_to_anchor=(1.02, 1), loc="upper left")
    fig.tight_layout()
    save_figure(fig, stem)


def heatmap_from_summary(df: pd.DataFrame, value_col: str, title: str, stem: str) -> None:
    plot_df = df.copy()
    plot_df["group"] = plot_df["tissue"].astype(str) + " | " + plot_df["state"].astype(str)
    pivot = plot_df.pivot(index="group", columns="gene", values=value_col)
    pivot = pivot.loc[:, [g for g in MARKERS if g in pivot.columns]]
    fig_h = max(4.5, 0.45 * pivot.shape[0] + 1.0)
    fig, ax = plt.subplots(figsize=(12.5, fig_h))
    sns.heatmap(pivot, cmap="mako", linewidths=0.2, linecolor="white", ax=ax)
    ax.set_title(title, fontsize=14, weight="bold")
    ax.set_xlabel("")
    ax.set_ylabel("")
    fig.tight_layout()
    save_figure(fig, stem)


def route_heatmap(route_df: pd.DataFrame, metric: str, title: str, stem: str) -> None:
    tmp = route_df.copy()
    tmp["route"] = tmp["source_tissue"].astype(str) + " | " + tmp["source_l3"].astype(str) + " -> " + tmp["core_l3_compare"].astype(str)
    pivot = tmp.pivot(index="route", columns="gene", values=metric)
    pivot = pivot.loc[:, [g for g in MARKERS if g in pivot.columns]]
    fig_h = max(5.0, 0.42 * pivot.shape[0] + 1.2)
    fig, ax = plt.subplots(figsize=(13.5, fig_h))
    sns.heatmap(pivot, cmap="rocket", linewidths=0.2, linecolor="white", ax=ax)
    ax.set_title(title, fontsize=14, weight="bold")
    ax.set_xlabel("")
    ax.set_ylabel("")
    fig.tight_layout()
    save_figure(fig, stem)


def dotplot_from_summary(
    df: pd.DataFrame,
    mean_col: str,
    pct_col: str,
    label_cols: list[str],
    title: str,
    stem: str,
    genes: list[str] | None = None,
) -> None:
    plot_df = df.copy()
    if genes is None:
        genes = [g for g in MARKERS if g in plot_df["gene"].unique()]
    plot_df = plot_df[plot_df["gene"].isin(genes)].copy()
    label_parts = [plot_df[col].astype(str) for col in label_cols]
    plot_df["group"] = label_parts[0]
    for part in label_parts[1:]:
        plot_df["group"] = plot_df["group"] + " | " + part
    group_order = list(dict.fromkeys(plot_df["group"].tolist()))
    gene_order = [g for g in genes if g in plot_df["gene"].unique()]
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
    ax.set_axisbelow(True)
    ax.grid(axis="x", color="#e8e8e8", linewidth=0.5)
    cbar = fig.colorbar(scatter, ax=ax, fraction=0.032, pad=0.03)
    cbar.set_label("mean expr", fontsize=9)
    for pct, label in [(20, "20%"), (50, "50%"), (80, "80%")]:
        ax.scatter([], [], s=pct * size_scale, c="#4a6d7c", alpha=0.8, label=label)
    ax.legend(title="pct expr > 0", frameon=False, fontsize=8, title_fontsize=8, bbox_to_anchor=(1.01, 1), loc="upper left")
    fig.tight_layout()
    save_figure(fig, stem)


def plot_suspicious_route_fraction_bars(route_frac: pd.DataFrame, stem: str) -> None:
    plot_df = route_frac.copy()
    plot_df["route"] = plot_df["source_l3"].astype(str) + " -> " + plot_df["core_l3_compare"].astype(str)
    plot_df["route"] = plot_df["route"].str.replace("Muscle_", "", regex=False)
    plot_df["route"] = plot_df["route"].str.replace("Peripheral_", "Peripheral ", regex=False)
    plot_df["route_label"] = plot_df["source_tissue"].astype(str) + " | " + plot_df["route"].astype(str)
    plot_df = plot_df.sort_values("route_fraction_within_source_pct", ascending=True)
    fig_h = max(4.8, 0.45 * len(plot_df) + 1.0)
    fig, ax = plt.subplots(figsize=(12.8, fig_h))
    palette = {"nose": "#2f6c8f", "sinus": "#b85c38"}
    bar_colors = plot_df["source_tissue"].map(palette).fillna("#7f7f7f")
    ax.barh(plot_df["route_label"], plot_df["route_fraction_within_source_pct"], color=bar_colors)
    for y, (_, row) in enumerate(plot_df.iterrows()):
        ax.text(
            row["route_fraction_within_source_pct"] + 1.0,
            y,
            f"{int(row['n_cells'])}/{int(row['total_source_cells'])}",
            va="center",
            fontsize=8,
            color="#333333",
        )
    ax.set_title("stromal_smc upper-airway suspicious route fraction within source state", fontsize=14, weight="bold")
    ax.set_xlabel("route fraction within source state (%)")
    ax.set_ylabel("")
    ax.set_xlim(0, max(100, plot_df["route_fraction_within_source_pct"].max() * 1.18))
    fig.tight_layout()
    save_figure(fig, stem)


def plot_judgment_score_heatmap(judge: pd.DataFrame, stem: str) -> None:
    plot_df = judge.copy()
    plot_df["group"] = plot_df["dataset"].astype(str) + " | " + plot_df["tissue"].astype(str) + " | " + plot_df["state"].astype(str)
    cols = ["smooth_score", "pericyte_score", "neural_score"]
    pivot = plot_df.set_index("group")[cols]
    fig_h = max(4.2, 0.43 * pivot.shape[0] + 1.0)
    fig, ax = plt.subplots(figsize=(8.0, fig_h))
    sns.heatmap(pivot, cmap="crest", linewidths=0.25, linecolor="white", annot=True, fmt=".2f", ax=ax)
    ax.set_title("stromal_smc focus groups judgment score heatmap", fontsize=14, weight="bold")
    ax.set_xlabel("")
    ax.set_ylabel("")
    fig.tight_layout()
    save_figure(fig, stem)


def build_contact_sheet(stems: list[str], stem: str) -> None:
    existing = [FIG_PNG_DIR / f"{item}.png" for item in stems if (FIG_PNG_DIR / f"{item}.png").exists()]
    if not existing:
        return
    n_cols = 2
    n_rows = int(np.ceil(len(existing) / n_cols))
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(16, max(7.0, 5.4 * n_rows)))
    axes = np.ravel(axes)
    for ax, img_path in zip(axes, existing):
        img = mpimg.imread(img_path)
        ax.imshow(img)
        ax.set_title(img_path.stem, fontsize=10, weight="bold")
        ax.axis("off")
    for ax in axes[len(existing):]:
        ax.axis("off")
    fig.suptitle("stromal_smc focus contact sheet", fontsize=16, weight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.985])
    save_figure(fig, stem)


def judgment_table(src_summary: pd.DataFrame, core_summary: pd.DataFrame) -> pd.DataFrame:
    interest = pd.concat([src_summary, core_summary], ignore_index=True)
    wide = interest.pivot_table(index=["dataset", "tissue", "state", "n_cells"], columns="gene", values="mean_expr").reset_index()
    for g in ["SOX10", "PLP1", "S100B", "ACTA2", "MYH11", "TAGLN", "RGS5", "PDGFRB", "NOTCH3"]:
        if g not in wide.columns:
            wide[g] = np.nan
    wide["smooth_score"] = wide[["ACTA2", "MYH11", "TAGLN"]].mean(axis=1)
    wide["pericyte_score"] = wide[["RGS5", "PDGFRB", "NOTCH3"]].mean(axis=1)
    wide["neural_score"] = wide[["SOX10", "PLP1", "S100B"]].mean(axis=1)
    wide["judgment_hint"] = np.where(
        wide["neural_score"] < 0.1,
        "not_neural_like_by_marker",
        "neural_marker_present",
    )
    return wide


def build_focus_state_judgment_summary(judge: pd.DataFrame) -> pd.DataFrame:
    cols = [
        "dataset", "tissue", "state", "n_cells",
        "smooth_score", "pericyte_score", "neural_score", "judgment_hint",
        "ACTA2", "MYH11", "TAGLN", "RGS5", "PDGFRB", "NOTCH3", "SOX10", "PLP1", "S100B",
    ]
    out = judge.loc[:, cols].copy()
    out = out.sort_values(["dataset", "tissue", "state"]).reset_index(drop=True)
    out.to_csv(CSV_DIR / "stromal_smc_focus_state_judgment_summary.tsv", sep="\t", index=False)
    return out


def main() -> None:
    mismatch = pd.read_csv(MISMATCH_TSV, sep="\t", index_col=0)
    src = sc.read_h5ad(SRC_H5AD)
    core = sc.read_h5ad(CORE_H5AD)

    suspicious_routes = build_count_tables(mismatch)
    build_state_count_tables(src, core)
    key_source_fraction = build_key_source_mismatch_fraction(src, mismatch)
    peripheral_neuron_breakdown = build_peripheral_neuron_source_breakdown(mismatch)
    suspicious_route_fraction = build_suspicious_route_fraction_table(src, suspicious_routes)

    src_summary = marker_summary_for_groups_src(src, FOCUS_SOURCE_GROUPS)
    core_summary = marker_summary_for_groups_core(core, FOCUS_CORE_GROUPS)
    src_summary.to_csv(CSV_DIR / "stromal_smc_source_focus_marker_summary.tsv", sep="\t", index=False)
    core_summary.to_csv(CSV_DIR / "stromal_smc_core_focus_marker_summary.tsv", sep="\t", index=False)

    route_summary = marker_summary_by_route(src, core, mismatch)
    route_summary.to_csv(CSV_DIR / "stromal_smc_marker_summary_by_mismatch_route.tsv", sep="\t", index=False)

    judge = judgment_table(src_summary, core_summary)
    judge.to_csv(CSV_DIR / "stromal_smc_focus_judgment_table.tsv", sep="\t", index=False)
    build_focus_state_judgment_summary(judge)

    plot_gene_umap_strip(src, "source(raw)", MARKERS, gene_vector_from_source_raw, "stromal_smc_source_marker_umap_strip")
    plot_gene_umap_strip(core, "coredata", MARKERS, gene_vector_from_core, "stromal_smc_core_marker_umap_strip")
    plot_focus_state_umap(
        src,
        "cell_type_L3",
        ["Muscle_smooth_pulmonary", "Muscle_smooth_arterial_systemic", "Muscle_perivascular_immune_recruiting", "Muscle_pericyte_systemic"],
        "stromal_smc source focused source states",
        "stromal_smc_source_focus_state_umap",
    )
    plot_focus_state_umap(
        core,
        "cell_type_L3",
        ["Peripheral_neuron_like", "Muscle_perivascular_immune_recruiting", "Muscle_pericyte_pulmonary", "Muscle_smooth_pulmonary"],
        "stromal_smc core focused target states",
        "stromal_smc_core_focus_state_umap",
    )
    heatmap_from_summary(
        src_summary,
        "mean_expr",
        "stromal_smc source focus groups marker heatmap",
        "stromal_smc_source_focus_marker_heatmap",
    )
    heatmap_from_summary(
        core_summary,
        "mean_expr",
        "stromal_smc core focus groups marker heatmap",
        "stromal_smc_core_focus_marker_heatmap",
    )
    dotplot_from_summary(
        src_summary,
        "mean_expr",
        "pct_expr_gt0",
        ["tissue", "state"],
        "stromal_smc source focus groups marker dotplot",
        "stromal_smc_source_focus_marker_dotplot",
    )
    dotplot_from_summary(
        core_summary,
        "mean_expr",
        "pct_expr_gt0",
        ["tissue", "state"],
        "stromal_smc core focus groups marker dotplot",
        "stromal_smc_core_focus_marker_dotplot",
    )
    route_heatmap(
        route_summary,
        "source_mean_expr",
        "stromal_smc mismatch routes: source marker means",
        "stromal_smc_route_source_marker_heatmap",
    )
    route_heatmap(
        route_summary,
        "core_mean_expr",
        "stromal_smc mismatch routes: core marker means",
        "stromal_smc_route_core_marker_heatmap",
    )
    dotplot_from_summary(
        route_summary,
        "source_mean_expr",
        "source_pct_expr_gt0",
        ["source_tissue", "source_l3", "core_l3_compare"],
        "stromal_smc mismatch routes: source marker dotplot",
        "stromal_smc_route_source_marker_dotplot",
    )
    dotplot_from_summary(
        route_summary,
        "core_mean_expr",
        "core_pct_expr_gt0",
        ["source_tissue", "source_l3", "core_l3_compare"],
        "stromal_smc mismatch routes: core marker dotplot",
        "stromal_smc_route_core_marker_dotplot",
    )
    plot_suspicious_route_fraction_bars(
        suspicious_route_fraction,
        "stromal_smc_upper_airway_suspicious_route_bars",
    )
    plot_judgment_score_heatmap(
        judge,
        "stromal_smc_focus_judgment_score_heatmap",
    )
    build_contact_sheet(
        [
            "stromal_smc_source_marker_umap_strip",
            "stromal_smc_core_marker_umap_strip",
            "stromal_smc_source_focus_state_umap",
            "stromal_smc_core_focus_state_umap",
            "stromal_smc_source_focus_marker_heatmap",
            "stromal_smc_core_focus_marker_heatmap",
            "stromal_smc_source_focus_marker_dotplot",
            "stromal_smc_core_focus_marker_dotplot",
            "stromal_smc_route_source_marker_heatmap",
            "stromal_smc_route_core_marker_heatmap",
            "stromal_smc_route_source_marker_dotplot",
            "stromal_smc_route_core_marker_dotplot",
            "stromal_smc_upper_airway_suspicious_route_bars",
            "stromal_smc_focus_judgment_score_heatmap",
        ],
        "stromal_smc_focus_contact_sheet",
    )

    note = textwrap.dedent(
        """\
        stromal_smc_focus_20260707

        Key reading hints:
        - source focus groups emphasize upper-airway suspicious source labels and lung references.
        - core focus groups emphasize the questionable Peripheral_neuron_like sink plus nearby mural states.
        - route-level heatmaps follow mismatch routes rather than whole-state averages.
        - marker dotplots add pct-expressing information on top of mean expression.
        - suspicious route bars quantify how much of each upper-airway source state is being redirected.
        - judgment score heatmap and contact sheet are the fastest entry points for manual review.
        """
    )
    (OUT_ROOT / "README.txt").write_text(note, encoding="utf-8")


if __name__ == "__main__":
    main()
