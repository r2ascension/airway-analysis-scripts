#!/usr/bin/env python3
"""Common helpers for non-stromal L2 review reruns."""

from __future__ import annotations

import json
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc


EXP_ROOT = Path(
    "/home/h2048/docs/experiments/EXP-20260708-airway-nonstromal-l2-rerun-after-review"
)
TABLE_DIR = EXP_ROOT / "tables"
OVERRIDE_TABLE = TABLE_DIR / "review_override_cells_20260708.tsv"
RESOLVED_INPUTS = TABLE_DIR / "resolved_training_inputs_20260708.tsv"
MATCH_AUDIT = TABLE_DIR / "review_override_match_audit.tsv"


def ensure_output_dirs(root: Path) -> dict[str, Path]:
    dirs = {
        "root": root,
        "tables": root / "tables",
        "logs": root / "logs",
        "fig_pdf": root / "figures" / "pdf",
        "fig_png": root / "figures" / "png",
    }
    for path in dirs.values():
        path.mkdir(parents=True, exist_ok=True)
    return dirs


def load_lineage_override_table(lineage: str) -> pd.DataFrame:
    df = pd.read_csv(OVERRIDE_TABLE, sep="\t")
    df = df[df["lineage"] == lineage].copy()
    df["cell_id"] = df["cell_id"].astype(str)
    return df


def load_resolved_input(lineage: str) -> Path:
    df = pd.read_csv(RESOLVED_INPUTS, sep="\t")
    row = df.loc[df["lineage"] == lineage]
    if row.empty:
        raise KeyError(f"Missing resolved input for {lineage}")
    return Path(row.iloc[0]["used_input_path"])


def assert_match_audit_clean(lineage: str) -> None:
    df = pd.read_csv(MATCH_AUDIT, sep="\t")
    row = df.loc[df["lineage"] == lineage]
    if row.empty:
        raise KeyError(f"Missing match audit for {lineage}")
    if bool(row.iloc[0]["block_rerun"]):
        raise RuntimeError(f"Override audit blocks rerun for {lineage}")


def save_umap(adata: ad.AnnData, basis: str, color: str, title: str, pdf_path: Path, png_path: Path) -> None:
    fig, ax = plt.subplots(figsize=(8, 7))
    sc.pl.embedding(
        adata,
        basis=basis,
        color=color,
        title=title,
        show=False,
        ax=ax,
        legend_loc="right margin",
        legend_fontsize=7,
    )
    fig.savefig(pdf_path, bbox_inches="tight")
    fig.savefig(png_path, bbox_inches="tight", dpi=300)
    plt.close(fig)


def render_review_qc(
    *,
    lineage: str,
    final_h5ad: Path,
    output_dir: Path,
    scanvi_latent_key: str,
    reviewed_l2_col: str,
    reviewed_l3_col: str,
    pred_l2_col: str,
    pred_prob_col: str,
    override_flag_col: str,
    pre_l2_col: str,
    pre_l3_col: str,
    base_script_path: str,
    base_input_h5ad: str,
    base_output_reference: str,
) -> None:
    dirs = ensure_output_dirs(output_dir)
    adata = sc.read_h5ad(final_h5ad)
    adata.obs[reviewed_l2_col] = pd.Categorical(adata.obs[reviewed_l2_col].astype(str))
    adata.obs[reviewed_l3_col] = pd.Categorical(adata.obs[reviewed_l3_col].astype(str))
    adata.obs[override_flag_col] = pd.Categorical(adata.obs[override_flag_col].astype(str))
    adata.obs[pred_l2_col] = pd.Categorical(adata.obs[pred_l2_col].astype(str))

    neighbors_key = "neighbors_scanvi_review_20260708"
    umap_key = "X_umap_review_20260708"
    leiden_key = "leiden_r1_0_review_20260708"
    sc.pp.neighbors(adata, use_rep=scanvi_latent_key, n_neighbors=30, key_added=neighbors_key)
    sc.tl.umap(adata, neighbors_key=neighbors_key, random_state=42)
    adata.obsm[umap_key] = np.asarray(adata.obsm["X_umap"]).copy()
    sc.tl.leiden(
        adata,
        neighbors_key=neighbors_key,
        resolution=1.0,
        key_added=leiden_key,
        random_state=42,
        flavor="igraph",
        directed=False,
        n_iterations=2,
    )

    adata.obs["scanvi_pred_L2_reviewed"] = pd.Categorical(adata.obs[pred_l2_col].astype(str))
    adata.obs["scanvi_pred_prob_L2_reviewed"] = adata.obs[pred_prob_col].astype(float).values
    adata.uns["rerun_context_20260708"] = {
        "lineage": lineage,
        "base_script_path": base_script_path,
        "base_input_h5ad": base_input_h5ad,
        "base_output_reference": base_output_reference,
        "labels_key_used": reviewed_l2_col,
        "supervision_level": "L2",
        "review_override_table_path": str(OVERRIDE_TABLE),
    }
    adata.uns["base_script_path"] = base_script_path
    adata.uns["base_input_h5ad"] = base_input_h5ad
    adata.uns["base_output_reference"] = base_output_reference
    adata.uns["labels_key_used"] = reviewed_l2_col
    adata.uns["supervision_level"] = "L2"
    adata.uns["review_override_table_path"] = str(OVERRIDE_TABLE)
    adata.write_h5ad(final_h5ad, compression="gzip")

    basis_name = "umap_review_20260708"
    fig_prefix = f"{lineage}_l2_review_rerun_20260708"
    save_umap(
        adata,
        basis=basis_name,
        color=reviewed_l2_col,
        title=f"{lineage} reviewed L2",
        pdf_path=dirs["fig_pdf"] / f"{fig_prefix}_reviewed_l2.pdf",
        png_path=dirs["fig_png"] / f"{fig_prefix}_reviewed_l2.png",
    )
    save_umap(
        adata,
        basis=basis_name,
        color="scanvi_pred_L2_reviewed",
        title=f"{lineage} predicted L2",
        pdf_path=dirs["fig_pdf"] / f"{fig_prefix}_predicted_l2.pdf",
        png_path=dirs["fig_png"] / f"{fig_prefix}_predicted_l2.png",
    )
    save_umap(
        adata,
        basis=basis_name,
        color="tissue",
        title=f"{lineage} tissue",
        pdf_path=dirs["fig_pdf"] / f"{fig_prefix}_tissue.pdf",
        png_path=dirs["fig_png"] / f"{fig_prefix}_tissue.png",
    )
    save_umap(
        adata,
        basis=basis_name,
        color="sample",
        title=f"{lineage} sample",
        pdf_path=dirs["fig_pdf"] / f"{fig_prefix}_sample.pdf",
        png_path=dirs["fig_png"] / f"{fig_prefix}_sample.png",
    )
    save_umap(
        adata,
        basis=basis_name,
        color=leiden_key,
        title=f"{lineage} leiden r1.0",
        pdf_path=dirs["fig_pdf"] / f"{fig_prefix}_leiden_r1_0.pdf",
        png_path=dirs["fig_png"] / f"{fig_prefix}_leiden_r1_0.png",
    )

    override_mask = adata.obs[override_flag_col].astype(str) == "override_20260708"
    override_meta = load_lineage_override_table(lineage).set_index("cell_id")
    override_summary = adata.obs.loc[override_mask, [reviewed_l2_col, "scanvi_pred_L2_reviewed", pre_l2_col, pre_l3_col, leiden_key, "tissue"]].copy()
    override_summary["cell_id"] = override_summary.index.astype(str)
    override_summary = override_summary.join(
        override_meta[["review_override_cluster_20260708", "reviewed_l3_hard_20260708", "reviewed_l3_hat_20260708"]],
        on="cell_id",
        how="left",
    )
    override_summary["concordant"] = override_summary[reviewed_l2_col].astype(str) == override_summary["scanvi_pred_L2_reviewed"].astype(str)
    override_summary.to_csv(dirs["tables"] / "review_override_cells_prediction_concordance.tsv", sep="\t", index=False)

    crosstab_reviewed = pd.crosstab(adata.obs[leiden_key].astype(str), adata.obs[reviewed_l2_col].astype(str))
    crosstab_reviewed.to_csv(dirs["tables"] / "leiden_r1_0_by_reviewed_L2.tsv", sep="\t")
    crosstab_tissue = pd.crosstab(adata.obs[leiden_key].astype(str), adata.obs["tissue"].astype(str))
    crosstab_tissue.to_csv(dirs["tables"] / "leiden_r1_0_by_tissue.tsv", sep="\t")
    organ_present = "organ" in adata.obs.columns
    if organ_present:
        crosstab_organ = pd.crosstab(adata.obs[leiden_key].astype(str), adata.obs["organ"].astype(str))
        crosstab_organ.to_csv(dirs["tables"] / "leiden_r1_0_by_organ.tsv", sep="\t")
    else:
        pd.DataFrame(columns=["leiden", "organ"]).to_csv(dirs["tables"] / "leiden_r1_0_by_organ.tsv", sep="\t", index=False)

    run_summary_path = output_dir / "run_summary.json"
    if run_summary_path.exists():
        with open(run_summary_path, "r", encoding="utf-8") as handle:
            payload = json.load(handle)
    else:
        payload = {}
    payload.update(
        {
            "lineage": lineage,
            "labels_key_used": reviewed_l2_col,
            "supervision_level": "L2",
            "review_override_table_path": str(OVERRIDE_TABLE),
            "review_override_matched_cells": int(override_mask.sum()),
            "scanvi_latent_key": scanvi_latent_key,
            "review_umap_key": umap_key,
            "review_leiden_key": leiden_key,
            "organ_present": organ_present,
        }
    )
    with open(run_summary_path, "w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, ensure_ascii=False)

    lines = [
        f"# {lineage} L2 review rerun status",
        "",
        "- 状态: completed",
        "- lineage: " + lineage,
        "- final_h5ad: " + str(final_h5ad),
        "- base_script_path: " + base_script_path,
        "- base_input_h5ad: " + base_input_h5ad,
        "- base_output_reference: " + base_output_reference,
        "- labels_key_used: " + reviewed_l2_col,
        "- supervision_level: L2",
        "- review_override_table_path: " + str(OVERRIDE_TABLE),
        "- override_cells: " + str(int(override_mask.sum())),
        "- organ_present: " + str(organ_present),
        "- note: 该对象是 L2-review rerun，不等同于 0416/0508 历史对象。",
    ]
    (output_dir / "status_zh.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
