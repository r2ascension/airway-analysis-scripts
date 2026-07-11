#!/usr/bin/env python3
"""Lane 5: Pseudobulk DEG volcano exact carrier generator.
Performs pseudobulk aggregation + DESeq2-like DEG + annotated volcano.

Usage:
    python generate_pseudobulk_deg_volcano_20260628.py --lineage stromal
    python generate_pseudobulk_deg_volcano_20260628.py --lineage myeloid
"""

import argparse
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import mannwhitneyu, false_discovery_control

# ---------------------------------------------------------------------------
# Lineage registry
# ---------------------------------------------------------------------------
LINEAGE_REGISTRY = {
    "stromal": {
        "h5ad": "/home/h2048/data/py/0508/stromal_input_rm_endothelial6_52_20260508/adata_stromal_subclustered_rm_endothelial6_52_20260508.h5ad",
        "figure": "Fig3",
        "panel": "F",
        "output_name": "Fig3F_stromal_deg_volcano",
        "contrast": None,  # auto-detect from tissue/status
    },
    "myeloid": {
        "h5ad": "/home/h2048/data/py/0416/adata_myeloid_L3refined_tissueaware_patched_v1.h5ad",
        "figure": "Fig4",
        "panel": "F",
        "output_name": "Fig4F_myeloid_deg_volcano_program_support",
        "contrast": None,
    },
}

RESULT_ROOT = Path("/home/h2048/docs/experiments/airway_exact_panel_lane_batches_20260628")
LANE_DIR = RESULT_ROOT / "lanes" / "lane05_pseudobulk_deg_volcano"


def pseudobulk_aggregate(adata, group_col, sample_col):
    """Aggregate to pseudobulk: per sample x per group, sum raw counts or mean log-norm."""
    if adata.raw is not None:
        X = adata.raw.X
    else:
        X = adata.X

    # Sparse-safe aggregation
    obs = adata.obs[[sample_col, group_col]].copy()
    obs["_idx"] = range(obs.shape[0])

    pb_data = {}
    for (sample, group), idxs in obs.groupby([sample_col, group_col], observed=True).groups.items():
        idx_list = list(idxs)
        if hasattr(X, "tocsr"):
            row = X[idx_list].mean(axis=0)
        else:
            row = np.array(X[idx_list].mean(axis=0)).flatten()
        pb_data[(sample, group)] = row

    pb_index = pd.MultiIndex.from_tuples(pb_data.keys(), names=[sample_col, group_col])
    pb_matrix = np.vstack(list(pb_data.values()))
    print(f"  Pseudobulk matrix: {pb_matrix.shape}")
    return pb_matrix, pb_index, adata.var_names


def run_degs(pb_matrix, pb_index, var_names, group_col, sample_col):
    """Per-group Mann-Whitney U across the contrast axis (tissue or status).
    Returns DataFrame with log2FC, p-value, padj per gene per group.
    """
    contrast_levels = sorted(pb_index.get_level_values(group_col).unique())
    if len(contrast_levels) < 2:
        print(f"  WARNING: Only {len(contrast_levels)} group levels, cannot run DEG.")
        return None

    ref = contrast_levels[0]
    all_results = {}

    for target in contrast_levels[1:]:
        print(f"  DEG: {target} vs {ref}")
        ref_mask = pb_index.get_level_values(group_col) == ref
        tgt_mask = pb_index.get_level_values(group_col) == target

        ref_data = pb_matrix[ref_mask]
        tgt_data = pb_matrix[tgt_mask]

        if ref_data.shape[0] < 3 or tgt_data.shape[0] < 3:
            print(f"  WARNING: Too few samples ({ref_data.shape[0]} vs {tgt_data.shape[0]}), skipping.")
            continue

        pvals = []
        log2fcs = []
        for j in range(ref_data.shape[1]):
            a = ref_data[:, j]
            b = tgt_data[:, j]
            mean_a = np.mean(a) + 0.01
            mean_b = np.mean(b) + 0.01
            log2fc = np.log2(mean_b / mean_a)
            try:
                _, p = mannwhitneyu(a, b, alternative="two-sided")
            except ValueError:
                p = 1.0
            pvals.append(p)
            log2fcs.append(log2fc)

        padj = false_discovery_control(np.array(pvals))
        df = pd.DataFrame({
            "gene": var_names,
            "log2FC": log2fcs,
            "p_value": pvals,
            "padj": padj,
            "contrast": f"{target}_vs_{ref}",
        })
        all_results[target] = df

    return all_results


def draw_volcano(deg_results, lineage_cfg, output_dir):
    """Render annotated volcano plot for each contrast."""
    for target, df in deg_results.items():
        fig, ax = plt.subplots(figsize=(10, 8))

        sig = df["padj"] < 0.05
        fc = np.abs(df["log2FC"]) > 1.0

        ax.scatter(df.loc[~sig & ~fc, "log2FC"], -np.log10(df.loc[~sig & ~fc, "p_value"]),
                   c="grey", alpha=0.3, s=5, label="NS")
        ax.scatter(df.loc[sig & ~fc, "log2FC"], -np.log10(df.loc[sig & ~fc, "p_value"]),
                   c="blue", alpha=0.4, s=8, label="p<0.05")
        ax.scatter(df.loc[~sig & fc, "log2FC"], -np.log10(df.loc[~sig & fc, "p_value"]),
                   c="green", alpha=0.4, s=8, label="|log2FC|>1")
        ax.scatter(df.loc[sig & fc, "log2FC"], -np.log10(df.loc[sig & fc, "p_value"]),
                   c="red", alpha=0.6, s=12, label="p<0.05 & |log2FC|>1")

        # Annotate top DEGs
        top = df[sig & fc].nlargest(15, "log2FC")
        bottom = df[sig & fc].nsmallest(10, "log2FC")
        for _, row in pd.concat([top, bottom]).iterrows():
            ax.annotate(row["gene"], (row["log2FC"], -np.log10(row["p_value"])),
                        fontsize=6, alpha=0.8,
                        arrowprops=dict(arrowstyle="-", color="grey", alpha=0.5))

        ax.axhline(-np.log10(0.05), color="grey", linestyle="--", alpha=0.5)
        ax.axvline(1.0, color="grey", linestyle="--", alpha=0.5)
        ax.axvline(-1.0, color="grey", linestyle="--", alpha=0.5)

        ax.set_xlabel("log2 Fold Change", fontsize=11)
        ax.set_ylabel("-log10(p-value)", fontsize=11)
        ax.set_title(f"{lineage_cfg['figure']}{lineage_cfg['panel']}  {target} volcano", fontsize=12, fontweight="bold")
        ax.legend(fontsize=8, loc="upper right")

        pdf_path = output_dir / f"{lineage_cfg['output_name']}_{target}.pdf"
        fig.savefig(pdf_path, bbox_inches="tight", dpi=150)
        png_path = output_dir / f"{lineage_cfg['output_name']}_{target}.png"
        fig.savefig(png_path, bbox_inches="tight", dpi=150)
        plt.close(fig)
        print(f"  EXPORTED: {pdf_path}")


def main():
    parser = argparse.ArgumentParser(description="Generate pseudobulk DEG volcano exact carrier")
    parser.add_argument("--lineage", required=True, choices=list(LINEAGE_REGISTRY),
                        help="Lineage key (stromal/myeloid)")
    args = parser.parse_args()

    cfg = LINEAGE_REGISTRY[args.lineage]
    print(f"=== Lane 5 Pseudobulk DEG Volcano: {cfg['figure']}{cfg['panel']} ({args.lineage}) ===")

    print(f"  Loading {cfg['h5ad']} ...")
    adata = sc.read_h5ad(cfg["h5ad"])
    print(f"  Shape: {adata.shape}")

    # Probe obs columns
    obs_cols = list(adata.obs.columns)

    def _resolve(pref, fbs):
        for c in [pref] + list(fbs):
            if c in obs_cols:
                return c
        for c in obs_cols:
            if pref.lower() in c.lower():
                return c
        return None

    group_col = _resolve("tissue", ["Group", "status", "Location", "disease_group"])
    sample_col = _resolve("sample_id", ["Sample", "sample", "donor_id", "sampleID"])
    l3_col = _resolve("ann_level_3", ["CellType", "cellType", "leiden_3"])

    print(f"  group_col={group_col}  sample_col={sample_col}  l3_col={l3_col}")

    if l3_col is None:
        print("  ERROR: Cannot identify cell-state column. Cannot proceed with branch-level DEG.")
        sys.exit(1)

    output_dir = LANE_DIR / "figures" / "pdf"
    output_dir.mkdir(parents=True, exist_ok=True)
    png_dir = LANE_DIR / "figures" / "png"
    png_dir.mkdir(parents=True, exist_ok=True)

    pb_matrix, pb_index, var_names = pseudobulk_aggregate(adata, l3_col, sample_col)
    deg_results = run_degs(pb_matrix, pb_index, var_names, group_col, sample_col)

    if deg_results:
        draw_volcano(deg_results, cfg, output_dir)
    else:
        print("  BLOCKED: DEG computation produced no results.")

    print("Done.")


if __name__ == "__main__":
    main()
