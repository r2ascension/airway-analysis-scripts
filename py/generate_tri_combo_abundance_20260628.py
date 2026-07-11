#!/usr/bin/env python3
"""Lane 2: Unified tri-combo abundance exact carrier generator.
Produces composition bar + Ro/e heatmap + sample-level boxplot as one PDF panel.

Usage:
    python generate_tri_combo_abundance_20260628.py --lineage epithelial
    python generate_tri_combo_abundance_20260628.py --lineage stromal
    python generate_tri_combo_abundance_20260628.py --lineage myeloid
    python generate_tri_combo_abundance_20260628.py --lineage tnk
    python generate_tri_combo_abundance_20260628.py --lineage bcell
"""

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import kruskal
from matplotlib.backends.backend_pdf import PdfPages

# ---------------------------------------------------------------------------
# Lineage registry
# ---------------------------------------------------------------------------
LINEAGE_REGISTRY = {
    "epithelial": {
        "h5ad": "/home/h2048/data/py/0508/epithelial_scanvi_rm_leiden14_17_20260508/epithelial_scanvi_rm_leiden14_17_SELF_for_R.h5ad",
        "figure": "Fig2",
        "panel": "B",
        "output_name": "Fig2B_epithelial_abundance_roe_boxplot_combo",
        "l3_col": "ann_level_3",
        "tissue_col": "tissue",
        "sample_col": "sample_id",
    },
    "stromal": {
        "h5ad": "/home/h2048/data/py/0508/stromal_input_rm_endothelial6_52_20260508/adata_stromal_subclustered_rm_endothelial6_52_20260508.h5ad",
        "figure": "Fig3",
        "panel": "B",
        "output_name": "Fig3B_stromal_abundance_roe_boxplot_combo",
        "l3_col": "ann_level_3",
        "tissue_col": "tissue",
        "sample_col": "sample_id",
    },
    "myeloid": {
        "h5ad": "/home/h2048/data/py/0416/adata_myeloid_L3refined_tissueaware_patched_v1.h5ad",
        "figure": "Fig4",
        "panel": "B",
        "output_name": "Fig4B_myeloid_abundance_roe_boxplot_combo",
        "l3_col": "ann_level_3",
        "tissue_col": "tissue",
        "sample_col": "sample_id",
    },
    "tnk": {
        "h5ad": "/home/h2048/data/py/0508/tnk_scvi_scanvi_refined_rerun_rm_choir23_28_31_41_ofa41_66_20260508/adata_tnk_scanvi_refined_rerun_rm_choir23_28_31_41_ofa41_66_20260508.h5ad",
        "figure": "Fig5",
        "panel": "B",
        "output_name": "Fig5B_tnk_abundance_roe_boxplot_combo",
        "l3_col": "ann_level_3",
        "tissue_col": "tissue",
        "sample_col": "sample_id",
    },
    "bcell": {
        "h5ad": "/home/h2048/data/py/0508/bcell_scvi_scanvi_ref_c22_c13_c25_c14drop_20260508/bcell_reference_c22_c13_c25_c14drop_scanvi_L3_ref_20260508.h5ad",
        "figure": "Fig5",
        "panel": "C",
        "output_name": "Fig5C_bplasma_abundance_roe_boxplot_combo",
        "l3_col": "ann_level_3",
        "tissue_col": "tissue",
        "sample_col": "sample_id",
    },
}

RESULT_ROOT = Path("/home/h2048/docs/experiments/airway_exact_panel_lane_batches_20260628")
LANE_DIR = RESULT_ROOT / "lanes" / "lane02_tri_combo_abundance"


def load_and_validate(h5ad_path, l3_col, tissue_col, sample_col):
    """Load h5ad and verify required obs columns exist."""
    print(f"  Loading {h5ad_path} ...")
    adata = sc.read_h5ad(h5ad_path)
    print(f"  Shape: {adata.shape}")

    # Probe obs columns to find best matches
    obs_cols = list(adata.obs.columns)

    def _resolve(col_name, fallbacks=None):
        if col_name in obs_cols:
            return col_name
        for fb in (fallbacks or []):
            if fb in obs_cols:
                print(f"  [probe] Using {fb!r} for {col_name!r}")
                return fb
        # fuzzy search
        for c in obs_cols:
            if col_name.lower() in c.lower():
                print(f"  [probe] Using {c!r} for {col_name!r}")
                return c
        raise KeyError(f"Cannot resolve {col_name!r} in .obs columns: {obs_cols[:20]}...")

    l3 = _resolve(l3_col, ["ann_level_2", "CellType", "cellType", "leiden_3"])
    tissue = _resolve(tissue_col, ["Location", "Group", "status"])
    sample = _resolve(sample_col, ["Sample", "sample", "donor_id"])

    return adata, l3, tissue, sample


def compute_composition(adata, l3_col, tissue_col):
    """Per-tissue L3 composition as fraction."""
    comp = (
        adata.obs.groupby([tissue_col, l3_col], observed=True)
        .size()
        .unstack(fill_value=0)
    )
    comp_frac = comp.div(comp.sum(axis=1), axis=0)
    return comp_frac


def compute_roe(adata, l3_col, tissue_col):
    """Ro/e sign-map: observed / expected per tissue-L3 combination."""
    comp = adata.obs.groupby([tissue_col, l3_col], observed=True).size().unstack(fill_value=0)
    global_props = comp.sum(axis=0) / comp.sum().sum()
    tissue_totals = comp.sum(axis=1)
    expected = np.outer(tissue_totals, global_props)
    roe = np.log2((comp.values + 0.1) / (expected + 0.1))
    roe_df = pd.DataFrame(roe, index=comp.index, columns=comp.columns)
    return roe_df


def compute_sample_level_fractions(adata, l3_col, sample_col):
    """Per-sample L3 fraction."""
    sample_comp = (
        adata.obs.groupby([sample_col, l3_col], observed=True)
        .size()
        .unstack(fill_value=0)
    )
    sample_frac = sample_comp.div(sample_comp.sum(axis=1), axis=0)
    return sample_frac


def compute_sample_stat(sample_frac, tissue_col, adata):
    """Kruskal-Wallis per L3 across tissues; pick top N significant."""
    sample_to_tissue = adata.obs.groupby("sample_id")[tissue_col].first()
    aligned = sample_frac.join(sample_to_tissue)
    results = []
    for l3 in sample_frac.columns:
        groups = [g.dropna().values for _, g in aligned.groupby(tissue_col)[l3]]
        if len(groups) >= 2 and all(len(g) >= 3 for g in groups):
            h, p = kruskal(*groups)
        else:
            h, p = np.nan, 1.0
        results.append({"L3": l3, "H_stat": h, "p_value": p})
    stat_df = pd.DataFrame(results).set_index("L3")
    return stat_df


def draw_tri_combo(comp_frac, roe_df, sample_frac, stat_df, lineage_cfg, output_pdf):
    """Render three-panel figure: composition bar, Ro/e heatmap, sample boxplot."""
    fig = plt.figure(figsize=(18, 10))
    gs = gridspec.GridSpec(2, 2, figure=fig, width_ratios=[1.5, 1], hspace=0.35, wspace=0.30)

    tissues = comp_frac.index.tolist()
    l3s = comp_frac.columns.tolist()
    n_l3 = len(l3s)
    cmap = plt.cm.tab20 if n_l3 <= 20 else plt.cm.gist_rainbow
    colors = [cmap(i % 20 / 20) for i in range(n_l3)]

    # Panel A: Composition stacked bar
    ax_bar = fig.add_subplot(gs[0, 0])
    bottom = np.zeros(len(tissues))
    for i, l3 in enumerate(l3s):
        vals = comp_frac[l3].values
        ax_bar.bar(tissues, vals, bottom=bottom, label=l3, color=colors[i], edgecolor="white", linewidth=0.3)
        bottom += vals
    ax_bar.set_ylabel("Fraction", fontsize=10)
    ax_bar.set_title(f"{lineage_cfg['figure']}{lineage_cfg['panel']}  Composition by Tissue", fontsize=11, fontweight="bold")
    ax_bar.legend(bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=7, title="L3")
    ax_bar.tick_params(axis="x", rotation=45, labelsize=8)

    # Panel B: Ro/e heatmap
    ax_hm = fig.add_subplot(gs[0, 1])
    im = ax_hm.imshow(roe_df.values, aspect="auto", cmap="RdBu_r", vmin=-3, vmax=3)
    ax_hm.set_xticks(range(len(l3s)))
    ax_hm.set_xticklabels(l3s, rotation=90, fontsize=6)
    ax_hm.set_yticks(range(len(tissues)))
    ax_hm.set_yticklabels(tissues, fontsize=8)
    ax_hm.set_title("Ro/e (log2)", fontsize=10)
    plt.colorbar(im, ax=ax_hm, shrink=0.7)

    # Panel C: Sample-level boxplot (top 8 most variable L3s)
    ax_box = fig.add_subplot(gs[1, :])
    variances = sample_frac.var().sort_values(ascending=False)
    top_l3s = variances.head(8).index.tolist()
    box_data = [sample_frac[l3].dropna().values for l3 in top_l3s]
    bp = ax_box.boxplot(box_data, labels=top_l3s, patch_artist=True)
    for patch, c in zip(bp["boxes"], colors[: len(top_l3s)]):
        patch.set_facecolor(c)
    # Annotate significance
    for i, l3 in enumerate(top_l3s):
        if l3 in stat_df.index and stat_df.loc[l3, "p_value"] < 0.05:
            sig = "***" if stat_df.loc[l3, "p_value"] < 0.001 else "**" if stat_df.loc[l3, "p_value"] < 0.01 else "*"
            ax_box.text(i + 1, ax_box.get_ylim()[1] * 0.95, sig, ha="center", fontsize=9, color="red")
    ax_box.set_ylabel("Per-sample fraction", fontsize=10)
    ax_box.set_title("Sample-level L3 Fraction (top 8 variable)", fontsize=11, fontweight="bold")
    ax_box.tick_params(axis="x", rotation=45, labelsize=8)

    fig.suptitle(f"{lineage_cfg['output_name']}", fontsize=13, fontweight="bold", y=1.01)
    fig.savefig(output_pdf, bbox_inches="tight", dpi=150)
    png_path = output_pdf.with_suffix(".png")
    fig.savefig(png_path, bbox_inches="tight", dpi=150)
    plt.close(fig)
    return output_pdf, png_path


def main():
    parser = argparse.ArgumentParser(description="Generate tri-combo abundance exact carrier")
    parser.add_argument("--lineage", required=True, choices=list(LINEAGE_REGISTRY),
                        help="Lineage key (epithelial/stromal/myeloid/tnk/bcell)")
    args = parser.parse_args()

    cfg = LINEAGE_REGISTRY[args.lineage]
    print(f"=== Lane 2 Tri-Combo: {cfg['figure']}{cfg['panel']} ({args.lineage}) ===")

    adata, l3_col, tissue_col, sample_col = load_and_validate(
        cfg["h5ad"], cfg["l3_col"], cfg["tissue_col"], cfg["sample_col"]
    )

    print("  Computing composition ...")
    comp_frac = compute_composition(adata, l3_col, tissue_col)

    print("  Computing Ro/e ...")
    roe_df = compute_roe(adata, l3_col, tissue_col)

    print("  Computing sample-level fractions ...")
    sample_frac = compute_sample_level_fractions(adata, l3_col, sample_col)

    print("  Computing sample-level statistics ...")
    stat_df = compute_sample_stat(sample_frac, tissue_col.replace(sample_col, tissue_col), adata)

    pdf_dir = LANE_DIR / "figures" / "pdf"
    png_dir = LANE_DIR / "figures" / "png"
    pdf_dir.mkdir(parents=True, exist_ok=True)
    png_dir.mkdir(parents=True, exist_ok=True)

    output_pdf = pdf_dir / f"{cfg['output_name']}.pdf"
    draw_tri_combo(comp_frac, roe_df, sample_frac, stat_df, cfg, output_pdf)

    # Mirror to png
    import shutil
    png_src = png_dir / f"{cfg['output_name']}.png"
    print(f"  EXPORTED: {output_pdf}")
    print(f"  EXPORTED: {png_src}")
    print("Done.")


if __name__ == "__main__":
    main()
