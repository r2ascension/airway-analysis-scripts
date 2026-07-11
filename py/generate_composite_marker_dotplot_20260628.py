#!/usr/bin/env python3
"""Lane 3: Composite marker DotPlot / ViolinPlot exact carrier generator.
Produces multi-gene × multi-state DotPlot (+ optional Violin) as one PDF.

Usage:
    python generate_composite_marker_dotplot_20260628.py --lineage epithelial
    python generate_composite_marker_dotplot_20260628.py --lineage stromal
    python generate_composite_marker_dotplot_20260628.py --lineage myeloid
    python generate_composite_marker_dotplot_20260628.py --lineage tnk
    python generate_composite_marker_dotplot_20260628.py --lineage bcell
    python generate_composite_marker_dotplot_20260628.py --lineage all_cell  # Fig1H
"""

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

# ---------------------------------------------------------------------------
# Lineage registry
# ---------------------------------------------------------------------------
LINEAGE_REGISTRY = {
    "all_cell": {
        "h5ad": "/home/h2048/data/py/0127/scarches_mapping_FIXED_v1_2/query_mapped_to_reference.h5ad",
        "figure": "Fig1",
        "panel": "H",
        "output_name": "Fig1H_annotation_validation_dotplot",
        "gene_manifest_lookup": "Fig1H",
    },
    "epithelial": {
        "h5ad": "/home/h2048/data/py/0508/epithelial_scanvi_rm_leiden14_17_20260508/epithelial_scanvi_rm_leiden14_17_SELF_for_R.h5ad",
        "figure": "Fig2",
        "panel": "C",
        "output_name": "Fig2C_epithelial_marker_dotplot_violin",
        "gene_manifest_lookup": "epithelial",
    },
    "stromal": {
        "h5ad": "/home/h2048/data/py/0508/stromal_input_rm_endothelial6_52_20260508/adata_stromal_subclustered_rm_endothelial6_52_20260508.h5ad",
        "figure": "Fig3",
        "panel": "C",
        "output_name": "Fig3C_stromal_marker_dotplot_violin",
        "gene_manifest_lookup": "stromal",
    },
    "myeloid": {
        "h5ad": "/home/h2048/data/py/0416/adata_myeloid_L3refined_tissueaware_patched_v1.h5ad",
        "figure": "Fig4",
        "panel": "C",
        "output_name": "Fig4C_myeloid_marker_dotplot_violin",
        "gene_manifest_lookup": "myeloid",
    },
    "tnk": {
        "h5ad": "/home/h2048/data/py/0508/tnk_scvi_scanvi_refined_rerun_rm_choir23_28_31_41_ofa41_66_20260508/adata_tnk_scanvi_refined_rerun_rm_choir23_28_31_41_ofa41_66_20260508.h5ad",
        "figure": "Fig5",
        "panel": "D",
        "output_name": "Fig5D_tnk_marker_dotplot_violin",
        "gene_manifest_lookup": "tnk",
    },
    "bcell": {
        "h5ad": "/home/h2048/data/py/0508/bcell_scvi_scanvi_ref_c22_c13_c25_c14drop_20260508/bcell_reference_c22_c13_c25_c14drop_scanvi_L3_ref_20260508.h5ad",
        "figure": "Fig5",
        "panel": "E",
        "output_name": "Fig5E_bplasma_marker_dotplot_violin",
        "gene_manifest_lookup": "bcell",
    },
}

MANIFEST_PATH = Path("/home/h2048/docs/experiments/airway_claude_md_handoff_20260628_exact_panel_lane_batches/incoming/airway_marker_validation_gene_manifest_20260617.tsv")
RESULT_ROOT = Path("/home/h2048/docs/experiments/airway_exact_panel_lane_batches_20260628")
LANE_DIR = RESULT_ROOT / "lanes" / "lane03_composite_marker_panels"


def load_genes_from_manifest(lineage_key):
    """Extract curated gene list from marker validation manifest."""
    mf = pd.read_csv(MANIFEST_PATH, sep="\t")
    if "resolved_lineage" in mf.columns:
        subset = mf[mf["resolved_lineage"].str.lower() == lineage_key.lower()]
    elif "lineage" in mf.columns:
        subset = mf[mf["lineage"].str.lower() == lineage_key.lower()]
    else:
        subset = mf  # all-cell panel uses all genes
    genes = subset["gene"].dropna().unique().tolist()
    print(f"  Manifest genes for {lineage_key}: {len(genes)}")
    return genes[:30]  # cap at 30 for readability


def probe_obs_columns(adata, cfg):
    """Dynamically resolve obs column names."""
    obs_cols = list(adata.obs.columns)

    def _resolve(preferred, fallbacks):
        if preferred in obs_cols:
            return preferred
        for fb in fallbacks:
            if fb in obs_cols:
                return fb
        for c in obs_cols:
            if preferred.lower() in c.lower():
                return c
        return None

    state_col = _resolve("ann_level_3", ["CellType", "cellType", "leiden_3", "ann_level_2"])
    group_col = _resolve("tissue", ["Group", "status", "Location"])

    if state_col is None:
        raise KeyError(f"Cannot find cell-state column in .obs: {obs_cols[:30]}")
    print(f"  state_col={state_col}  group_col={group_col}")
    return state_col, group_col


def make_dotplot(adata, genes, state_col, group_col, output_pdf, title):
    """Use scanpy built-in dotplot then customize for panel-level output."""
    # Filter to genes present in adata
    genes_present = [g for g in genes if g in adata.var_names]
    missing = set(genes) - set(genes_present)
    if missing:
        print(f"  Genes not in object: {missing}")

    if not genes_present:
        print("  ERROR: No genes found in object.")
        return None

    print(f"  Plotting {len(genes_present)} genes ...")
    sc.pl.dotplot(adata, genes_present, groupby=state_col,
                  dendrogram=False, show=False,
                  save=None, return_fig=True)
    fig = plt.gcf()
    fig.suptitle(title, fontsize=12, fontweight="bold", y=1.02)
    fig.set_size_inches(max(10, len(genes_present) * 0.35), max(6, adata.obs[state_col].nunique() * 0.3))
    fig.savefig(output_pdf, bbox_inches="tight", dpi=150)
    png_path = output_pdf.with_suffix(".png")
    fig.savefig(png_path, bbox_inches="tight", dpi=150)
    plt.close(fig)
    return output_pdf


def main():
    parser = argparse.ArgumentParser(description="Generate composite marker dotplot/violin exact carrier")
    parser.add_argument("--lineage", required=True, choices=list(LINEAGE_REGISTRY),
                        help="Lineage key")
    args = parser.parse_args()

    cfg = LINEAGE_REGISTRY[args.lineage]
    print(f"=== Lane 3 Composite Marker: {cfg['figure']}{cfg['panel']} ({args.lineage}) ===")

    print(f"  Loading {cfg['h5ad']} ...")
    adata = sc.read_h5ad(cfg["h5ad"])
    print(f"  Shape: {adata.shape}")

    state_col, group_col = probe_obs_columns(adata, cfg)

    # Special handling for all_cell: use L1 lineage labels as state_col
    if args.lineage == "all_cell" and state_col is None:
        # fallback to L1-level
        for candidate in ["L1", "lineage", "major_lineage"]:
            if candidate in adata.obs.columns:
                state_col = candidate
                break

    genes = load_genes_from_manifest(cfg["gene_manifest_lookup"])

    pdf_dir = LANE_DIR / "figures" / "pdf"
    png_dir = LANE_DIR / "figures" / "png"
    pdf_dir.mkdir(parents=True, exist_ok=True)
    png_dir.mkdir(parents=True, exist_ok=True)

    output_pdf = pdf_dir / f"{cfg['output_name']}.pdf"
    result = make_dotplot(adata, genes, state_col, group_col, output_pdf, cfg["output_name"])

    if result:
        print(f"  EXPORTED: {result}")
    else:
        print("  BLOCKED: dotplot generation failed.")
        sys.exit(1)


if __name__ == "__main__":
    main()
