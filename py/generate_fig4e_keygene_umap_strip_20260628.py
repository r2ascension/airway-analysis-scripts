#!/usr/bin/env python3
"""Lane 7: Fig4E key-gene UMAP strip exact carrier generator.
Renders a strip of key-gene FeaturePlots on the myeloid UMAP.

Usage:
    python generate_fig4e_keygene_umap_strip_20260628.py
"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scanpy as sc

MYELOID_H5AD = "/home/h2048/data/py/0416/adata_myeloid_L3refined_tissueaware_patched_v1.h5ad"
RESULT_ROOT = Path("/home/h2048/docs/experiments/airway_exact_panel_lane_batches_20260628")
LANE_DIR = RESULT_ROOT / "lanes" / "lane07_fig4e_keygene_strip"

# Curated myeloid key-gene list (from locked blueprint + method explanation master)
MYELOID_KEY_GENES = [
    "LST1", "TYROBP", "C5AR1", "FCER1A", "C1QC", "CD163L1",
    "FCGR3B", "NR4A3", "ALOX15", "CD1A", "CD207", "LILRA4", "TPSAB1",
    "S100A8", "S100A9", "VCAN", "CXCL8", "CCL3", "IL1B",
    "HLA-DRA", "HLA-DRB1", "CD74", "CD14", "FCGR3A", "CSF1R",
]


def main():
    print("=== Lane 7: Fig4E Key-Gene UMAP Strip ===")
    print(f"  Loading {MYELOID_H5AD} ...")
    adata = sc.read_h5ad(MYELOID_H5AD)
    print(f"  Shape: {adata.shape}")

    # Find available genes
    genes_present = [g for g in MYELOID_KEY_GENES if g in adata.var_names]
    missing = set(MYELOID_KEY_GENES) - set(genes_present)
    if missing:
        print(f"  Missing genes: {missing}")
    print(f"  Available genes: {len(genes_present)}")

    # Resolve embedding key
    obsm_keys = list(adata.obsm.keys())
    umap_key = None
    for candidate in ["X_umap_scanvi", "X_umap", "X_umap_bbknn", "X_umap_scvi"]:
        if candidate in obsm_keys:
            umap_key = candidate
            break
    if umap_key is None:
        print(f"  ERROR: No UMAP key found in .obsm: {obsm_keys}")
        sys.exit(1)
    print(f"  Embedding: {umap_key}")

    # Determine grid layout (e.g., 6 cols)
    n_genes = min(18, len(genes_present))
    genes_plot = genes_present[:n_genes]
    n_cols = 6
    n_rows = int(np.ceil(n_genes / n_cols))

    fig, axes = plt.subplots(n_rows, n_cols, figsize=(n_cols * 3.5, n_rows * 3.0))
    axes = axes.flatten()

    umap_coords = adata.obsm[umap_key]

    for i, gene in enumerate(genes_plot):
        ax = axes[i]
        expr = adata[:, gene].X.toarray().flatten() if hasattr(adata[:, gene].X, "toarray") else np.array(adata[:, gene].X).flatten()
        # Log-normalize if needed
        if expr.max() > 50:
            expr = np.log1p(expr)
        # Sort by expression for layering
        order = np.argsort(expr)
        sc = ax.scatter(umap_coords[order, 0], umap_coords[order, 1],
                        c=expr[order], cmap="viridis", s=0.5, alpha=0.7, rasterized=True)
        ax.set_title(gene, fontsize=9, fontweight="bold")
        ax.set_xticks([])
        ax.set_yticks([])

    # Hide unused axes
    for j in range(n_genes, len(axes)):
        axes[j].set_visible(False)

    fig.suptitle("Fig4E  Myeloid Key-Gene UMAP Strip", fontsize=13, fontweight="bold", y=1.01)
    fig.tight_layout()

    pdf_dir = LANE_DIR / "figures" / "pdf"
    png_dir = LANE_DIR / "figures" / "png"
    pdf_dir.mkdir(parents=True, exist_ok=True)
    png_dir.mkdir(parents=True, exist_ok=True)

    pdf_path = pdf_dir / "Fig4E_myeloid_key_gene_umap_strip.pdf"
    fig.savefig(pdf_path, bbox_inches="tight", dpi=150)
    png_path = png_dir / "Fig4E_myeloid_key_gene_umap_strip.png"
    fig.savefig(png_path, bbox_inches="tight", dpi=150)
    plt.close(fig)

    print(f"  EXPORTED: {pdf_path}")
    print(f"  EXPORTED: {png_path}")
    print("Done.")


if __name__ == "__main__":
    main()
