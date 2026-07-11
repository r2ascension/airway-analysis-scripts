#!/usr/bin/env python3
"""Visualize merged ref+query scHPL outputs: UMAP, source, markers."""
import os, sys, numpy as np, pandas as pd
import anndata as ad, scanpy as sc
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use("Agg")

BRANCHES = {
    "endothelial": {
        "merged": "data/py/20260607/scarches_merged/endothelial/endothelial_reference_plus_query_merged.h5ad",
        "markers": ["PECAM1","CDH5","VWF","KDR","CLDN5","ACKR1","PROX1","PDPN","LYVE1",
                    "PTPRC","CD3D","CD14","MS4A1","EPCAM","COL1A1","ACTA2"],
    },
    "fibroblast": {
        "merged": "data/py/20260607/scarches_merged/fibroblast/fibroblast_reference_plus_query_merged.h5ad",
        "markers": ["COL1A1","COL1A2","DCN","LUM","PDGFRA","ACTA2","MYH11","RGS5",
                    "PECAM1","CDH5","PTPRC","CD3D","EPCAM"],
    },
    "smc": {
        "merged": "data/py/20260607/scarches_merged/smc/smc_reference_plus_query_merged.h5ad",
        "markers": ["ACTA2","MYH11","TAGLN","CNN1","RGS5","PDGFRB","CSPG4",
                    "PECAM1","CDH5","PTPRC","CD3D","EPCAM","COL1A1"],
    },
}

OUT_BASE = "data/py/20260607/scarches_merged"

for name, cfg in BRANCHES.items():
    out_dir = os.path.join(OUT_BASE, name, "figures")
    os.makedirs(out_dir, exist_ok=True)

    sys.stdout.write(f"\n{'='*60}\n  {name.upper()}\n{'='*60}\n")
    sys.stdout.flush()

    adata = ad.read_h5ad(cfg["merged"])
    sys.stdout.write(f"  {adata.n_obs} cells x {adata.n_vars} genes\n")
    sys.stdout.flush()

    # Find best latent for UMAP
    latent_key = None
    for k in ["X_scANVI", "X_scanvi", "X_scVI", "X_scvi", "X_pca"]:
        if k in adata.obsm:
            latent_key = k
            break

    if latent_key:
        sys.stdout.write(f"  UMAP on {latent_key}...\n"); sys.stdout.flush()
        sc.pp.neighbors(adata, use_rep=latent_key, n_neighbors=30, random_state=42)
        sc.tl.umap(adata, random_state=42)
    else:
        sys.stdout.write(f"  No latent found, using PCA\n"); sys.stdout.flush()
        sc.pp.neighbors(adata, n_pcs=30, random_state=42)
        sc.tl.umap(adata, random_state=42)

    # 1. Source (ref vs query)
    fig, ax = plt.subplots(figsize=(8, 6))
    sc.pl.umap(adata, color="data_source", ax=ax, title=f"{name} — data_source", show=False)
    fig.savefig(os.path.join(out_dir, "01_source.png"), dpi=150, bbox_inches="tight")
    plt.close()

    # 2. Cell type annotations (find best column)
    anno_cols = []
    for col in adata.obs.columns:
        lc = col.lower()
        if any(kw in lc for kw in ["cell_type", "annotation", "l2", "l3", "scanvi", "scarches_pred", "label"]):
            if adata.obs[col].nunique() > 1 and adata.obs[col].nunique() < 30:
                anno_cols.append(col)

    for col in anno_cols[:4]:
        fig, ax = plt.subplots(figsize=(10, 8))
        sc.pl.umap(adata, color=col, ax=ax, title=f"{name} — {col}",
                   legend_loc="right margin" if adata.obs[col].nunique() < 15 else "on data",
                   show=False)
        fig.savefig(os.path.join(out_dir, f"02_{col}.png"), dpi=150, bbox_inches="tight")
        plt.close()
        sys.stdout.write(f"  Plot: {col}\n"); sys.stdout.flush()

    # 3. Marker genes
    for gene in cfg["markers"]:
        if gene not in adata.var_names:
            continue
        fig, ax = plt.subplots(figsize=(8, 6))
        sc.pl.umap(adata, color=gene, ax=ax, title=f"{name} — {gene}",
                   cmap="Reds", show=False, vmax="p99")
        fig.savefig(os.path.join(out_dir, f"03_marker_{gene}.png"), dpi=150, bbox_inches="tight")
        plt.close()
    sys.stdout.write(f"  Markers: {len(cfg['markers'])} genes plotted\n"); sys.stdout.flush()

    sys.stdout.write(f"  Figures: {out_dir}/\n"); sys.stdout.flush()

sys.stdout.write("\nAll visualizations complete.\n")
sys.stdout.flush()
