#!/usr/bin/env python3
"""Fix heatmaps for lineages that failed due to subsample() API."""
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import warnings
from pathlib import Path
import gc

warnings.filterwarnings("ignore")
sc.settings.verbosity = 1
sc.settings.n_jobs = 8

OUT = Path("/home/h2048/data/py/0604/fig_s1_marker_panels")
OUT.mkdir(parents=True, exist_ok=True)

def log(msg):
    print(msg, flush=True)
    with open(OUT / "run_log_heatmap_fix.txt", "a") as f:
        f.write(msg + "\n")

def save_fig(fig, name):
    for fmt, dp in [("pdf", 150), ("png", 300)]:
        p = OUT / f"{name}.{fmt}"
        fig.savefig(p, dpi=dp, bbox_inches="tight", facecolor="white")
        log(f"  -> {p.name}")

def subsample_by_group(adata, groupby, max_per_group):
    """Manual subsample: max N cells per group."""
    idx = []
    for g in adata.obs[groupby].unique():
        g_idx = np.where(adata.obs[groupby] == g)[0]
        if len(g_idx) > max_per_group:
            g_idx = np.random.choice(g_idx, max_per_group, replace=False)
        idx.extend(g_idx)
    return adata[np.sort(idx)].copy()

# Load total h5ad once
log("Loading total h5ad...")
adata_full = sc.read_h5ad(
    "/home/h2048/data/coredata0524/coredata0524_allcells_scanvi_l1_20260524.h5ad"
)
log(f"  Shape: {adata_full.shape}")

LINEAGES = [
    ("B", "cell_type_L2", "E", "B Cell Lineage (L2)", 80),
    ("Myeloid", "cell_type_L2", "G", "Myeloid Lineage (L2)", 80),
    ("Epithelial", "cell_type_L2", "H", "Epithelial Lineage (L2)", 80),
    ("Endothelial", "cell_type_L3", "I", "Endothelial Lineage (L3)", 80),
    ("Fibroblast", "cell_type_L3", "J", "Fibroblast Lineage (L3)", 80),
]

for l1_name, groupby, panel, title, max_per_grp in LINEAGES:
    log(f"\n--- Heatmap {panel}: {title} ---")
    mask = adata_full.obs["cell_type"] == l1_name
    adata = adata_full[mask].copy()

    # Filter groups with >=20 cells
    vc = adata.obs[groupby].value_counts()
    valid = vc[vc >= 20].index.tolist()
    adata = adata[adata.obs[groupby].isin(valid)].copy()
    n_grp = len(valid)

    # Manual subsample
    adata_sub = subsample_by_group(adata, groupby, max_per_grp)
    log(f"  Subsampled: {adata_sub.shape[0]} cells, {n_grp} groups")

    # Use only top 3000 highly variable genes for speed
    if adata_sub.shape[1] > 3000:
        sc.pp.highly_variable_genes(adata_sub, n_top_genes=3000, flavor="seurat_v3")
        adata_sub = adata_sub[:, adata_sub.var["highly_variable"]].copy()
        log(f"  HVG filtered: {adata_sub.shape[1]} genes")

    n_markers = 3
    try:
        sc.tl.rank_genes_groups(adata_sub, groupby=groupby, method="wilcoxon",
                                n_genes=n_markers, pts=True, tie_correct=True)
        sc.pl.rank_genes_groups_heatmap(
            adata_sub, n_genes=n_markers, groupby=groupby,
            standard_scale="var", cmap="RdBu_r",
            show_gene_labels=True, show=False,
        )
        fig = plt.gcf()
        w = max(10, n_grp * 0.7)
        h = max(6, n_grp * 0.4)
        fig.set_size_inches(w, h)
        fig.tight_layout()
        save_fig(fig, f"figS1_{panel}_heatmap_{l1_name.lower()}")
        plt.close()
    except Exception as e:
        log(f"  Error: {e}")

    del adata, adata_sub
    gc.collect()

log("\nHeatmap fix complete!")
