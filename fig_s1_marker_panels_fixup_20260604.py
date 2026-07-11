#!/usr/bin/env python3
"""
Fig S1 fixup: Remaining lineages with corrected dotplots.
Resumes after bcell + tnk which are already done.

Output: /home/h2048/data/py/0604/fig_s1_marker_panels/
"""

import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import warnings
import os
import gc
from pathlib import Path

warnings.filterwarnings("ignore")
sc.settings.verbosity = 1
sc.settings.n_jobs = 8

OUT = Path("/home/h2048/data/py/0604/fig_s1_marker_panels")
OUT.mkdir(parents=True, exist_ok=True)
LOG_PATH = OUT / "run_log_fixup.txt"

def log(msg):
    print(msg, flush=True)
    with open(LOG_PATH, "a") as f:
        f.write(msg + "\n")

def save_fig(fig, name, dpi=300):
    for fmt, dp in [("pdf", 150), ("png", dpi)]:
        p = OUT / f"{name}.{fmt}"
        fig.savefig(p, dpi=dp, bbox_inches="tight", facecolor="white")
        log(f"  -> {p.name}")

def get_group_colors(groups):
    n = len(groups)
    if n <= 10:
        cmap = plt.cm.tab10
    else:
        cmap = plt.cm.tab20
    return {g: cmap(i / max(n, 1)) for i, g in enumerate(groups)}

def make_umap(adata, groupby, umap_key, title, fname):
    """Plot UMAP colored by groupby."""
    groups = sorted(adata.obs[groupby].unique())
    grp_colors = get_group_colors(groups)
    fig, ax = plt.subplots(figsize=(9, 7))
    for group in groups:
        mask = adata.obs[groupby] == group
        n_cells = mask.sum()
        cells = adata.obsm[umap_key][mask]
        if n_cells > 15000:
            idx = np.random.choice(n_cells, 15000, replace=False)
            cells = cells[idx]
        ax.scatter(cells[:, 0], cells[:, 1], s=3,
                   c=[grp_colors[group]], label=f"{group} ({n_cells:,})",
                   rasterized=True, alpha=0.7, edgecolors="none")
    ax.set_xlabel("UMAP 1", fontsize=11)
    ax.set_ylabel("UMAP 2", fontsize=11)
    ax.set_title(title, fontsize=13, fontweight="bold")
    ax.legend(markerscale=4, bbox_to_anchor=(1.01, 1), loc="upper left",
              fontsize=7, frameon=True, title=groupby)
    fig.tight_layout()
    save_fig(fig, fname)
    plt.close()

def make_dotplot(adata, groupby, n_genes, title, fname):
    """Compute markers then dotplot."""
    try:
        sc.tl.rank_genes_groups(
            adata, groupby=groupby, method="wilcoxon",
            n_genes=n_genes, pts=True, tie_correct=True,
        )
        # Extract top n_genes per group
        result = adata.uns["rank_genes_groups"]
        top_genes = []
        for group in result["names"].dtype.names:
            for g in result["names"][group][:n_genes]:
                if g not in top_genes:
                    top_genes.append(g)
        log(f"    Marker genes: {top_genes}")
        sc.pl.dotplot(adata, top_genes, groupby=groupby,
                      dendrogram=(len(result["names"].dtype.names) > 3),
                      standard_scale="var", title=title, show=False)
        fig = plt.gcf()
        w = max(10, len(top_genes) * 0.6)
        fig.set_size_inches(w, 5)
        fig.tight_layout()
        save_fig(fig, fname)
        plt.close()
    except Exception as e:
        log(f"    Dotplot error: {e}")

def make_heatmap(adata, groupby, n_genes, title, fname):
    """Compute markers and create heatmap."""
    try:
        sc.tl.rank_genes_groups(
            adata, groupby=groupby, method="wilcoxon",
            n_genes=n_genes, pts=True, tie_correct=True,
        )
        sc.pl.rank_genes_groups_heatmap(
            adata, n_genes=n_genes, groupby=groupby,
            standard_scale="var", cmap="RdBu_r",
            show_gene_labels=True, show=False,
        )
        fig = plt.gcf()
        n_grp = adata.obs[groupby].nunique()
        w = max(10, n_grp * 0.7)
        h = max(6, n_grp * 0.4)
        fig.set_size_inches(w, h)
        fig.tight_layout()
        save_fig(fig, fname)
        plt.close()
    except Exception as e:
        log(f"    Heatmap error: {e}")

# ═════════════════════════════════════════════════════════════
# First: Fix bcell + tnk dotplots (already loaded, need proper markers)
# ═════════════════════════════════════════════════════════════
log("=" * 60)
log("FIXUP: bcell + tnk dotplots")
log("=" * 60)

# bcell
log("\n--- bcell dotplot fix ---")
adata_b = sc.read_h5ad(
    "/home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/bcell_tissue_comparison_final.h5ad"
)
make_dotplot(adata_b, "cell_type_L2", 3,
             "E) B Cell Lineage — Top 3 DEGs per Cluster",
             "figS1_E_dotplot_bcell_fixed")
del adata_b; gc.collect()

# tnk
log("\n--- tnk dotplot fix ---")
adata_t = sc.read_h5ad(
    "/home/h2048/data/R/0508/tnk_tissue_comparison_v2_6_4_rm_choir23_28_31_41_ofa41_66_20260508/tnk_tissue_comparison_final.h5ad"
)
make_dotplot(adata_t, "cell_type_L2", 3,
             "F) T/NK Cell Lineage — Top 3 DEGs per Cluster",
             "figS1_F_dotplot_tnk_fixed")
make_heatmap(adata_t, "cell_type_L2", 3,
             "F) T/NK — Heatmap",
             "figS1_F_heatmap_tnk")
del adata_t; gc.collect()

# ═════════════════════════════════════════════════════════════
# Remaining lineages: myeloid, epithelial, endothelial, fibroblast, smc
# ═════════════════════════════════════════════════════════════

LINEAGES = [
    ("G", "myeloid",
     "/home/h2048/data/R/0416/myeloid_tissue_comparison_v1_2_3_20260416/myeloid_tissue_comparison_final.h5ad",
     "cell_type_L2", "X_umap", "Myeloid Lineage (L2)"),
    ("H", "epithelial",
     "/home/h2048/data/R/0508/epithelial_tissue_comparison_v1_3_3_rm_leiden14_17_20260508/epithelial_tissue_comparison_final.h5ad",
     "cell_type_L2", "X_umap", "Epithelial Lineage (L2)"),
    ("I", "endothelial",
     "/home/h2048/data/R/0508/stromal_endothelial_tissue_comparison_v1_1_2_rm_choir6_52_20260508/stromal_endothelial_tissue_comparison_final.h5ad",
     "cell_type_L3", "X_umap", "Endothelial Lineage (L3)"),
    ("J", "fibroblast",
     "/home/h2048/data/R/0414/stromal_fibroblast_tissue_comparison_v1_1_1_rm_choir_20260414/stromal_fibroblast_tissue_comparison_final.h5ad",
     "cell_type_L3", "X_umap", "Fibroblast Lineage (L3)"),
    ("K", "smc",
     "/home/h2048/data/R/0414/stromal_smc_tissue_comparison_v1_1_1_neuronlike_20260414/stromal_smc_tissue_comparison_final.h5ad",
     "cell_type_L3", "X_umap", "SMC / Pericyte / Neuron-like (L3)"),
]

for panel_letter, name, path, groupby, umap_key, title in LINEAGES:
    log(f"\n{'=' * 60}")
    log(f"Panel {panel_letter}: {title}")
    log(f"  {path}")

    if not os.path.exists(path):
        log(f"  SKIP: file not found")
        continue

    try:
        adata = sc.read_h5ad(path)
    except Exception as e:
        log(f"  SKIP load: {e}")
        continue

    log(f"  Loaded: {adata.shape}")

    # Find groupby column
    if groupby not in adata.obs.columns:
        for alt in ["cell_type_L2", "cell_type_L3", "CHOIR_clusters_0.2"]:
            if alt in adata.obs.columns:
                groupby = alt
                break
    if groupby not in adata.obs.columns:
        log(f"  SKIP: no groupby column")
        del adata; continue

    # Filter tiny groups
    vc = adata.obs[groupby].value_counts()
    valid = vc[vc >= 10].index.tolist()
    if len(valid) < vc.shape[0]:
        adata = adata[adata.obs[groupby].isin(valid)].copy()

    groups = sorted(adata.obs[groupby].unique())
    n_grp = len(groups)
    log(f"  {groupby}: {n_grp} groups")

    n_markers = min(3, max(2, 15 // max(n_grp, 1)))

    # --- UMAP ---
    if umap_key in adata.obsm:
        log("  UMAP...")
        make_umap(adata, groupby, umap_key,
                  f"{panel_letter}) {title} — {n_grp} clusters",
                  f"figS1_{panel_letter}_umap_{name}")

    # --- Dotplot ---
    log(f"  Dotplot ({n_markers} markers)...")
    make_dotplot(adata, groupby, n_markers,
                 f"{panel_letter}) {title} — Top {n_markers} DEGs",
                 f"figS1_{panel_letter}_dotplot_{name}")

    # --- Heatmap ---
    log(f"  Heatmap ({n_markers} markers)...")
    if adata.shape[0] > 15000:
        sc.pp.subsample(adata, n_obs=min(adata.shape[0], 100 * n_grp),
                        groupby=groupby, copy=False)
    make_heatmap(adata, groupby, n_markers,
                 f"{panel_letter}) {title} — Heatmap",
                 f"figS1_{panel_letter}_heatmap_{name}")

    del adata
    gc.collect()

# Also fix: redo the feature plot for total h5ad with correct markers
log(f"\n{'=' * 60}")
log("FIXUP: Redo key marker UMAP feature plot with correct genes")
log("=" * 60)

adata_total = sc.read_h5ad(
    "/home/h2048/data/coredata0524/coredata0524_allcells_scanvi_l1_20260524.h5ad"
)
log(f"  Loaded: {adata_total.shape}")

# Check which key markers actually exist
ALL_KEY = ["EPCAM", "KRT8", "PECAM1", "CDH5", "COL1A1", "DCN",
           "ACTA2", "MYH11", "CD68", "CD14", "CD3D", "CD3E", "MS4A1", "CD79A"]
available_key = [g for g in ALL_KEY if g in adata_total.var_names]
log(f"  Available key markers: {available_key}")

n_cols = min(7, len(available_key))
n_rows = (len(available_key) + n_cols - 1) // n_cols
fig, axes = plt.subplots(n_rows, n_cols, figsize=(n_cols * 3.5, n_rows * 3.2))
axes = np.atleast_1d(axes).flatten()

bg_sub = np.random.choice(adata_total.shape[0], min(30000, adata_total.shape[0]), replace=False)

for i, gene in enumerate(available_key):
    ax = axes[i]
    gidx = adata_total.var_names.get_loc(gene)
    expr = adata_total.X[:, gidx]
    if hasattr(expr, "toarray"):
        expr = expr.toarray().flatten()
    else:
        expr = np.array(expr).flatten()
    vmax = np.percentile(expr[expr > 0], 95) if (expr > 0).sum() > 0 else 1
    # Background
    ax.scatter(adata_total.obsm["X_umap"][bg_sub, 0], adata_total.obsm["X_umap"][bg_sub, 1],
               s=0.3, c="lightgray", rasterized=True, alpha=0.3, edgecolors="none")
    # Positive cells
    pos = expr > 0
    idx_pos = np.where(pos)[0]
    if len(idx_pos) > 30000:
        idx_pos = np.random.choice(idx_pos, 30000, replace=False)
    ax.scatter(adata_total.obsm["X_umap"][idx_pos, 0], adata_total.obsm["X_umap"][idx_pos, 1],
               s=1.5, c=expr[idx_pos], cmap="YlOrRd", rasterized=True,
               alpha=0.7, edgecolors="none", vmin=0, vmax=vmax)
    ax.set_title(gene, fontsize=11, fontweight="bold")
    ax.set_xticks([]); ax.set_yticks([])

for i in range(len(available_key), len(axes)):
    axes[i].set_visible(False)

fig.suptitle("Key Lineage Markers — UMAP Expression", fontsize=14, fontweight="bold")
fig.tight_layout()
save_fig(fig, "figS1_D2_feature_umap_key_markers_fixed")
plt.close()

# ═════════════════════════════════════════════════════════════
# Summary
# ═════════════════════════════════════════════════════════════
log(f"\n{'=' * 60}")
log("FIXUP COMPLETE")
log(f"{'=' * 60}")
log(f"\nAll files in {OUT}:")
for f in sorted(OUT.glob("*.pdf")):
    log(f"  {f.name}  ({f.stat().st_size / 1e6:.1f} MB)")
for f in sorted(OUT.glob("*.png")):
    log(f"  {f.name}  ({f.stat().st_size / 1e6:.1f} MB)")
