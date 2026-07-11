#!/usr/bin/env python3
"""
Fig S1: Comprehensive marker gene distribution panels.
Memory-efficient: loads one h5ad at a time.

Output: /home/h2048/data/py/0604/fig_s1_marker_panels/
"""

import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
import warnings
import os
import sys
from pathlib import Path
import gc

warnings.filterwarnings("ignore")
sc.settings.verbosity = 1
sc.settings.n_jobs = 8

OUT = Path("/home/h2048/data/py/0604/fig_s1_marker_panels")
OUT.mkdir(parents=True, exist_ok=True)

LOG = OUT / "run_log.txt"

def log(msg):
    print(msg, flush=True)
    with open(LOG, "a") as f:
        f.write(msg + "\n")

# ── Colour palettes ─────────────────────────────────────────
L1_PALETTE = {
    "Epithelial": "#1f77b4", "Endothelial": "#ff7f0e",
    "Fibroblast": "#2ca02c", "SMC": "#d62728",
    "Myeloid": "#9467bd", "T": "#8c564b", "B": "#e377c2",
}
TISSUE_PALETTE = {
    "nose": "#fdae61", "sinus": "#abd9e9",
    "respiratory airway": "#2c7bb6", "lung parenchyma": "#d7191c",
}

# ── Canonical markers ───────────────────────────────────────
PAN_L1_MARKERS = [
    # Epithelial
    "EPCAM", "KRT8", "KRT18", "CDH1",
    # Endothelial
    "PECAM1", "VWF", "CDH5", "CLDN5",
    # Fibroblast
    "COL1A1", "COL1A2", "DCN", "LUM",
    # SMC
    "ACTA2", "MYH11", "TAGLN", "CNN1",
    # Myeloid
    "CD68", "CD14", "AIF1", "FCGR3A",
    # T/NK
    "CD3D", "CD3E", "CD2", "CD7", "NKG7",
    # B
    "CD19", "CD79A", "MS4A1", "PAX5",
]

PAN_L2_MARKERS = {
    # B lineage
    "Naive_B": ["MS4A1", "CD19", "IGHD", "CD79A"],
    "Memory_B": ["MS4A1", "CD27", "CD79A"],
    "GC_B": ["BCL6", "AICDA", "MKI67", "MS4A1"],
    "Plasma": ["SDC1", "MZB1", "XBP1", "JCHAIN"],
    "Atypical_Memory_B": ["FCRL4", "CD27", "MS4A1"],
    # T/NK
    "CD4 T cells": ["CD4", "IL7R", "CD3D"],
    "CD8 T cells": ["CD8A", "CD8B", "GZMK", "CD3D"],
    "NK cells": ["NKG7", "GNLY", "KLRD1", "PRF1"],
    # Myeloid
    "Alveolar macrophages": ["MARCO", "FABP4", "PPARG", "CD68"],
    "Macrophages": ["CD68", "CD163", "C1QA", "C1QB"],
    "Interstitial macrophages": ["CD68", "CD163", "MRC1", "MAF"],
    "Classical monocytes": ["S100A8", "S100A9", "CD14", "VCAN"],
    "Non-classical monocytes": ["FCGR3A", "CDKN1C", "LILRB2"],
    "DC2": ["CD1C", "FCER1A", "CLEC10A"],
    "DC": ["CLEC9A", "XCR1", "BATF3"],
    "Mast cells": ["TPSAB1", "CPA3", "KIT", "HPGDS"],
    "pDC": ["CLEC4C", "LILRA4", "IRF7", "TCF4"],
    # Epithelial
    "Alveolar": ["SFTPC", "SFTPB", "AGER", "AQP4"],
    "Basal_Lineage": ["KRT5", "KRT14", "TP63", "KRT15"],
    "Ciliated_Lineage": ["FOXJ1", "SNTN", "TPPP3", "DNAH5"],
    "Secretory_Lineage": ["MUC5AC", "MUC5B", "SCGB1A1", "SCGB3A2"],
    "Rare_Specialized": ["FOXI1", "CFTR", "ASCL3", "POU2F3"],
    "SMG": ["LTF", "LYZ", "PIP", "STATH"],
    # Stromal
    "Endothelial": ["PECAM1", "CDH5", "VWF", "CLDN5"],
    "Fibroblast": ["COL1A1", "DCN", "LUM", "PDGFRA"],
    "Smooth_Muscle": ["ACTA2", "MYH11", "TAGLN"],
    "Pericyte": ["RGS5", "CSPG4", "PDGFRB"],
}

# ── Helpers ─────────────────────────────────────────────────
def save_fig(fig, name, dpi=300):
    for fmt, dp in [("pdf", 150), ("png", dpi)]:
        path = OUT / f"{name}.{fmt}"
        fig.savefig(path, dpi=dp, bbox_inches="tight", facecolor="white")
        log(f"  -> {path.name}")

def get_group_colors(groups, palette_name="tab20"):
    """Generate colors for groups."""
    n = len(groups)
    if n <= 10:
        cmap = plt.cm.tab10
    elif n <= 20:
        cmap = plt.cm.tab20
    else:
        cmap = plt.cm.gist_rainbow
    return {g: cmap(i / max(n, 1)) for i, g in enumerate(groups)}

# ═════════════════════════════════════════════════════════════
# SECTION 1: Pan-lineage overview (total h5ad)
# ═════════════════════════════════════════════════════════════
TOTAL_PATH = "/home/h2048/data/coredata0524/coredata0524_allcells_scanvi_l1_20260524.h5ad"

log("=" * 60)
log("FIG S1: Loading TOTAL H5AD")
log(f"  {TOTAL_PATH}")

adata = sc.read_h5ad(TOTAL_PATH)
log(f"  Shape: {adata.shape}")
log(f"  L1 cell types: {sorted(adata.obs['cell_type'].unique())}")
log(f"  Tissues: {sorted(adata.obs['tissue'].unique())}")

# ── Panel A: UMAP L1 overview ──
log("\n--- Panel A: UMAP L1 overview ---")
fig, ax = plt.subplots(figsize=(10, 8))
order = sorted(adata.obs["cell_type"].unique(),
               key=lambda x: adata.obs["cell_type"].value_counts().get(x, 0),
               reverse=True)
# Background points (subsampled)
n_bg = min(50000, adata.shape[0])
bg_idx = np.random.choice(adata.shape[0], n_bg, replace=False)
ax.scatter(adata.obsm["X_umap"][bg_idx, 0], adata.obsm["X_umap"][bg_idx, 1],
           s=0.3, c="whitesmoke", rasterized=True, alpha=0.5, edgecolors="none")
for ct in order:
    mask = adata.obs["cell_type"] == ct
    if mask.sum() > 50000:
        idx = np.where(mask)[0]
        idx = np.random.choice(idx, 50000, replace=False)
    else:
        idx = np.where(mask)[0]
    ax.scatter(adata.obsm["X_umap"][idx, 0], adata.obsm["X_umap"][idx, 1],
               s=2, c=L1_PALETTE.get(ct, "gray"), label=f"{ct} ({mask.sum():,})",
               rasterized=True, alpha=0.7, edgecolors="none")
ax.set_xlabel("UMAP 1", fontsize=12)
ax.set_ylabel("UMAP 2", fontsize=12)
ax.set_title("A) Cell Type Overview (L1) — 218,045 cells", fontsize=14, fontweight="bold")
ax.legend(markerscale=6, loc="upper left", bbox_to_anchor=(1.01, 1),
          frameon=True, fontsize=9, title="Cell Type")
fig.tight_layout()
save_fig(fig, "figS1_A_umap_L1_overview")
plt.close()

# ── Panel B: UMAP tissue split ──
log("\n--- Panel B: UMAP tissue split ---")
tissues = sorted(adata.obs["tissue"].dropna().unique())
fig, axes = plt.subplots(1, 4, figsize=(20, 5))
for ax, tissue in zip(axes, tissues):
    mask = adata.obs["tissue"] == tissue
    n_bg = min(30000, adata.shape[0])
    bg_idx_all = np.random.choice(adata.shape[0], n_bg, replace=False)
    ax.scatter(adata.obsm["X_umap"][bg_idx_all, 0], adata.obsm["X_umap"][bg_idx_all, 1],
               s=0.2, c="whitesmoke", rasterized=True, alpha=0.4, edgecolors="none")
    cells = adata.obsm["X_umap"][mask]
    if cells.shape[0] > 30000:
        idx = np.random.choice(cells.shape[0], 30000, replace=False)
        cells = cells[idx]
    ax.scatter(cells[:, 0], cells[:, 1], s=2,
               c=TISSUE_PALETTE.get(tissue, "gray"),
               rasterized=True, alpha=0.7, edgecolors="none")
    ax.set_title(f"{tissue}\n({mask.sum():,} cells)", fontsize=11)
    ax.set_xlabel("UMAP 1")
    ax.set_ylabel("UMAP 2")
fig.suptitle("B) Tissue Distribution", fontsize=14, fontweight="bold", y=1.02)
fig.tight_layout()
save_fig(fig, "figS1_B_umap_tissue_split")
plt.close()

# ── Panel C: L1 Canonical Marker Dotplot ──
log("\n--- Panel C: L1 canonical marker dotplot ---")
available = [g for g in PAN_L1_MARKERS if g in adata.var_names]
log(f"  {len(available)}/{len(PAN_L1_MARKERS)} L1 markers available")
sc.pl.dotplot(adata, available, groupby="cell_type",
              dendrogram=False, standard_scale="var",
              title="C) Canonical Marker Genes Across L1 Cell Types",
              show=False)
fig = plt.gcf()
fig.set_size_inches(18, 5)
fig.tight_layout()
save_fig(fig, "figS1_C_dotplot_L1_canonical")
plt.close()

# ── Panel D: L2 Canonical Marker Dotplot (subset L2 types) ──
log("\n--- Panel D: L2 canonical marker dotplot ---")
l2_counts = adata.obs["cell_type_L2"].value_counts()
top_l2 = l2_counts[l2_counts >= 30].index.tolist()
log(f"  Using {len(top_l2)} L2 types with >=30 cells")
# Filter to types we have canonical markers for
l2_with_markers = [ct for ct in top_l2 if ct in PAN_L2_MARKERS]
l2_genes = []
for ct in l2_with_markers:
    for g in PAN_L2_MARKERS[ct]:
        if g not in l2_genes:
            l2_genes.append(g)
l2_available = [g for g in l2_genes if g in adata.var_names]
mask_l2 = adata.obs["cell_type_L2"].isin(l2_with_markers)
adata_l2 = adata[mask_l2].copy()
log(f"  {len(l2_available)} L2 markers, {adata_l2.shape[0]} cells")
sc.pl.dotplot(adata_l2, l2_available, groupby="cell_type_L2",
              dendrogram=True, standard_scale="var",
              title="D) Canonical Markers Across L2 Cell Types",
              show=False)
fig = plt.gcf()
fig.set_size_inches(24, 10)
fig.tight_layout()
save_fig(fig, "figS1_D_dotplot_L2_canonical")
plt.close()
del adata_l2, mask_l2

# ── Panel D2: L1 Marker Expression UMAP (multi-panel feature plot) ──
log("\n--- Panel D2: Key marker UMAP feature plots ---")
KEY_MARKERS = ["EPCAM", "PECAM1", "COL1A1", "ACTA2", "CD68", "CD3D", "MS4A1"]
key_avail = [g for g in KEY_MARKERS if g in adata.var_names]
log(f"  {len(key_avail)} key markers: {key_avail}")
fig, axes = plt.subplots(2, 4, figsize=(16, 8))
axes = axes.flatten()
bg_sub = np.random.choice(adata.shape[0], min(30000, adata.shape[0]), replace=False)
for i, gene in enumerate(key_avail):
    ax = axes[i]
    if gene in adata.var_names:
        gidx = adata.var_names.get_loc(gene)
        expr = adata.X[:, gidx]
        if hasattr(expr, "toarray"):
            expr = expr.toarray().flatten()
        else:
            expr = np.array(expr).flatten()
        expr_bg = expr[bg_sub]
        vmax = np.percentile(expr, 99)
        ax.scatter(adata.obsm["X_umap"][bg_sub, 0], adata.obsm["X_umap"][bg_sub, 1],
                   s=0.3, c="lightgray", rasterized=True, alpha=0.3, edgecolors="none")
        pos = expr > 0
        n_pos = min(30000, pos.sum())
        idx_pos = np.where(pos)[0]
        if len(idx_pos) > n_pos:
            idx_pos = np.random.choice(idx_pos, n_pos, replace=False)
        ax.scatter(adata.obsm["X_umap"][idx_pos, 0], adata.obsm["X_umap"][idx_pos, 1],
                   s=1, c=expr[idx_pos], cmap="YlOrRd", rasterized=True,
                   alpha=0.7, edgecolors="none", vmin=0, vmax=vmax)
        ax.set_title(gene, fontsize=11, fontweight="bold")
    ax.set_xticks([])
    ax.set_yticks([])
# Hide unused axes
for i in range(len(key_avail), len(axes)):
    axes[i].set_visible(False)
fig.suptitle("D2) Key Lineage Markers — UMAP Expression", fontsize=14, fontweight="bold")
fig.tight_layout()
save_fig(fig, "figS1_D2_feature_umap_key_markers")
plt.close()

# ═════════════════════════════════════════════════════════════
# SECTION 2: Per-lineage refined panels
# ═════════════════════════════════════════════════════════════

LINEAGES = [
    # (name, h5ad_path, groupby_col, umap_key, title)
    ("bcell",
     "/home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/bcell_tissue_comparison_final.h5ad",
     "cell_type_L2", "X_umap", "B Cell Lineage (L2)"),
    ("tnk",
     "/home/h2048/data/R/0508/tnk_tissue_comparison_v2_6_4_rm_choir23_28_31_41_ofa41_66_20260508/tnk_tissue_comparison_final.h5ad",
     "cell_type_L2", "X_umap", "T/NK Cell Lineage (L2)"),
    ("myeloid",
     "/home/h2048/data/R/0416/myeloid_tissue_comparison_v1_2_3_20260416/myeloid_tissue_comparison_final.h5ad",
     "cell_type_L2", "X_umap", "Myeloid Lineage (L2)"),
    ("epithelial",
     "/home/h2048/data/R/0508/epithelial_tissue_comparison_v1_3_3_rm_leiden14_17_20260508/epithelial_tissue_comparison_final.h5ad",
     "cell_type_L2", "X_umap", "Epithelial Lineage (L2)"),
    ("endothelial",
     "/home/h2048/data/R/0508/stromal_endothelial_tissue_comparison_v1_1_2_rm_choir6_52_20260508/stromal_endothelial_tissue_comparison_final.h5ad",
     "cell_type_L3", "X_umap", "Endothelial Lineage (L3)"),
    ("fibroblast",
     "/home/h2048/data/R/0414/stromal_fibroblast_tissue_comparison_v1_1_1_rm_choir_20260414/stromal_fibroblast_tissue_comparison_final.h5ad",
     "cell_type_L3", "X_umap", "Fibroblast Lineage (L3)"),
    ("smc",
     "/home/h2048/data/R/0414/stromal_smc_tissue_comparison_v1_1_1_neuronlike_20260414/stromal_smc_tissue_comparison_final.h5ad",
     "cell_type_L3", "X_umap", "SMC / Pericyte / Neuron-like (L3)"),
]

# Panel letter counter
panel_idx = 4  # A-D already done

for name, path, groupby, umap_key, title in LINEAGES:
    panel_idx += 1
    panel_letter = chr(64 + panel_idx)  # E, F, G, ...
    log(f"\n{'=' * 60}")
    log(f"Panel {panel_letter}: {title}")
    log(f"  {path}")

    if not os.path.exists(path):
        log(f"  SKIP: file not found")
        continue

    try:
        adata_lin = sc.read_h5ad(path)
    except Exception as e:
        log(f"  SKIP load error: {e}")
        continue

    log(f"  Loaded: {adata_lin.shape}")

    # Find groupby column
    if groupby not in adata_lin.obs.columns:
        for alt in ["cell_type_L2", "cell_type_L3", "CHOIR_clusters_0.2", "leiden"]:
            if alt in adata_lin.obs.columns:
                groupby = alt
                break
    if groupby not in adata_lin.obs.columns:
        log(f"  SKIP: no valid groupby column")
        del adata_lin
        continue

    groups = sorted(adata_lin.obs[groupby].unique())
    n_grp = len(groups)
    log(f"  {groupby}: {n_grp} groups = {groups}")

    # Remove tiny groups (<10 cells)
    group_counts = adata_lin.obs[groupby].value_counts()
    valid_groups = group_counts[group_counts >= 10].index.tolist()
    if len(valid_groups) < n_grp:
        adata_lin = adata_lin[adata_lin.obs[groupby].isin(valid_groups)].copy()
        groups = valid_groups
        n_grp = len(groups)
        log(f"  Filtered to {n_grp} groups (>=10 cells)")

    # --- UMAP ---
    if umap_key in adata_lin.obsm:
        log(f"  Plotting UMAP...")
        fig, ax = plt.subplots(figsize=(9, 7))
        grp_colors = get_group_colors(groups)
        for group in groups:
            mask = adata_lin.obs[groupby] == group
            n_cells = mask.sum()
            cells = adata_lin.obsm[umap_key][mask]
            if n_cells > 15000:
                idx = np.random.choice(n_cells, 15000, replace=False)
                cells = cells[idx]
            ax.scatter(cells[:, 0], cells[:, 1], s=3,
                       c=[grp_colors[group]], label=f"{group} ({n_cells:,})",
                       rasterized=True, alpha=0.7, edgecolors="none")
        ax.set_xlabel("UMAP 1", fontsize=11)
        ax.set_ylabel("UMAP 2", fontsize=11)
        ax.set_title(f"{panel_letter}) {title} — {n_grp} clusters", fontsize=13, fontweight="bold")
        ax.legend(markerscale=4, bbox_to_anchor=(1.01, 1), loc="upper left",
                  fontsize=7, frameon=True, title=groupby)
        fig.tight_layout()
        save_fig(fig, f"figS1_{panel_letter}_umap_{name}_{groupby}")
        plt.close()

    # --- Dotplot (top DEG markers) ---
    n_markers = min(3, max(2, 20 // max(n_grp, 1)))
    log(f"  Computing dotplot ({n_markers} markers per group)...")
    try:
        sc.pl.dotplot(adata_lin, var_names=None, groupby=groupby,
                      n_genes=n_markers, dendrogram=(n_grp > 3),
                      standard_scale="var",
                      title=f"{panel_letter}) {title} — Top {n_markers} DEGs per Cluster",
                      show=False)
        fig = plt.gcf()
        w = max(10, n_grp * 1.0)
        fig.set_size_inches(w, 5.5)
        fig.tight_layout()
        save_fig(fig, f"figS1_{panel_letter}_dotplot_{name}")
        plt.close()
    except Exception as e:
        log(f"  Dotplot error: {e}")

    # --- Heatmap (top markers per cluster) ---
    log(f"  Computing heatmap...")
    if adata_lin.shape[0] > 12000:
        sc.pp.subsample(adata_lin, n_obs=min(adata_lin.shape[0], 120 * n_grp),
                        groupby=groupby, copy=False)
    try:
        sc.tl.rank_genes_groups(adata_lin, groupby=groupby,
                                method="wilcoxon", n_genes=n_markers,
                                pts=True, tie_correct=True)
        sc.pl.rank_genes_groups_heatmap(
            adata_lin, n_genes=n_markers, groupby=groupby,
            standard_scale="var", cmap="RdBu_r",
            show_gene_labels=True, show=False,
        )
        fig = plt.gcf()
        w = max(10, n_grp * 0.7)
        h = max(6, n_grp * 0.4)
        fig.set_size_inches(w, h)
        fig.tight_layout()
        save_fig(fig, f"figS1_{panel_letter}_heatmap_{name}")
        plt.close()
    except Exception as e:
        log(f"  Heatmap error: {e}")

    # --- Tissue split UMAP (if tissue column exists) ---
    tissue_col = None
    for c in ["tissue", "Tissue", "condition"]:
        if c in adata_lin.obs.columns:
            tissue_col = c
            break
    if tissue_col and umap_key in adata_lin.obsm:
        tvals = sorted(adata_lin.obs[tissue_col].dropna().unique())
        if 2 <= len(tvals) <= 6:
            log(f"  Tissue split: {tvals}")
            fig, axes = plt.subplots(1, len(tvals), figsize=(5 * len(tvals), 5),
                                     squeeze=False)
            for ax, tv in zip(axes[0], tvals):
                mask = adata_lin.obs[tissue_col] == tv
                ax.scatter(
                    adata_lin.obsm[umap_key][:, 0][~mask][::8],
                    adata_lin.obsm[umap_key][:, 1][~mask][::8],
                    s=0.3, c="lightgray", rasterized=True, alpha=0.2, edgecolors="none")
                cells = adata_lin.obsm[umap_key][mask]
                if cells.shape[0] > 20000:
                    idx = np.random.choice(cells.shape[0], 20000, replace=False)
                    cells = cells[idx]
                ax.scatter(cells[:, 0], cells[:, 1], s=2,
                           rasterized=True, alpha=0.7, edgecolors="none")
                ax.set_title(f"{tv}\n({mask.sum():,} cells)")
                ax.set_xlabel("UMAP 1"); ax.set_ylabel("UMAP 2")
            fig.suptitle(f"{panel_letter}b) {title} — Split by {tissue_col}",
                        fontsize=12, fontweight="bold", y=1.02)
            fig.tight_layout()
            save_fig(fig, f"figS1_{panel_letter}b_umap_{name}_split_{tissue_col}")
            plt.close()

    del adata_lin
    gc.collect()

# ═════════════════════════════════════════════════════════════
# Summary
# ═════════════════════════════════════════════════════════════
log(f"\n{'=' * 60}")
log("FIG S1 GENERATION COMPLETE")
log(f"Output: {OUT}")
log(f"\nFiles ({len(list(OUT.glob('*.pdf')))} PDFs, {len(list(OUT.glob('*.png')))} PNGs):")
for f in sorted(OUT.glob("*.pdf")):
    log(f"  {f.name}  ({f.stat().st_size / 1e6:.1f} MB)")
for f in sorted(OUT.glob("*.png")):
    log(f"  {f.name}  ({f.stat().st_size / 1e6:.1f} MB)")
log("")
