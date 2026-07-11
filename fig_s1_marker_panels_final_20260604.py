#!/usr/bin/env python3
"""
Fig S1 FINAL: All panels from total h5ad (6k HVG genes, fast).
Subset by lineage for per-lineage views.

Strategy: Use the total h5ad for everything.
- Pan-lineage: All cells
- Per-lineage: Subset to each L1 cell type → dotplot + heatmap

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
from scipy.sparse import issparse

warnings.filterwarnings("ignore")
sc.settings.verbosity = 1
sc.settings.n_jobs = 8

OUT = Path("/home/h2048/data/py/0604/fig_s1_marker_panels")
OUT.mkdir(parents=True, exist_ok=True)
LOG_PATH = OUT / "run_log_final.txt"

def log(msg):
    print(msg, flush=True)
    with open(LOG_PATH, "a") as f:
        f.write(msg + "\n")

def save_fig(fig, name, dpi=300):
    for fmt, dp in [("pdf", 150), ("png", dpi)]:
        p = OUT / f"{name}.{fmt}"
        fig.savefig(p, dpi=dp, bbox_inches="tight", facecolor="white")
        log(f"  -> {p.name}")

def get_n_colors(n):
    if n <= 10:
        return [plt.cm.tab10(i) for i in range(n)]
    else:
        return [plt.cm.tab20(i % 20) for i in range(n)]

# ═════════════════════════════════════════════════════════════
# LOAD TOTAL H5AD ONCE
# ═════════════════════════════════════════════════════════════
TOTAL_PATH = "/home/h2048/data/coredata0524/coredata0524_allcells_scanvi_l1_20260524.h5ad"

log("=" * 60)
log("Loading TOTAL H5AD (once, for all panels)")
log(f"  {TOTAL_PATH}")
adata_full = sc.read_h5ad(TOTAL_PATH)
log(f"  Shape: {adata_full.shape}")

# Ensure raw counts are in X for proper marker detection
if issparse(adata_full.X):
    log(f"  X is sparse: {type(adata_full.X)}")
log(f"  L1: {sorted(adata_full.obs['cell_type'].unique())}")
log(f"  L2 (n={adata_full.obs['cell_type_L2'].nunique()}): {sorted(adata_full.obs['cell_type_L2'].unique())}")

# ═════════════════════════════════════════════════════════════
# CANONICAL MARKERS (matched to actual obs names)
# ═════════════════════════════════════════════════════════════

L1_CANONICAL = {
    "B": ["MS4A1", "CD19", "CD79A", "CD79B", "PAX5", "IGHD"],
    "T": ["CD3D", "CD3E", "CD2", "CD7", "NKG7", "GZMA"],
    "Myeloid": ["CD68", "CD14", "CST3", "AIF1", "FCGR3A", "ITGAM"],
    "Epithelial": ["EPCAM", "KRT8", "KRT18", "CDH1", "ELF3"],
    "Endothelial": ["PECAM1", "CDH5", "VWF", "CLDN5", "ENG"],
    "Fibroblast": ["COL1A1", "COL1A2", "DCN", "LUM", "PDGFRA"],
    "SMC": ["ACTA2", "MYH11", "TAGLN", "CNN1", "MYLK"],
}

L2_PER_LINEAGE = {
    "B": {
        "Naive_B": ["MS4A1", "IGHD", "TCL1A", "FCER2", "CD79A"],
        "Memory_B": ["MS4A1", "CD27", "CD79A", "AIM2"],
        "GC_B": ["BCL6", "AICDA", "MKI67", "TOP2A", "RGS13"],
        "Plasma": ["SDC1", "MZB1", "XBP1", "JCHAIN", "IGHG1"],
        "Atypical_Memory_B": ["FCRL4", "CD27", "ITGAX", "TBX21"],
    },
    "T": {
        "CD4 T cells": ["CD4", "IL7R", "LTB", "CD40LG"],
        "CD8 T cells": ["CD8A", "CD8B", "GZMK", "GZMH"],
        "NK cells": ["NKG7", "GNLY", "KLRD1", "PRF1", "KLRF1"],
    },
    "Myeloid": {
        "Alveolar macrophages": ["MARCO", "FABP4", "PPARG", "CES1"],
        "Macrophages": ["CD68", "CD163", "C1QA", "C1QB", "C1QC"],
        "Interstitial macrophages": ["CD68", "CD163", "MRC1", "MAF"],
        "Classical monocytes": ["S100A8", "S100A9", "CD14", "VCAN", "FCN1"],
        "Non-classical monocytes": ["FCGR3A", "CDKN1C", "LILRB2", "LST1"],
        "DC2": ["CD1C", "FCER1A", "CLEC10A"],
        "DC": ["CLEC9A", "XCR1", "BATF3", "CADM1"],
        "Mast cells": ["TPSAB1", "CPA3", "KIT", "HPGDS"],
        "pDC": ["CLEC4C", "LILRA4", "IRF7", "TCF4"],
    },
    "Epithelial": {
        "Alveolar": ["SFTPC", "SFTPB", "AGER", "AQP4"],
        "Basal_Lineage": ["KRT5", "KRT14", "TP63", "KRT15"],
        "Ciliated_Lineage": ["FOXJ1", "SNTN", "TPPP3", "DNAH5"],
        "Secretory_Lineage": ["MUC5AC", "MUC5B", "SCGB1A1", "SCGB3A2"],
        "Rare_Specialized": ["FOXI1", "CFTR", "ASCL3", "POU2F3"],
        "SMG": ["LTF", "LYZ", "PIP", "STATH", "BPIFA1"],
    },
    "Endothelial": {
        "Endothelial": ["PECAM1", "CDH5", "VWF", "CLDN5", "ENG", "KDR"],
    },
    "Fibroblast": {
        "Fibroblast": ["COL1A1", "COL1A2", "DCN", "LUM", "PDGFRA", "FAP"],
    },
    "SMC": {
        "Smooth_Muscle": ["ACTA2", "MYH11", "TAGLN", "CNN1", "MYLK"],
        "Pericyte": ["RGS5", "CSPG4", "PDGFRB", "DES"],
    },
}

# ── Panel: UMAP + Dotplot + Heatmap per lineage ──
def process_lineage(adata_full, l1_name, groupby, panel_letter, title,
                    n_markers=3, max_cells_per_group=500):
    """Create per-lineage UMAP, canonical dotplot, and heatmap."""
    log(f"\n{'=' * 60}")
    log(f"Panel {panel_letter}: {title} (L1={l1_name})")
    log(f"  groupby={groupby}")

    # Subset to lineage
    mask = adata_full.obs["cell_type"] == l1_name
    adata = adata_full[mask].copy()
    log(f"  Subset: {adata.shape}")

    if adata.shape[0] < 50 or adata.shape[1] < 10:
        log("  SKIP: too few cells/genes")
        del adata; return

    # Filter valid groups
    if groupby not in adata.obs.columns:
        log(f"  SKIP: {groupby} not in obs")
        del adata; return

    vc = adata.obs[groupby].value_counts()
    valid = vc[vc >= 20].index.tolist()
    if len(valid) < vc.shape[0]:
        adata = adata[adata.obs[groupby].isin(valid)].copy()
    groups = sorted(adata.obs[groupby].unique())
    n_grp = len(groups)
    if n_grp < 2:
        log(f"  SKIP: only {n_grp} groups")
        del adata; return
    log(f"  Groups ({n_grp}): {groups}")

    # --- UMAP ---
    if "X_umap" in adata.obsm:
        log("  UMAP...")
        colors = get_n_colors(n_grp)
        fig, ax = plt.subplots(figsize=(8, 6.5))
        for i, group in enumerate(groups):
            m = adata.obs[groupby] == group
            nc = m.sum()
            cells = adata.obsm["X_umap"][m]
            if nc > 15000:
                idx = np.random.choice(nc, 15000, replace=False)
                cells = cells[idx]
            ax.scatter(cells[:, 0], cells[:, 1], s=3,
                       c=[colors[i]], label=f"{group} ({nc:,})",
                       rasterized=True, alpha=0.7, edgecolors="none")
        ax.set_xlabel("UMAP 1", fontsize=11)
        ax.set_ylabel("UMAP 2", fontsize=11)
        ax.set_title(f"{panel_letter}) {title} — {n_grp} clusters", fontsize=13, fontweight="bold")
        ax.legend(markerscale=4, bbox_to_anchor=(1.01, 1), loc="upper left",
                  fontsize=7, frameon=True)
        fig.tight_layout()
        save_fig(fig, f"figS1_{panel_letter}_umap_{l1_name.lower()}")
        plt.close()

    # --- Canonical dotplot (L2 markers) ---
    log("  Canonical L2 dotplot...")
    l2_map = L2_PER_LINEAGE.get(l1_name, {})
    genes = []
    for g in groups:
        if g in l2_map:
            for gene in l2_map[g]:
                if gene not in genes:
                    genes.append(gene)
    available = [g for g in genes if g in adata.var_names]
    if available:
        log(f"    {len(available)} canonical genes")
        sc.pl.dotplot(adata, available, groupby=groupby,
                      dendrogram=(n_grp > 4), standard_scale="var",
                      title=f"{panel_letter}) {title} — Canonical Markers",
                      show=False)
        fig = plt.gcf()
        w = max(10, len(available) * 0.7)
        h = max(4, n_grp * 0.35)
        fig.set_size_inches(w, h)
        fig.tight_layout()
        save_fig(fig, f"figS1_{panel_letter}_dotplot_{l1_name.lower()}_canonical")
        plt.close()
    else:
        log("    No canonical genes available for these groups — computing DEG dotplot instead")
        # Fallback: compute top DEGs via rank_genes_groups
        try:
            sc.tl.rank_genes_groups(adata, groupby=groupby, method="wilcoxon",
                                    n_genes=n_markers, pts=True)
            result = adata.uns["rank_genes_groups"]
            deg_genes = []
            for group in result["names"].dtype.names:
                for g in result["names"][group][:n_markers]:
                    if g not in deg_genes:
                        deg_genes.append(g)
            log(f"    DEG genes: {deg_genes}")
            sc.pl.dotplot(adata, deg_genes, groupby=groupby,
                          dendrogram=(n_grp > 4), standard_scale="var",
                          title=f"{panel_letter}) {title} — Top {n_markers} DEGs",
                          show=False)
            fig = plt.gcf()
            w = max(10, len(deg_genes) * 0.7)
            h = max(4, n_grp * 0.35)
            fig.set_size_inches(w, h)
            fig.tight_layout()
            save_fig(fig, f"figS1_{panel_letter}_dotplot_{l1_name.lower()}_DEG")
            plt.close()
        except Exception as e:
            log(f"    DEG dotplot error: {e}")

    # --- Heatmap ---
    log("  Heatmap...")
    try:
        # Subsample for heatmap
        if adata.shape[0] > 8000:
            sc.pp.subsample(adata, n_obs=min(adata.shape[0], 80 * n_grp),
                            groupby=groupby, copy=False)
        # Compute markers on the already manageable 6k genes
        sc.tl.rank_genes_groups(adata, groupby=groupby, method="wilcoxon",
                                n_genes=n_markers, pts=True, tie_correct=True)
        sc.pl.rank_genes_groups_heatmap(
            adata, n_genes=n_markers, groupby=groupby,
            standard_scale="var", cmap="RdBu_r",
            show_gene_labels=True, show=False,
        )
        fig = plt.gcf()
        w = max(10, n_grp * 0.7)
        h = max(6, n_grp * 0.4)
        fig.set_size_inches(w, h)
        fig.tight_layout()
        save_fig(fig, f"figS1_{panel_letter}_heatmap_{l1_name.lower()}")
        plt.close()
    except Exception as e:
        log(f"    Heatmap error: {e}")

    del adata
    gc.collect()

# ═════════════════════════════════════════════════════════════
# PROCESS ALL LINEAGES
# ═════════════════════════════════════════════════════════════

LINEAGE_PANELS = [
    # (l1_name, groupby, panel_letter, title, n_markers)
    ("B", "cell_type_L2", "E", "B Cell Lineage (L2)", 3),
    ("T", "cell_type_L2", "F", "T/NK Cell Lineage (L2)", 3),
    ("Myeloid", "cell_type_L2", "G", "Myeloid Lineage (L2)", 3),
    ("Epithelial", "cell_type_L2", "H", "Epithelial Lineage (L2)", 3),
    ("Endothelial", "cell_type_L3", "I", "Endothelial Lineage (L3)", 3),
    ("Fibroblast", "cell_type_L3", "J", "Fibroblast Lineage (L3)", 3),
    ("SMC", "cell_type_L3", "K", "SMC / Pericyte Lineage (L3)", 3),
]

for l1_name, groupby, panel_letter, title, n_markers in LINEAGE_PANELS:
    process_lineage(adata_full, l1_name, groupby, panel_letter, title, n_markers)

# ═════════════════════════════════════════════════════════════
# ALSO: Redo feature UMAP with correct markers
# ═════════════════════════════════════════════════════════════
log(f"\n{'=' * 60}")
log("Feature UMAP: Key markers")
log("=" * 60)

KEY_MARKERS = ["EPCAM", "KRT8", "PECAM1", "CDH5", "COL1A1", "DCN",
               "ACTA2", "MYH11", "CD68", "CD14", "CD3D", "NKG7", "MS4A1", "CD79A"]
# Find which exist in the total h5ad
avail_key = [g for g in KEY_MARKERS if g in adata_full.var_names]
log(f"  Available: {avail_key}")

n_cols = min(7, len(avail_key))
n_rows = (len(avail_key) + n_cols - 1) // n_cols
fig, axes = plt.subplots(n_rows, n_cols, figsize=(n_cols * 3.5, n_rows * 3.2))
axes = np.atleast_1d(axes).flatten()

bg_sub = np.random.choice(adata_full.shape[0], min(30000, adata_full.shape[0]), replace=False)

for i, gene in enumerate(avail_key):
    ax = axes[i]
    gidx = adata_full.var_names.get_loc(gene)
    expr = adata_full.X[:, gidx]
    if issparse(expr):
        expr = expr.toarray().flatten()
    else:
        expr = np.array(expr).flatten()
    vmax = np.percentile(expr[expr > 0], 95) if (expr > 0).sum() > 0 else 1
    ax.scatter(adata_full.obsm["X_umap"][bg_sub, 0], adata_full.obsm["X_umap"][bg_sub, 1],
               s=0.3, c="lightgray", rasterized=True, alpha=0.3, edgecolors="none")
    pos = expr > 0
    idx_pos = np.where(pos)[0]
    if len(idx_pos) > 30000:
        idx_pos = np.random.choice(idx_pos, 30000, replace=False)
    ax.scatter(adata_full.obsm["X_umap"][idx_pos, 0], adata_full.obsm["X_umap"][idx_pos, 1],
               s=1.5, c=expr[idx_pos], cmap="YlOrRd", rasterized=True,
               alpha=0.7, edgecolors="none", vmin=0, vmax=vmax)
    ax.set_title(gene, fontsize=11, fontweight="bold")
    ax.set_xticks([]); ax.set_yticks([])
for i in range(len(avail_key), len(axes)):
    axes[i].set_visible(False)
fig.suptitle("Key Lineage Markers — UMAP Expression", fontsize=14, fontweight="bold")
fig.tight_layout()
save_fig(fig, "figS1_D2_feature_umap_key_markers_final")
plt.close()

# ═════════════════════════════════════════════════════════════
# FINAL SUMMARY
# ═════════════════════════════════════════════════════════════
log(f"\n{'=' * 60}")
log("FIG S1 GENERATION COMPLETE")
log(f"{'=' * 60}")
log(f"\nOutput: {OUT}")
pdfs = sorted(OUT.glob("*.pdf"))
pngs = sorted(OUT.glob("*.png"))
log(f"Total: {len(pdfs)} PDFs, {len(pngs)} PNGs")
for f in pdfs:
    log(f"  {f.name}  ({f.stat().st_size / 1e6:.1f} MB)")
