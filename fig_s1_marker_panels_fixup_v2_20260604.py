#!/usr/bin/env python3
"""
Fig S1 fixup v2: Efficient per-lineage panels using canonical markers + heatmaps.
Uses HVG subsampling for fast rank_genes_groups.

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
sc.settings.verbosity = 2
sc.settings.n_jobs = 8

OUT = Path("/home/h2048/data/py/0604/fig_s1_marker_panels")
OUT.mkdir(parents=True, exist_ok=True)
LOG_PATH = OUT / "run_log_fixup2.txt"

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
    cmap = plt.cm.tab10 if n <= 10 else plt.cm.tab20
    return {g: cmap(i / max(n, 1)) for i, g in enumerate(groups)}

# ── Comprehensive canonical marker gene sets (per lineage L2/L3) ──
CANONICAL = {
    # B cell
    "Naive_B": ["MS4A1", "CD19", "IGHD", "TCL1A", "CD79A", "FCER2"],
    "Memory_B": ["MS4A1", "CD27", "CD79A", "CD79B"],
    "GC_B": ["BCL6", "AICDA", "MKI67", "TOP2A", "MS4A1", "RGS13"],
    "Plasma": ["SDC1", "MZB1", "XBP1", "JCHAIN", "IGHG1", "MKI67"],
    "Atypical_Memory_B": ["FCRL4", "CD27", "TBX21", "ITGAX"],
    # T/NK
    "CD4 T cells": ["CD4", "IL7R", "CD3D", "CD3E", "LTB"],
    "CD8 T cells": ["CD8A", "CD8B", "GZMK", "CD3D", "NKG7"],
    "NK cells": ["NKG7", "GNLY", "KLRD1", "PRF1", "KLRF1", "TYROBP"],
    # Myeloid
    "Alveolar macrophages": ["MARCO", "FABP4", "PPARG", "CD68", "CES1"],
    "Macrophages": ["CD68", "CD163", "C1QA", "C1QB", "C1QC"],
    "Classical monocytes": ["S100A8", "S100A9", "CD14", "VCAN", "FCN1"],
    "Non-classical monocytes": ["FCGR3A", "CDKN1C", "LILRB2", "LST1"],
    "DC2": ["CD1C", "FCER1A", "CLEC10A", "HLA-DQA1"],
    "DC": ["CLEC9A", "XCR1", "BATF3", "CADM1"],
    "Mast cells": ["TPSAB1", "CPA3", "KIT", "HPGDS"],
    "pDC": ["CLEC4C", "LILRA4", "IRF7", "TCF4", "GZMB"],
    # Epithelial
    "Alveolar": ["SFTPC", "SFTPB", "SFTPD", "AGER", "AQP4", "RTKN2"],
    "Basal_Lineage": ["KRT5", "KRT14", "TP63", "KRT15", "DAPL1"],
    "Ciliated_Lineage": ["FOXJ1", "SNTN", "TPPP3", "DNAH5", "CAPS"],
    "Secretory_Lineage": ["MUC5AC", "MUC5B", "SCGB1A1", "SCGB3A2"],
    "Rare_Specialized": ["FOXI1", "CFTR", "ASCL3", "POU2F3"],
    "SMG": ["LTF", "LYZ", "PIP", "STATH", "BPIFA1"],
    # Endothelial L3
    "Endothelia_Lymphatic": ["PROX1", "LYVE1", "PDPN", "CCL21"],
    "Endothelia_vascular_Cap_a": ["CA4", "EDNRB", "IL7R", "AQP1"],
    "Endothelia_vascular_Cap_g": ["CA4", "CD36", "EDNRB", "DYSF"],
    "Endothelia_vascular_arterial_pulmonary": ["GJA5", "DKK2", "HEY1", "VEGFC"],
    "Endothelia_vascular_arterial_systemic": ["GJA5", "HEY1", "DLL4", "EFNB2"],
    "Endothelia_vascular_venous_pulmonary": ["ACKR1", "NR2F2", "VWF", "SELP"],
    "Endothelia_vascular_venous_systemic": ["ACKR1", "NR2F2", "SELP", "SELE"],
    # Fibroblast L3
    "Fibro_adventitial": ["PI16", "COL1A1", "DCN", "APOD", "CFD", "SFRP2"],
    "Fibro_alveolar": ["FBLN1", "COL1A2", "DCN", "ASPN"],
    "Fibro_myofibroblast": ["ACTA2", "MYH11", "TAGLN", "POSTN"],
    "Fibro_peribronchial": ["COL1A1", "COL3A1", "DCN", "MMP2", "TNC"],
    "Fibro_stress_activated": ["CCL2", "CXCL8", "IL6", "IFIT1", "ISG15"],
    # SMC L3
    "Muscle_smooth_pulmonary": ["ACTA2", "MYH11", "TAGLN", "CNN1"],
    "Muscle_smooth_arterial_systemic": ["ACTA2", "MYH11", "CNN1", "TAGLN"],
    "Muscle_pericyte_pulmonary": ["RGS5", "CSPG4", "PDGFRB", "DES"],
    "Muscle_pericyte_systemic": ["RGS5", "CSPG4", "PDGFRB", "ANPEP"],
    "Muscle_perivascular_immune_recruiting": ["RGS5", "CSPG4", "ACKR1", "CCL2"],
}

def make_canonical_dotplot(adata, groupby, title, fname):
    """Dotplot using only canonical marker genes. Fast."""
    groups = sorted(adata.obs[groupby].unique())
    # Collect markers for these groups
    genes = []
    for g in groups:
        if g in CANONICAL:
            for gene in CANONICAL[g]:
                if gene not in genes:
                    genes.append(gene)
    available = [g for g in genes if g in adata.var_names]
    if not available:
        log(f"    No canonical markers found for groups")
        return
    log(f"    {len(available)} canonical markers for {len(groups)} groups")
    sc.pl.dotplot(adata, available, groupby=groupby,
                  dendrogram=(len(groups) > 4), standard_scale="var",
                  title=title, show=False)
    fig = plt.gcf()
    w = max(10, len(available) * 0.7)
    h = max(4, len(groups) * 0.35)
    fig.set_size_inches(w, h)
    fig.tight_layout()
    save_fig(fig, fname)
    plt.close()

def make_fast_heatmap(adata, groupby, n_genes, title, fname):
    """Heatmap using HVG-based marker computation (fast)."""
    groups = sorted(adata.obs[groupby].unique())
    n_grp = len(groups)
    if n_grp < 2:
        return
    # Subsample cells for speed
    if adata.shape[0] > 10000:
        sc.pp.subsample(adata, n_obs=min(adata.shape[0], 80 * n_grp),
                        groupby=groupby, copy=False)
    # Use only top 2000 HVGs to speed up rank_genes_groups
    if adata.shape[1] > 3000:
        sc.pp.highly_variable_genes(adata, n_top_genes=2000, flavor="seurat_v3")
        adata_hvg = adata[:, adata.var["highly_variable"]].copy()
    else:
        adata_hvg = adata.copy()
    log(f"    Heatmap using {adata_hvg.shape[1]} genes, {adata_hvg.shape[0]} cells")
    try:
        sc.tl.rank_genes_groups(adata_hvg, groupby=groupby, method="wilcoxon",
                                n_genes=n_genes, pts=True, tie_correct=True)
        sc.pl.rank_genes_groups_heatmap(
            adata_hvg, n_genes=n_genes, groupby=groupby,
            standard_scale="var", cmap="RdBu_r",
            show_gene_labels=True, show=False,
        )
        fig = plt.gcf()
        w = max(10, n_grp * 0.7)
        h = max(6, n_grp * 0.4)
        fig.set_size_inches(w, h)
        fig.tight_layout()
        save_fig(fig, fname)
        plt.close()
    except Exception as e:
        log(f"    Heatmap error: {e}")
    del adata_hvg

# ═════════════════════════════════════════════════════════════
# Also update: h5ad paths for genomic-safe loading
# ═════════════════════════════════════════════════════════════

LINEAGES = [
    ("G", "myeloid",
     "/home/h2048/data/R/0416/myeloid_tissue_comparison_v1_2_3_20260416/myeloid_tissue_comparison_final.h5ad",
     "cell_type_L2", "X_umap", "Myeloid Lineage (L2)", 3),
    ("H", "epithelial",
     "/home/h2048/data/R/0508/epithelial_tissue_comparison_v1_3_3_rm_leiden14_17_20260508/epithelial_tissue_comparison_final.h5ad",
     "cell_type_L2", "X_umap", "Epithelial Lineage (L2)", 3),
    ("I", "endothelial",
     "/home/h2048/data/R/0508/stromal_endothelial_tissue_comparison_v1_1_2_rm_choir6_52_20260508/stromal_endothelial_tissue_comparison_final.h5ad",
     "cell_type_L3", "X_umap", "Endothelial Lineage (L3)", 3),
    ("J", "fibroblast",
     "/home/h2048/data/R/0414/stromal_fibroblast_tissue_comparison_v1_1_1_rm_choir_20260414/stromal_fibroblast_tissue_comparison_final.h5ad",
     "cell_type_L3", "X_umap", "Fibroblast Lineage (L3)", 3),
    ("K", "smc",
     "/home/h2048/data/R/0414/stromal_smc_tissue_comparison_v1_1_1_neuronlike_20260414/stromal_smc_tissue_comparison_final.h5ad",
     "cell_type_L3", "X_umap", "SMC / Pericyte / Neuron-like (L3)", 3),
]

for panel_letter, name, path, groupby, umap_key, title, n_markers in LINEAGES:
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

    vc = adata.obs[groupby].value_counts()
    valid = vc[vc >= 10].index.tolist()
    if len(valid) < vc.shape[0]:
        adata = adata[adata.obs[groupby].isin(valid)].copy()
    groups = sorted(adata.obs[groupby].unique())
    n_grp = len(groups)
    log(f"  {groupby}: {n_grp} groups = {groups}")

    # --- UMAP ---
    if umap_key in adata.obsm:
        log("  UMAP...")
        grp_colors = get_group_colors(groups)
        fig, ax = plt.subplots(figsize=(9, 7))
        for group in groups:
            mask = adata.obs[groupby] == group
            nc = mask.sum()
            cells = adata.obsm[umap_key][mask]
            if nc > 15000:
                idx = np.random.choice(nc, 15000, replace=False)
                cells = cells[idx]
            ax.scatter(cells[:, 0], cells[:, 1], s=3,
                       c=[grp_colors[group]], label=f"{group} ({nc:,})",
                       rasterized=True, alpha=0.7, edgecolors="none")
        ax.set_xlabel("UMAP 1", fontsize=11)
        ax.set_ylabel("UMAP 2", fontsize=11)
        ax.set_title(f"{panel_letter}) {title} — {n_grp} clusters", fontsize=13, fontweight="bold")
        ax.legend(markerscale=4, bbox_to_anchor=(1.01, 1), loc="upper left",
                  fontsize=7, frameon=True, title=groupby)
        fig.tight_layout()
        save_fig(fig, f"figS1_{panel_letter}_umap_{name}")
        plt.close()

    # --- Canonical dotplot ---
    log("  Canonical dotplot...")
    make_canonical_dotplot(
        adata, groupby,
        f"{panel_letter}) {title} — Canonical Markers",
        f"figS1_{panel_letter}_dotplot_{name}_canonical",
    )

    # --- Fast heatmap ---
    log("  Heatmap...")
    make_fast_heatmap(
        adata, groupby, n_markers,
        f"{panel_letter}) {title} — Top {n_markers} DEGs Heatmap",
        f"figS1_{panel_letter}_heatmap_{name}",
    )

    del adata
    gc.collect()

# Also fix: redo key marker UMAP feature plot
log(f"\n{'=' * 60}")
log("FIXUP: Key marker UMAP feature plot")
log("=" * 60)

adata_t = sc.read_h5ad("/home/h2048/data/coredata0524/coredata0524_allcells_scanvi_l1_20260524.h5ad")
log(f"  Loaded total: {adata_t.shape}")

ALL_KEY = ["EPCAM", "KRT8", "PECAM1", "CDH5", "COL1A1", "DCN",
           "ACTA2", "MYH11", "CD68", "CD14", "CD3D", "NKG7", "MS4A1", "CD79A"]
available_key = [g for g in ALL_KEY if g in adata_t.var_names]
log(f"  Available: {available_key}")

n_cols = min(7, len(available_key))
n_rows = (len(available_key) + n_cols - 1) // n_cols
fig, axes = plt.subplots(n_rows, n_cols, figsize=(n_cols * 3.5, n_rows * 3.2))
axes = np.atleast_1d(axes).flatten()
bg_sub = np.random.choice(adata_t.shape[0], min(30000, adata_t.shape[0]), replace=False)

for i, gene in enumerate(available_key):
    ax = axes[i]
    gidx = adata_t.var_names.get_loc(gene)
    expr = adata_t.X[:, gidx]
    if hasattr(expr, "toarray"):
        expr = expr.toarray().flatten()
    else:
        expr = np.array(expr).flatten()
    vmax = np.percentile(expr[expr > 0], 95) if (expr > 0).sum() > 0 else 1
    ax.scatter(adata_t.obsm["X_umap"][bg_sub, 0], adata_t.obsm["X_umap"][bg_sub, 1],
               s=0.3, c="lightgray", rasterized=True, alpha=0.3, edgecolors="none")
    pos = expr > 0
    idx_pos = np.where(pos)[0]
    if len(idx_pos) > 30000:
        idx_pos = np.random.choice(idx_pos, 30000, replace=False)
    ax.scatter(adata_t.obsm["X_umap"][idx_pos, 0], adata_t.obsm["X_umap"][idx_pos, 1],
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
del adata_t; gc.collect()

# Summary
log(f"\n{'=' * 60}")
log("FIXUP V2 COMPLETE")
log(f"{'=' * 60}")
pdfs = sorted(OUT.glob("*.pdf"))
pngs = sorted(OUT.glob("*.png"))
log(f"\nTotal: {len(pdfs)} PDFs, {len(pngs)} PNGs")
for f in pdfs:
    log(f"  {f.name}  ({f.stat().st_size / 1e6:.1f} MB)")
