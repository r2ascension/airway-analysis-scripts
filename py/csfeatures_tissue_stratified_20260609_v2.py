#!/usr/bin/env python3
"""
CSFeatures Tissue-Stratified Analysis v2 — 2026-06-09
=======================================================
FIXES from v1:
  1. Filter out pseudogenes (ENSG*, MT-*, MTRNR*, RPL/RPS/MRPL/MRPS)
  2. Fix Epithelial L2 labels: use cell_type_manual, drop actual NaN
  3. Require min_cells >= 10 per tissue, min_mean_expr > 1 in at least 1 tissue
  4. Use log2FC instead of raw ratio
  5. Drop "nan" and "Unknown" cell types
"""

import scanpy as sc
import pandas as pd
import numpy as np
from pathlib import Path
import logging
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
import warnings
import textwrap
import re
from scipy.sparse import issparse

logger = logging.getLogger(__name__)
warnings.filterwarnings("ignore", category=FutureWarning)
sns.set_theme(style="white", context="paper", font_scale=0.85)

# ── Paths ────────────────────────────────────────────────────────────────────
BASE_DATA = Path("/home/h2048/data/core20260322")
OUT_DIR = Path("/home/h2048/data/py/20260609/csfeatures_tissue_stratified")
OUT_DIR.mkdir(parents=True, exist_ok=True)

TISSUES = ["nose", "sinus", "respiratory airway", "lung parenchyma"]
TISSUE_SHORT = {"nose": "Nose", "sinus": "Sinus",
                "respiratory airway": "Airway", "lung parenchyma": "Lung"}
TISSUE_COLORS = {"nose": "#E41A1C", "sinus": "#377EB8",
                 "respiratory airway": "#4DAF4A", "lung parenchyma": "#984EA3"}

LINEAGES = [
    {"name": "Bcell",      "file": "bcell_reference_20260203.h5ad",
     "l2_col": "cell_type_level_2", "l3_col": "cell_type_L3"},
    {"name": "TNK",        "file": "adata_tnk_scanvi_ref_retrain_v1_2.h5ad",
     "l2_col": "cell_type_L2",       "l3_col": "cell_type_L3"},
    {"name": "Myeloid",    "file": "adata_myeloid_refined_FINAL.h5ad",
     "l2_col": "cell_type_L2",       "l3_col": "cell_type_L3"},
    {"name": "Stromal",    "file": "stromal_reintegrated_scvi_scanvi_v1_3.h5ad",
     "l2_col": "cell_type_L2",       "l3_col": "cell_type_L3"},
    {"name": "Epithelial", "file": "epithelial_scanvi_v2_7_HOTFIX_SELF_final.h5ad",
     "l2_col": "cell_type_manual",   "l3_col": "cell_type_L3"},
]

MIN_CELLS_PER_TISSUE = 10
MIN_MEAN_EXPR = 1.0
LOG2FC_THRESHOLD = 1.0
N_TOP_GENES = 20

# ── Gene Filtering ────────────────────────────────────────────────────────────
def is_blacklisted_gene(gene_name):
    """Remove technical/pseudogenes that inflate tissue specificity."""
    g = str(gene_name).upper()
    if g.startswith("ENSG"):       return True
    if g.startswith("MT-"):        return True
    if g.startswith("MTRNR"):      return True
    if g.startswith("MTATP"):      return True
    if g.startswith("MTCO"):       return True
    if g.startswith("MTND"):       return True
    if g.startswith("MTCY"):       return True
    if re.match(r"^RP[SL]\d", g):  return True  # RPS/RPL
    if re.match(r"^MRP[SL]\d", g): return True  # MRPS/MRPL
    if re.match(r"^AC\d+\.", g):   return True  # unannotated AC
    if re.match(r"^AL\d+\.", g):   return True  # unannotated AL
    if re.match(r"^RP\d+-", g):    return True  # RP11- etc pseudogenes
    if re.match(r"^CT[BDP]-", g):  return True  # unannotated contig
    if re.match(r"^LINC\d", g):    return True  # lincRNA (conservative)
    return False

def clean_cell_type(ct_val):
    """Remove NaN, Unknown, and empty cell type labels."""
    s = str(ct_val).strip()
    if s.lower() in ["nan", "unknown", "undefined", ""]:
        return None
    return s

# ── Main Analysis ─────────────────────────────────────────────────────────────
logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger.info("=" * 70)
logger.info("Tissue-Stratified CSFeatures Analysis v2 (Fixed)")
logger.info("  Min cells/tissue: %d", MIN_CELLS_PER_TISSUE)
logger.info("  Min mean expr: %.1f", MIN_MEAN_EXPR)
logger.info("  Log2FC threshold: %.1f", LOG2FC_THRESHOLD)
logger.info("=" * 70)

all_tissue_markers = []
summary_rows = []

for lin in LINEAGES:
    logger.info("\n%s", "#" * 50)
    logger.info("# %s", lin['name'])
    logger.info("%s", "#" * 50)

    adata_full = sc.read_h5ad(BASE_DATA / lin["file"])
    logger.info("  Loaded: %s", adata_full.shape)

    if "tissue" not in adata_full.obs.columns:
        logger.info("  SKIP: no tissue column")
        continue

    # Apply gene blacklist
    gene_mask = [not is_blacklisted_gene(g) for g in adata_full.var_names]
    adata_full = adata_full[:, gene_mask].copy()
    logger.info("  After gene filter: %d genes (removed %d blacklisted)", adata_full.shape[1], sum(not m for m in gene_mask))

    for level, col in [("L2", lin["l2_col"]), ("L3", lin["l3_col"])]:
        if col not in adata_full.obs.columns:
            logger.info("  SKIP level %s: column %r not found", level, col)
            continue

        # Clean labels
        raw_labels = adata_full.obs[col].apply(clean_cell_type)
        valid_mask = raw_labels.notna()
        adata_valid = adata_full[valid_mask, :].copy()
        adata_valid.obs["clean_label"] = raw_labels[valid_mask].values

        cell_types = sorted(set(adata_valid.obs["clean_label"]))

        n_ct_processed = 0
        for ct in cell_types:
            ct_mask = adata_valid.obs["clean_label"] == ct
            ct_adata = adata_valid[ct_mask, :].copy()

            if ct_adata.n_obs < 30:
                continue

            # Check tissue coverage
            tissue_counts = {}
            for tissue in TISSUES:
                n = (ct_adata.obs["tissue"] == tissue).sum()
                tissue_counts[tissue] = n

            tissues_with_enough = [t for t, n in tissue_counts.items() if n >= MIN_CELLS_PER_TISSUE]
            if len(tissues_with_enough) < 2:
                continue
            n_ct_processed += 1

            # Compute per-tissue mean expression (use .X which is log-norm)
            tissue_means = {}
            for tissue in TISSUES:
                t_mask = ct_adata.obs["tissue"] == tissue
                n = t_mask.sum()
                if n >= MIN_CELLS_PER_TISSUE:
                    if issparse(ct_adata.X):
                        t_expr = np.array(ct_adata[t_mask, :].X.mean(axis=0)).flatten()
                    else:
                        t_expr = ct_adata[t_mask, :].X.mean(axis=0)
                else:
                    t_expr = np.zeros(ct_adata.n_vars)
                tissue_means[tissue] = (t_expr, n)

            genes = ct_adata.var_names.tolist()

            # For each tissue, compute log2FC over other tissues
            for tissue in TISSUES:
                if tissue_counts[tissue] < MIN_CELLS_PER_TISSUE:
                    continue

                other_tissues = [t for t in TISSUES if t != tissue and tissue_counts[t] >= MIN_CELLS_PER_TISSUE]
                if not other_tissues:
                    continue

                # Mean expression in this tissue
                expr_this, n_this = tissue_means[tissue]
                # Mean expression in other tissues (average of means)
                expr_others = np.mean([tissue_means[t][0] for t in other_tissues], axis=0)

                # Pseudo-count of 0.1 for log2FC
                pc = 0.1
                log2fc = np.log2((expr_this + pc) / (expr_others + pc))

                # Expression threshold: gene must be expressed (>MIN_MEAN_EXPR) in this tissue
                expr_threshold_mask = expr_this > MIN_MEAN_EXPR

                # Get top genes with log2FC > threshold
                valid_idx = np.where(expr_threshold_mask & (log2fc > LOG2FC_THRESHOLD))[0]
                top_idx = valid_idx[np.argsort(log2fc[valid_idx])[::-1][:N_TOP_GENES]]

                for rank, idx in enumerate(top_idx):
                    all_tissue_markers.append({
                        "lineage": lin["name"],
                        "level": level,
                        "cell_type": ct,
                        "tissue": tissue,
                        "n_cells_tissue": n_this,
                        "rank": rank + 1,
                        "gene": genes[idx],
                        "log2FC": round(log2fc[idx], 4),
                        "mean_expr_in_tissue": round(expr_this[idx], 4),
                    })

        logger.info("  %s: processed %d cell types", level, n_ct_processed)

# ── Save results ──────────────────────────────────────────────────────────────
tissue_markers_df = pd.DataFrame(all_tissue_markers)
tissue_markers_df.to_csv(OUT_DIR / "tissue_stratified_markers_v2.tsv", sep="\t", index=False)
logger.info("\n  Total tissue-stratified markers: %d", len(tissue_markers_df))

# ── Summary per tissue ────────────────────────────────────────────────────────
logger.info("\n" + "=" * 70)
logger.info("Top tissue-specific markers per tissue (log2FC > 2, rank <= 3):")

for tissue in TISSUES:
    sub = tissue_markers_df[(tissue_markers_df["tissue"] == tissue) &
                            (tissue_markers_df["log2FC"] > 2) &
                            (tissue_markers_df["rank"] <= 3)]
    tissue_top = sub.nlargest(15, "log2FC")
    logger.info("\n  %s:", TISSUE_SHORT.get(tissue, tissue))
    for _, r in tissue_top.iterrows():
        logger.info("    %-12s %-3s %-45s -> %-20s log2FC=%.1f", r['lineage'], r['level'], r['cell_type'], r['gene'], r['log2FC'])

# ── Generate per-cell-type tissue bar charts (for cell types with multi-tissue presence) ──
logger.info("\n" + "=" * 70)
logger.info("Generating tissue-specific marker bar charts …")

# Find cell types present in 3+ tissues
ct_tissue_counts = tissue_markers_df.groupby(["lineage", "level", "cell_type"])["tissue"].nunique()
multi_tissue_cts = ct_tissue_counts[ct_tissue_counts >= 3].reset_index()
logger.info("  Cell types in 3+ tissues: %d", len(multi_tissue_cts))

n_plotted = 0
for _, ct_row in multi_tissue_cts.iterrows():
    if n_plotted >= 16:
        break
    lineage = ct_row["lineage"]
    level = ct_row["level"]
    ct = ct_row["cell_type"]

    sub = tissue_markers_df[(tissue_markers_df["lineage"] == lineage) &
                            (tissue_markers_df["level"] == level) &
                            (tissue_markers_df["cell_type"] == ct)]
    if sub.empty:
        continue

    # Top genes by max log2FC
    top_genes = sub.groupby("gene")["log2FC"].max().nlargest(12).index.tolist()
    sub_top = sub[sub["gene"].isin(top_genes)]

    tissues_present = sorted(sub_top["tissue"].unique())
    if len(tissues_present) < 2:
        continue

    fig, axes = plt.subplots(1, len(tissues_present), figsize=(max(10, len(tissues_present)*3.5), 5),
                             sharey=False)
    if len(tissues_present) == 1:
        axes = [axes]

    for i, tissue in enumerate(tissues_present):
        ax = axes[i]
        t_data = sub_top[sub_top["tissue"] == tissue].nlargest(12, "log2FC")
        colors = [TISSUE_COLORS.get(tissue, "#999999")] * len(t_data)
        ax.barh(range(len(t_data)), t_data["log2FC"].values,
               color=colors, edgecolor="black", linewidth=0.3)
        ax.axvline(x=LOG2FC_THRESHOLD, color="red", linestyle="--", alpha=0.4, linewidth=0.8)
        ax.set_yticks(range(len(t_data)))
        ax.set_yticklabels(t_data["gene"].values, fontsize=7)
        ax.set_title(f"{TISSUE_SHORT.get(tissue, tissue)}\n(n={sub[sub['tissue']==tissue]['n_cells_tissue'].iloc[0]})",
                    fontweight="bold", fontsize=9)
        ax.set_xlabel("log2FC vs other tissues")
        ax.set_xlim(left=0)
        ax.invert_yaxis()
        ax.grid(axis="x", alpha=0.3)

    ct_short = textwrap.shorten(ct, width=45)
    fig.suptitle(f"{lineage} {level} — {ct_short}\nTissue-Specific Markers (log2FC)",
                fontsize=10, fontweight="bold")
    plt.tight_layout()
    safe_ct = ct.replace("/", "_").replace(" ", "_")[:60]
    try:
        fig.savefig(OUT_DIR / f"tissue_markers_v2_{lineage}_{level}_{safe_ct}.pdf",
                   dpi=150, bbox_inches="tight")
    except Exception as e:
        logger.info("  WARN: failed to save %s: %s", safe_ct, e)
    plt.close(fig)
    n_plotted += 1

logger.info("  ✓ %d tissue marker bar charts", n_plotted)

# ── Heatmap: top tissue-specific marker per cell type ──────────────────────────
logger.info("\nGenerating tissue-specific top1 heatmaps …")
for lineage in tissue_markers_df["lineage"].unique():
    for level in ["L2", "L3"]:
        sub = tissue_markers_df[(tissue_markers_df["lineage"] == lineage) &
                                (tissue_markers_df["level"] == level) &
                                (tissue_markers_df["rank"] == 1)]
        if sub.empty:
            continue

        pivot = sub.pivot_table(index="cell_type", columns="tissue",
                                 values="gene", aggfunc="first")
        pivot_log2fc = sub.pivot_table(index="cell_type", columns="tissue",
                                        values="log2FC", aggfunc="first")

        # Filter: keep only cell types with at least 2 tissues
        pivot["n_tissues"] = pivot.notna().sum(axis=1)
        pivot = pivot[pivot["n_tissues"] >= 2].drop(columns=["n_tissues"])
        if pivot.empty:
            continue

        pivot = pivot.sort_index()
        pivot_log2fc = pivot_log2fc.reindex(index=pivot.index, columns=pivot.columns)

        fig, ax = plt.subplots(figsize=(8, max(4, len(pivot) * 0.35)))
        annot = pivot.fillna("").astype(str)
        plot_data = pivot_log2fc.fillna(0)

        sns.heatmap(plot_data, annot=annot, fmt="", cmap="RdBu_r", center=0,
                    linewidths=0.5, linecolor="gray",
                    cbar_kws={"label": "log2FC (Tissue vs Others)"},
                    ax=ax, annot_kws={"fontsize": 6},
                    vmin=-max(abs(plot_data.values.flatten())),
                    vmax=max(abs(plot_data.values.flatten())))
        ax.set_title(f"{lineage} {level} — Top1 Tissue-Specific Marker\n(log2FC, min_cells={MIN_CELLS_PER_TISSUE})",
                    fontsize=10, fontweight="bold")
        plt.xticks(rotation=30, ha="right", fontsize=8)
        plt.yticks(fontsize=7)
        plt.tight_layout()
        fig.savefig(OUT_DIR / f"tissue_top1_heatmap_v2_{lineage}_{level}.pdf", dpi=150, bbox_inches="tight")
        plt.close(fig)
        logger.info("  ✓ tissue_top1_heatmap_v2_%s_%s.pdf (%d cell types)", lineage, level, len(pivot))

logger.info("\n%s", "=" * 70)
logger.info("Output: %s", OUT_DIR)
logger.info("DONE")
