#!/usr/bin/env python3
"""
CSFeatures Tissue-Stratified Analysis — 2026-06-09
====================================================
Re-runs CSFeatures per tissue to identify tissue-specific markers.
For key cell types present in multiple tissues, compares EI rankings
across tissues to find tissue-specific vs shared markers.

Uses a lighter approach: compute per-tissue mean expression + specificity
rather than full CSFeatures re-run (which would take hours).
"""

import scanpy as sc
import pandas as pd
import numpy as np
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
import warnings, os, textwrap
from scipy.sparse import issparse

warnings.filterwarnings("ignore")
sns.set_theme(style="white", context="paper", font_scale=0.85)

# ── Paths ────────────────────────────────────────────────────────────────────
BASE_DATA = Path("/home/h2048/data/core20260322")
CSF_BASE = Path("/home/h2048/CSFeatures/output_lineages")
MILO_DIR = Path("/home/h2048/data/py/20260608/cross_lineage_milopy_synthesis")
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

MAX_CELLS = 500
N_TOP_GENES = 30

# ── Load CSFeatures global results for cross-reference ────────────────────────
global_summary = pd.read_csv(CSF_BASE / "_global_summary.csv")

# Load milo and cell counts
milo_contrasts = pd.read_csv(MILO_DIR / "cross_lineage_all_contrasts.tsv", sep="\t")
cell_counts = pd.read_csv(MILO_DIR / "cross_lineage_cell_counts_L1_L2_L3.tsv", sep="\t")

# ── Per-tissue expression specificity ─────────────────────────────────────────
print("=" * 70)
print("Tissue-Stratified CSFeatures Analysis")
print("=" * 70)

all_tissue_markers = []
tissue_specificity_rows = []

for lin in LINEAGES:
    print(f"\n{'#' * 50}")
    print(f"# {lin['name']}")
    print(f"{'#' * 50}")

    adata_full = sc.read_h5ad(BASE_DATA / lin["file"])
    print(f"  Loaded: {adata_full.shape}")

    if "tissue" not in adata_full.obs.columns:
        print("  SKIP: no tissue column")
        continue

    # For each level (L2, L3), for each cell type, compute per-tissue mean expression
    for level, col in [("L2", lin["l2_col"]), ("L3", lin["l3_col"])]:
        if col not in adata_full.obs.columns:
            continue

        # Get valid cell types
        adata_valid = adata_full[adata_full.obs[col].notna()].copy()
        cell_types = sorted(adata_valid.obs[col].unique())

        for ct in cell_types:
            ct_mask = adata_valid.obs[col] == ct
            ct_adata = adata_valid[ct_mask, :].copy()

            if ct_adata.n_obs < 30:
                continue

            # Per-tissue mean expression
            tissue_means = {}
            tissue_n = {}
            for tissue in TISSUES:
                t_mask = ct_adata.obs["tissue"] == tissue
                if t_mask.sum() >= 5:
                    if issparse(ct_adata.X):
                        t_expr = np.array(ct_adata[t_mask, :].X.mean(axis=0)).flatten()
                    else:
                        t_expr = ct_adata[t_mask, :].X.mean(axis=0)
                    tissue_means[tissue] = t_expr
                    tissue_n[tissue] = t_mask.sum()

            if len(tissue_means) < 2:
                continue

            # For each gene, compute tissue specificity score
            # = max(per-tissue fold change over mean of other tissues)
            genes = ct_adata.var_names.tolist()
            n_genes = len(genes)

            for tissue in tissue_means:
                other_tissues = [t for t in tissue_means if t != tissue]
                if not other_tissues:
                    continue

                mean_other = np.mean([tissue_means[t] for t in other_tissues], axis=0)
                fc = np.divide(tissue_means[tissue] + 0.01, mean_other + 0.01,
                              out=np.ones(n_genes), where=(mean_other + 0.01) > 0)

                # Get top genes for this tissue
                top_idx = np.argsort(fc)[::-1][:N_TOP_GENES]
                for rank, idx in enumerate(top_idx):
                    all_tissue_markers.append({
                        "lineage": lin["name"],
                        "level": level,
                        "cell_type": ct,
                        "tissue": tissue,
                        "n_cells_tissue": tissue_n[tissue],
                        "rank": rank + 1,
                        "gene": genes[idx],
                        "fc_over_other": round(fc[idx], 4),
                        "mean_expr_in_tissue": round(tissue_means[tissue][idx], 6),
                    })

                # Tissue specificity: compare top genes across tissues
                tissue_genes = {genes[idx] for idx in np.argsort(fc)[::-1][:10]}
                for t2 in tissue_means:
                    if t2 == tissue:
                        continue
                    other_fc = np.divide(tissue_means[t2] + 0.01, mean_other + 0.01,
                                        out=np.ones(n_genes), where=(mean_other + 0.01) > 0)
                    other_top = {genes[idx] for idx in np.argsort(other_fc)[::-1][:10]}
                    shared = tissue_genes & other_top
                    tissue_specificity_rows.append({
                        "lineage": lin["name"],
                        "level": level,
                        "cell_type": ct,
                        "tissue_a": tissue,
                        "tissue_b": t2,
                        "n_shared_top10": len(shared),
                        "shared_genes": ",".join(sorted(shared)[:5]) if shared else "",
                    })

# ── Save results ──────────────────────────────────────────────────────────────
tissue_markers_df = pd.DataFrame(all_tissue_markers)
tissue_markers_df.to_csv(OUT_DIR / "tissue_stratified_markers.tsv", sep="\t", index=False)

tissue_spec_df = pd.DataFrame(tissue_specificity_rows)
tissue_spec_df.to_csv(OUT_DIR / "tissue_specificity_overlap.tsv", sep="\t", index=False)

print(f"\n  Tissue-stratified markers: {len(tissue_markers_df)} rows")
print(f"  Tissue specificity overlap: {len(tissue_spec_df)} rows")

# ── Cross-reference with Milo ─────────────────────────────────────────────────
print("\n" + "=" * 70)
print("Tissue × Milo cross-reference …")

# For cell types with Milo results, compare tissue-specific markers vs Milo DA
crossref_rows = []
for _, row in milo_contrasts.iterrows():
    lineage_milo = row["lineage"]
    level_milo = row["level"]
    ct_milo = row["cell_type"]
    tissue_case = row["tissue_case"]
    tissue_control = row["tissue_control"]
    n_sig = row["n_sig_spatialfdr"]

    # Find matching tissue-stratified markers
    # First, find the CSFeatures lineage name
    cs_lineage = lineage_milo.replace("_", "").replace(" ", "")
    # Fix known mappings
    lineage_map = {"B_cell": "Bcell", "TNK": "TNK", "Myeloid": "Myeloid",
                   "Stromal": "Stromal", "Epithelial": "Epithelial",
                   "Endothelial": "Stromal", "Fibroblast": "Stromal",
                   "SMC_Pericyte": "Stromal"}

    cs_matched_name = lineage_map.get(lineage_milo, cs_lineage)

    # Match cell type
    ct_normalized = ct_milo.replace("_", " ").lower().strip()
    tissue_match = tissue_markers_df[
        (tissue_markers_df["lineage"] == cs_matched_name) &
        (tissue_markers_df["level"] == level_milo) &
        (tissue_markers_df["tissue"] == tissue_case)
    ]
    ct_matched = tissue_match[
        tissue_match["cell_type"].str.replace("_", " ").str.lower().str.strip() == ct_normalized
    ]

    if len(ct_matched) > 0:
        top5_genes = set(ct_matched.nsmallest(5, "rank")["gene"].tolist())
        crossref_rows.append({
            "lineage": lineage_milo, "cs_lineage": cs_matched_name,
            "level": level_milo, "cell_type": ct_milo,
            "tissue_case": tissue_case, "tissue_control": tissue_control,
            "n_milo_sig": n_sig,
            "n_tissue_markers_found": len(ct_matched),
            "top5_tissue_specific_markers": ",".join(sorted(top5_genes)),
        })

crossref_df = pd.DataFrame(crossref_rows)
crossref_df.to_csv(OUT_DIR / "tissue_milo_crossref.tsv", sep="\t", index=False)
print(f"  Tissue-Milo cross-ref: {len(crossref_df)} rows")

# ── Visualizations ────────────────────────────────────────────────────────────
print("\n" + "=" * 70)
print("Generating tissue-stratified visualizations …")

# 1. Per-lineage: top tissue-specific marker heatmap
for lineage in tissue_markers_df["lineage"].unique():
    for level in ["L2", "L3"]:
        sub = tissue_markers_df[(tissue_markers_df["lineage"] == lineage) &
                                (tissue_markers_df["level"] == level) &
                                (tissue_markers_df["rank"] <= 5)]
        if sub.empty:
            continue

        # Pivot: (cell_type, tissue) → top genes
        # Show top1 per tissue per cell type
        top1 = sub[sub["rank"] == 1].copy()
        if top1.empty:
            continue

        pivot = top1.pivot_table(index="cell_type", columns="tissue",
                                  values="gene", aggfunc="first")
        pivot_fc = top1.pivot_table(index="cell_type", columns="tissue",
                                     values="fc_over_other", aggfunc="first")

        # Sort cell types
        n_tissues = pivot.notna().sum(axis=1)
        pivot["n_tissues"] = n_tissues
        pivot = pivot.sort_values("n_tissues", ascending=False)
        pivot = pivot.drop(columns=["n_tissues"])

        fig, ax = plt.subplots(figsize=(8, max(4, len(pivot) * 0.3)))
        # Create annotation matrix
        annot = pivot.fillna("").astype(str)
        # Create numeric matrix for coloring (use fc)
        for col in TISSUES:
            if col not in pivot_fc.columns:
                pivot_fc[col] = np.nan
        numeric = pivot_fc.reindex(index=pivot.index, columns=[t for t in TISSUES if t in pivot.columns])
        numeric_log = np.log2(numeric.fillna(0) + 0.1)

        sns.heatmap(numeric_log, annot=annot, fmt="", cmap="RdBu_r", center=0,
                    linewidths=0.5, linecolor="gray",
                    cbar_kws={"label": "log2(FC+0.1) Tissue vs Others"},
                    ax=ax, annot_kws={"fontsize": 6})
        ax.set_title(f"{lineage} {level} — Top1 Tissue-Specific Marker per Cell Type",
                     fontsize=11, fontweight="bold")
        plt.xticks(rotation=30, ha="right", fontsize=8)
        plt.yticks(fontsize=7)
        plt.tight_layout()
        fig.savefig(OUT_DIR / f"tissue_top1_heatmap_{lineage}_{level}.pdf", dpi=150, bbox_inches="tight")
        plt.close(fig)
        print(f"  ✓ tissue_top1_heatmap_{lineage}_{level}.pdf ({len(pivot)} cell types)")

# 2. Tissue specificity overlap distribution
fig, ax = plt.subplots(figsize=(8, 5))
overlap_counts = tissue_spec_df.groupby("n_shared_top10").size()
ax.bar(overlap_counts.index, overlap_counts.values, color="#377EB8", edgecolor="black", linewidth=0.5)
ax.set_xlabel("Number of Shared Top-10 Genes Between Tissue Pairs", fontsize=11)
ax.set_ylabel("Number of Tissue Pairs", fontsize=11)
ax.set_title("Tissue Marker Sharing Between Tissue Pairs\n(Low = tissue-specific, High = shared)", fontweight="bold")
ax.grid(axis="y", alpha=0.3)
# Add annotation for interpretation
ax.axvline(x=2.5, color="red", linestyle="--", alpha=0.5, linewidth=1)
ax.text(2.7, ax.get_ylim()[1] * 0.9, "← Tissue-specific", color="red", fontsize=8, ha="left")
ax.text(2.3, ax.get_ylim()[1] * 0.9, "Shared →", color="red", fontsize=8, ha="right")
plt.tight_layout()
fig.savefig(OUT_DIR / "tissue_marker_sharing.pdf", dpi=150, bbox_inches="tight")
plt.close(fig)
print(f"  ✓ tissue_marker_sharing.pdf")

# 3. Per cell type: FC bar charts for top 5 tissue-specific genes
# Select cell types with Milo significance
if len(crossref_df) > 0:
    significant_cts = crossref_df[crossref_df["n_milo_sig"] > 0].drop_duplicates(
        subset=["cs_lineage", "level", "cell_type"])

    for _, sig_row in significant_cts.head(12).iterrows():
        lineage = sig_row["cs_lineage"]
        level = sig_row["level"]
        ct = sig_row["cell_type"]

        sub = tissue_markers_df[
            (tissue_markers_df["lineage"] == lineage) &
            (tissue_markers_df["level"] == level) &
            (tissue_markers_df["cell_type"].str.replace("_", " ").str.lower() ==
             ct.replace("_", " ").lower())
        ]
        if sub.empty:
            continue

        # Get top genes ranked by max FC across tissues
        top_genes = sub.groupby("gene")["fc_over_other"].max().nlargest(15).index.tolist()
        sub_top = sub[sub["gene"].isin(top_genes)]

        fig, axes = plt.subplots(1, len(sub_top["tissue"].unique()), figsize=(14, 4),
                                 sharey=True)
        if len(sub_top["tissue"].unique()) == 1:
            axes = [axes]

        for i, tissue in enumerate(sorted(sub_top["tissue"].unique())):
            ax = axes[i]
            tissue_data = sub_top[sub_top["tissue"] == tissue].nlargest(15, "fc_over_other")
            colors = [TISSUE_COLORS.get(tissue, "#999999")] * len(tissue_data)
            ax.barh(range(len(tissue_data)), tissue_data["fc_over_other"].values,
                   color=colors, edgecolor="black", linewidth=0.3)
            ax.set_yticks(range(len(tissue_data)))
            ax.set_yticklabels(tissue_data["gene"].values, fontsize=7)
            ax.set_title(f"{TISSUE_SHORT.get(tissue, tissue)}", fontweight="bold", fontsize=10)
            ax.set_xlabel("FC vs other tissues")
            ax.invert_yaxis()
            ax.grid(axis="x", alpha=0.3)

        ct_short = textwrap.shorten(ct, width=40)
        fig.suptitle(f"{lineage} {level} — {ct_short}\nTissue-Specific Markers (Milo-significant)",
                    fontsize=11, fontweight="bold")
        plt.tight_layout()
        safe_ct = ct.replace("/", "_").replace(" ", "_")[:50]
        fig.savefig(OUT_DIR / f"tissue_markers_{lineage}_{level}_{safe_ct}.pdf",
                   dpi=150, bbox_inches="tight")
        plt.close(fig)
    print(f"  ✓ {min(12, len(significant_cts))} tissue marker bar charts")

# ── Summary ───────────────────────────────────────────────────────────────────
print("\n" + "=" * 70)
print("Key tissue-specific findings:")

# Most tissue-specific genes per tissue
for tissue in TISSUES:
    tissue_sub = tissue_markers_df[tissue_markers_df["tissue"] == tissue]
    if tissue_sub.empty:
        continue
    top = tissue_sub.nlargest(10, "fc_over_other")
    print(f"\n  {TISSUE_SHORT.get(tissue, tissue)} — Top tissue-specific markers:")
    for _, r in top.iterrows():
        print(f"    {r['lineage']:12s} {r['level']:3s} {r['cell_type']:40s} "
              f"→ {r['gene']:15s} (FC={r['fc_over_other']:.1f})")

print(f"\n{'=' * 70}")
print(f"Output: {OUT_DIR}")
print("DONE")
