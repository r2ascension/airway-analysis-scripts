#!/usr/bin/env python3
"""
CSFeatures Cross-Analysis — 2026-06-09
========================================
1. Load CSFeatures EI results (5 lineages × L2/L3)
2. Cross-reference with Milo DA results
3. Cross-reference with cell composition data
4. Cross-reference with DEG results (where available)
5. Per-tissue expression specificity analysis
6. Generate visualizations (heatmaps, scatter, bar charts)
"""

import pandas as pd
import numpy as np
from pathlib import Path
import logging
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.colors import LinearSegmentedColormap
import seaborn as sns
import warnings
import textwrap

logger = logging.getLogger(__name__)
warnings.filterwarnings("ignore", category=FutureWarning)
sns.set_theme(style="white", context="paper", font_scale=0.9)

# ── Paths ────────────────────────────────────────────────────────────────────
CSF_BASE = Path("/home/h2048/CSFeatures/output_lineages")
MILO_DIR = Path("/home/h2048/data/py/20260608/cross_lineage_milopy_synthesis")
DEG_FILE = Path("/home/h2048/data/py/0523/upper_lower_airway_reproduction_20260523/ppi_ready_deg_L3.tsv")
DEG_NSIG = Path("/home/h2048/data/py/0523/upper_lower_airway_reproduction_20260523/deg_l3_nsig_matrix.tsv")
OUT_DIR = Path("/home/h2048/data/py/20260609/csfeatures_cross_analysis")
OUT_DIR.mkdir(parents=True, exist_ok=True)

TISSUE_ORDER = ["nose", "sinus", "respiratory airway", "lung parenchyma"]
TISSUE_COLORS = {"nose": "#E41A1C", "sinus": "#377EB8",
                 "respiratory airway": "#4DAF4A", "lung parenchyma": "#984EA3"}

# ── Load Data ─────────────────────────────────────────────────────────────────
logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger.info("=" * 70)
logger.info("Loading CSFeatures data …")

global_summary = pd.read_csv(CSF_BASE / "_global_summary.csv")
logger.info("  CSFeatures global: %d cell types", len(global_summary))

# Load all per-celltype EI data
all_ei = {}
for lin_dir in sorted(CSF_BASE.iterdir()):
    if not lin_dir.is_dir() or lin_dir.name.startswith("_"):
        continue
    lineage = lin_dir.name
    all_ei[lineage] = {}
    for level_dir in sorted(lin_dir.iterdir()):
        if not level_dir.is_dir():
            continue
        level = level_dir.name  # L2 or L3
        all_ei[lineage][level] = {}
        for f in sorted(level_dir.glob("*_EI.csv")):
            ct_name = f.stem.replace("_EI", "")
            df = pd.read_csv(f, index_col=0)
            all_ei[lineage][level][ct_name] = df

ei_count = sum(len(v) for lin in all_ei.values() for v in lin.values())
logger.info("  Loaded EI data: %d cell-level files", ei_count)

# ── Load Milo ──
logger.info("")
logger.info("Loading Milo cross-lineage data …")
milo_contrasts = pd.read_csv(MILO_DIR / "cross_lineage_all_contrasts.tsv", sep="\t")
milo_summary = pd.read_csv(MILO_DIR / "cross_lineage_summary.tsv", sep="\t")
milo_tissue = pd.read_csv(MILO_DIR / "cross_lineage_tissue_aggregates.tsv", sep="\t")
cell_counts = pd.read_csv(MILO_DIR / "cross_lineage_cell_counts_L1_L2_L3.tsv", sep="\t")
cell_props = pd.read_csv(MILO_DIR / "cross_lineage_cell_composition_props.tsv", sep="\t")
logger.info("  Milo contrasts: %d, tissues: %d", len(milo_contrasts), milo_tissue['tissue'].nunique())

# ── Load DEG ──
logger.info("")
logger.info("Loading DEG data …")
deg_data = None
deg_nsig = None
if DEG_FILE.exists():
    deg_data = pd.read_csv(DEG_FILE, sep="\t")
    logger.info("  DEG L3: %d rows, %d cell types", len(deg_data), deg_data['cell_type'].nunique())
if DEG_NSIG.exists():
    deg_nsig = pd.read_csv(DEG_NSIG, sep="\t", index_col=0)
    logger.info("  DEG nsig matrix: %s", deg_nsig.shape)

# ── Helper Functions ──────────────────────────────────────────────────────────

def get_top_markers(lineage, level, cell_type, n=10):
    """Get top N markers by EI for a cell type."""
    try:
        df = all_ei[lineage][level].get(cell_type)
        if df is not None and len(df) > 0:
            return df.head(n)
    except KeyError:
        pass
    return pd.DataFrame()

def match_ct_name(cs_name, milo_ct_list):
    """Fuzzy match CSFeatures cell type name to Milo cell type names."""
    cs_normalized = cs_name.replace("_", " ").lower().strip()
    for mt in milo_ct_list:
        mt_normalized = mt.replace("_", " ").lower().strip()
        if cs_normalized == mt_normalized:
            return mt
    # Try substring match
    for mt in milo_ct_list:
        mt_normalized = mt.replace("_", " ").lower().strip()
        if cs_normalized in mt_normalized or mt_normalized in cs_normalized:
            return mt
    return None

# ── 1. Per-Lineage Top Marker Heatmaps ────────────────────────────────────────
logger.info("")
logger.info("=" * 70)
logger.info("1. Generating per-lineage top marker heatmaps …")

for lineage in sorted(all_ei.keys()):
    for level in ["L2", "L3"]:
        if level not in all_ei[lineage]:
            continue
        ct_data = all_ei[lineage][level]
        if not ct_data:
            continue

        # Collect top N markers per cell type
        n_top = 5
        top_markers = {}
        for ct, df in sorted(ct_data.items()):
            top = df.head(n_top)
            for gene in top["Features"]:
                ei_val = top[top["Features"] == gene]["EI"].values[0]
                top_markers[(ct, gene)] = ei_val

        if len(top_markers) < 3:
            continue

        # Pivot to matrix
        marker_df = pd.DataFrame([
            {"cell_type": ct, "gene": gene, "EI": ei}
            for (ct, gene), ei in top_markers.items()
        ])
        pivot = marker_df.pivot_table(index="gene", columns="cell_type", values="EI", aggfunc="first")

        # Sort columns by max EI
        col_order = pivot.max().sort_values(ascending=False).index.tolist()
        pivot = pivot[col_order]

        fig, ax = plt.subplots(figsize=(max(8, len(col_order) * 0.6), max(5, len(pivot) * 0.3)))
        mask = pivot.isna()

        # Log scale for EI
        ei_log = np.log1p(pivot.fillna(0))

        sns.heatmap(ei_log, annot=pivot.round(3), fmt=".3f",
                    cmap="YlOrRd", mask=mask,
                    linewidths=0.5, linecolor="gray", cbar_kws={"label": "log1p(EI)"},
                    ax=ax, annot_kws={"fontsize": 7})
        ax.set_title(f"{lineage} — {level} Top {n_top} Markers by EI", fontsize=13, fontweight="bold")
        ax.set_xlabel("")
        ax.set_ylabel("")
        plt.xticks(rotation=45, ha="right", fontsize=8)
        plt.yticks(fontsize=7)
        plt.tight_layout()
        fname = OUT_DIR / f"heatmap_top{n_top}_{lineage}_{level}.pdf"
        fig.savefig(fname, dpi=150, bbox_inches="tight")
        plt.close(fig)
        logger.info("  ✓ %s", fname.name)

# ── 2. Milo DA ↔ CSFeatures Concordance ──────────────────────────────────────
logger.info("")
logger.info("=" * 70)
logger.info("2. Milo DA ↔ CSFeatures concordance analysis …")

concordance_rows = []
for _, row in milo_contrasts.iterrows():
    lineage = row["lineage"]
    level = row["level"]
    cell_type = row["cell_type"]
    tissue_case = row["tissue_case"]
    tissue_control = row["tissue_control"]
    n_sig = row["n_sig_spatialfdr"]
    n_nhoods = row["n_nhoods"]
    frac_sig = n_sig / max(n_nhoods, 1)

    # Get CSFeatures top markers
    if lineage in all_ei and level in all_ei[lineage]:
        ct_matched = match_ct_name(cell_type, list(all_ei[lineage][level].keys()))
        if ct_matched:
            top5 = get_top_markers(lineage, level, ct_matched, n=5)
            top5_genes = set(top5["Features"].tolist()) if len(top5) > 0 else set()
            top20 = get_top_markers(lineage, level, ct_matched, n=20)
            top20_genes = set(top20["Features"].tolist()) if len(top20) > 0 else set()

            concordance_rows.append({
                "lineage": lineage, "level": level, "cell_type": cell_type,
                "cs_cell_type": ct_matched,
                "tissue_case": tissue_case, "tissue_control": tissue_control,
                "n_sig": n_sig, "n_nhoods": n_nhoods,
                "frac_sig": round(frac_sig, 4),
                "cs_top1": top5["Features"].iloc[0] if len(top5) > 0 else "",
                "cs_top1_EI": round(top5["EI"].iloc[0], 6) if len(top5) > 0 else np.nan,
                "cs_top5": ",".join(top5_genes),
                "has_cs_data": len(top5_genes) > 0,
            })

concordance_df = pd.DataFrame(concordance_rows)
concordance_df.to_csv(OUT_DIR / "milo_csfeatures_concordance.tsv", sep="\t", index=False)
logger.info("  Concordance table: %d rows", len(concordance_df))

# Scatter: Milo frac_sig vs CSFeatures top1_EI
valid = concordance_df[concordance_df["cs_top1_EI"].notna() & (concordance_df["cs_top1_EI"] > 0)]
if len(valid) > 5:
    fig, ax = plt.subplots(figsize=(8, 6))
    for tissue in TISSUE_ORDER:
        mask = valid["tissue_case"] == tissue
        ax.scatter(valid.loc[mask, "cs_top1_EI"], valid.loc[mask, "frac_sig"],
                  c=TISSUE_COLORS[tissue], label=tissue, alpha=0.6, s=40, edgecolors="k", linewidth=0.3)
    ax.set_xlabel("CSFeatures Top1 EI (specificity)", fontsize=11)
    ax.set_ylabel("Milo fraction significant nhoods", fontsize=11)
    ax.set_title("Marker Specificity vs Tissue Abundance Shift\n(per cell-type × tissue contrast)", fontsize=12, fontweight="bold")
    ax.legend(title="Case Tissue", fontsize=8, title_fontsize=9)
    ax.set_xscale("log")
    ax.grid(True, alpha=0.3)
    plt.tight_layout()
    fig.savefig(OUT_DIR / "milo_vs_csfeatures_scatter.pdf", dpi=150, bbox_inches="tight")
    plt.close(fig)
    logger.info("  ✓ milo_vs_csfeatures_scatter.pdf (%d points)", len(valid))

# ── 3. DEG ↔ CSFeatures Overlap ──────────────────────────────────────────────
logger.info("")
logger.info("=" * 70)
logger.info("3. DEG ↔ CSFeatures overlap analysis …")

if deg_data is not None:
    deg_overlap_rows = []
    for (ct, contrast), grp in deg_data.groupby(["cell_type", "contrast"]):
        # Significantly up in case tissue
        sig_up = grp[(grp["padj"] < 0.05) & (grp["direction_resolved"] == "up")]
        sig_down = grp[(grp["padj"] < 0.05) & (grp["direction_resolved"] == "down")]
        sig_all = set(grp[grp["padj"] < 0.05]["gene_symbol"].unique())

        # Try to match cell type to CSFeatures
        found_match = False
        for lineage in all_ei:
            for level in ["L2", "L3"]:
                if level not in all_ei[lineage]:
                    continue
                ct_matched = match_ct_name(ct, list(all_ei[lineage][level].keys()))
                if ct_matched:
                    top20 = get_top_markers(lineage, level, ct_matched, n=20)
                    top50 = get_top_markers(lineage, level, ct_matched, n=50)
                    top20_set = set(top20["Features"].tolist()) if len(top20) > 0 else set()
                    top50_set = set(top50["Features"].tolist()) if len(top50) > 0 else set()

                    overlap_top20 = top20_set & sig_all
                    overlap_top50 = top50_set & sig_all

                    deg_overlap_rows.append({
                        "lineage": lineage, "level": level,
                        "cell_type": ct, "cs_cell_type": ct_matched,
                        "contrast": contrast,
                        "n_deg_sig": len(sig_all),
                        "n_cs_top20": len(top20_set),
                        "n_cs_top50": len(top50_set),
                        "overlap_top20": len(overlap_top20),
                        "overlap_top50": len(overlap_top50),
                        "overlap_genes_top20": ",".join(sorted(overlap_top20)[:10]),
                        "overlap_genes_top50": ",".join(sorted(overlap_top50)[:20]),
                    })
                    found_match = True
                    break  # Stop searching levels for this lineage
            if found_match:
                break  # Stop searching lineages once matched

    deg_overlap_df = pd.DataFrame(deg_overlap_rows)
    deg_overlap_df.to_csv(OUT_DIR / "deg_csfeatures_overlap.tsv", sep="\t", index=False)
    logger.info("  DEG-CSFeatures overlap table: %d rows", len(deg_overlap_df))

    # Summary bar chart
    if len(deg_overlap_df) > 0:
        summary = deg_overlap_df.groupby("level").agg(
            total_deg=("n_deg_sig", "sum"),
            total_overlap20=("overlap_top20", "sum"),
            total_overlap50=("overlap_top50", "sum"),
            n_contrasts=("contrast", "nunique"),
        ).reset_index()

        fig, axes = plt.subplots(1, 2, figsize=(14, 5))
        for i, overlap_col in enumerate(["total_overlap20", "total_overlap50"]):
            ax = axes[i]
            x = np.arange(len(summary))
            w = 0.35
            ax.bar(x - w/2, summary["total_deg"], w, label="DEG Significant", color="#377EB8", alpha=0.8)
            ax.bar(x + w/2, summary[overlap_col], w, label=f"CSFeatures Overlap (top{20 if '20' in overlap_col else 50})",
                   color="#E41A1C", alpha=0.8)
            ax.set_xticks(x)
            ax.set_xticklabels(summary["level"])
            ax.set_ylabel("Gene Count")
            ax.set_title(f"CSFeatures Top {20 if '20' in overlap_col else 50}\nvs DEG Overlap")
            ax.legend(fontsize=8)
            ax.grid(axis="y", alpha=0.3)
        fig.suptitle("CSFeatures Marker Specificity vs DEG Cross-Validation", fontsize=13, fontweight="bold")
        plt.tight_layout()
        fig.savefig(OUT_DIR / "deg_csfeatures_overlap_bar.pdf", dpi=150, bbox_inches="tight")
        plt.close(fig)
        logger.info("  ✓ deg_csfeatures_overlap_bar.pdf")

# ── 4. Tissue-Specific Expression Analysis ────────────────────────────────────
logger.info("")
logger.info("=" * 70)
logger.info("4. Cell-type × Tissue composition analysis for CSFeatures context …")

# Merge CSFeatures top1 EI with cell proportion data
tissue_spec_rows = []
for _, row in cell_props.iterrows():
    lineage = row["lineage"]
    level = row["level"]
    cell_type = row["cell_type"]
    tissue = row["tissue"]
    frac = row["frac_of_celltype"]

    # Find matching CSFeatures data
    if lineage in all_ei and level in all_ei[lineage]:
        ct_matched = match_ct_name(cell_type, list(all_ei[lineage][level].keys()))
        if ct_matched:
            top3 = get_top_markers(lineage, level, ct_matched, n=3)
            tissue_spec_rows.append({
                "lineage": lineage, "level": level,
                "cell_type": cell_type, "cs_cell_type": ct_matched,
                "tissue": tissue, "frac_of_celltype": frac,
                "cs_top1": top3["Features"].iloc[0] if len(top3) > 0 else "",
                "cs_top1_EI": round(top3["EI"].iloc[0], 6) if len(top3) > 0 else np.nan,
                "cs_top3": ",".join(top3["Features"].tolist()) if len(top3) > 0 else "",
            })

tissue_spec_df = pd.DataFrame(tissue_spec_rows)
tissue_spec_df.to_csv(OUT_DIR / "tissue_specificity_csfeatures.tsv", sep="\t", index=False)
logger.info("  Tissue-specificity table: %d rows", len(tissue_spec_df))

# Tissue enrichment of CSFeatures top cell types
# For each cell type, find which tissue dominates and check if CSFeatures top EI reflects it
if len(tissue_spec_df) > 0:
    # Pivot: fraction per tissue per cell type
    frac_pivot = tissue_spec_df.pivot_table(
        index=["lineage", "level", "cell_type"],
        columns="tissue", values="frac_of_celltype", fill_value=0
    )
    # Determine dominant tissue (use tissue columns only)
    tissue_cols = [c for c in frac_pivot.columns if c in TISSUE_ORDER]
    frac_pivot["dominant_tissue"] = frac_pivot[tissue_cols].idxmax(axis=1)
    frac_pivot["dominant_frac"] = frac_pivot[tissue_cols].max(axis=1)

    # Add CSFeatures top1 EI
    ei_map = tissue_spec_df.groupby(["lineage", "level", "cell_type"])["cs_top1_EI"].first()
    frac_pivot["cs_top1_EI"] = ei_map

    # Save
    frac_pivot.to_csv(OUT_DIR / "celltype_tissue_dominance.tsv", sep="\t")

    # Bar chart: EI vs tissue dominance
    dom_counts = frac_pivot.groupby("dominant_tissue").agg(
        n_types=("dominant_frac", "count"),
        mean_ei=("cs_top1_EI", "mean"),
        median_ei=("cs_top1_EI", "median"),
    ).reset_index()

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    # Left: count of cell types dominated by each tissue
    colors = [TISSUE_COLORS.get(t, "#999999") for t in dom_counts["dominant_tissue"]]
    axes[0].bar(range(len(dom_counts)), dom_counts["n_types"], color=colors, edgecolor="black", linewidth=0.5)
    axes[0].set_xticks(range(len(dom_counts)))
    axes[0].set_xticklabels(dom_counts["dominant_tissue"], rotation=30, ha="right", fontsize=9)
    axes[0].set_ylabel("Number of Cell Types")
    axes[0].set_title("Cell Types Dominated by Each Tissue", fontweight="bold")
    axes[0].grid(axis="y", alpha=0.3)

    # Right: mean CSFeatures EI for cell types dominated by each tissue
    axes[1].bar(range(len(dom_counts)), dom_counts["mean_ei"], color=colors, edgecolor="black", linewidth=0.5)
    axes[1].set_xticks(range(len(dom_counts)))
    axes[1].set_xticklabels(dom_counts["dominant_tissue"], rotation=30, ha="right", fontsize=9)
    axes[1].set_ylabel("Mean CSFeatures Top1 EI")
    axes[1].set_title("Mean Marker Specificity by Dominant Tissue", fontweight="bold")
    axes[1].grid(axis="y", alpha=0.3)

    fig.suptitle("Tissue Dominance vs Marker Specificity", fontsize=13, fontweight="bold")
    plt.tight_layout()
    fig.savefig(OUT_DIR / "tissue_dominance_vs_ei.pdf", dpi=150, bbox_inches="tight")
    plt.close(fig)
    logger.info("  ✓ tissue_dominance_vs_ei.pdf")

# ── 5. Summary Bar Charts ─────────────────────────────────────────────────────
logger.info("")
logger.info("=" * 70)
logger.info("5. Generating summary visualizations …")

# 5a. Top marker EI distribution per lineage
fig, axes = plt.subplots(2, 3, figsize=(18, 10))
axes = axes.flatten()
for i, lineage in enumerate(sorted(all_ei.keys())):
    ax = axes[i]
    ei_vals = []
    labels = []
    colors_list = []
    for level in ["L2", "L3"]:
        if level not in all_ei[lineage]:
            continue
        for ct, df in all_ei[lineage][level].items():
            if len(df) > 0:
                ei_vals.append(df["EI"].iloc[0])
                labels.append(f"{ct} ({level})")
                colors_list.append("#E41A1C" if level == "L2" else "#377EB8")

    if ei_vals:
        # Sort by EI
        sorted_idx = np.argsort(ei_vals)[::-1][:20]  # top 20
        ei_arr = np.array(ei_vals)[sorted_idx]
        colors_arr = np.array(colors_list)[sorted_idx]
        labels_arr = np.array(labels)[sorted_idx]

        bars = ax.barh(range(len(ei_arr)), ei_arr, color=colors_arr, edgecolor="black", linewidth=0.3)
        ax.set_yticks(range(len(ei_arr)))
        ax.set_yticklabels([textwrap.shorten(l, width=35) for l in labels_arr], fontsize=7)
        ax.set_xlabel("Top1 EI")
        ax.set_title(f"{lineage} — Top Marker EI per Cell Type", fontweight="bold", fontsize=11)
        ax.grid(axis="x", alpha=0.3)
        ax.invert_yaxis()
        # Legend
        from matplotlib.patches import Patch
        legend_elements = [Patch(facecolor="#E41A1C", label="L2"), Patch(facecolor="#377EB8", label="L3")]
        ax.legend(handles=legend_elements, fontsize=8, loc="lower right")

# Hide extra subplots
for j in range(len(all_ei), len(axes)):
    axes[j].set_visible(False)

plt.tight_layout()
fig.savefig(OUT_DIR / "top_ei_distribution_per_lineage.pdf", dpi=150, bbox_inches="tight")
plt.close(fig)
logger.info("  ✓ top_ei_distribution_per_lineage.pdf")

# 5b. Milo significance vs CSFeatures per lineage
fig, ax = plt.subplots(figsize=(10, 6))
lineage_data = {}
for _, row in concordance_df.iterrows():
    lin = row["lineage"]
    if lin not in lineage_data:
        lineage_data[lin] = {"cs_ei": [], "milo_frac": []}
    if not np.isnan(row.get("cs_top1_EI", np.nan)):
        lineage_data[lin]["cs_ei"].append(row["cs_top1_EI"])
        lineage_data[lin]["milo_frac"].append(row["frac_sig"])

x_positions = []
y_means = []
colors = []
lineages_sorted = sorted(lineage_data.keys())
palette = sns.color_palette("husl", len(lineages_sorted))
for i, lin in enumerate(lineages_sorted):
    if lineage_data[lin]["milo_frac"]:
        x_positions.append(i + 1)
        y_means.append(np.mean(lineage_data[lin]["milo_frac"]))
        colors.append(palette[i])

ax.bar(x_positions, y_means, color=colors, edgecolor="black", linewidth=0.5)
ax.set_xticks(x_positions)
ax.set_xticklabels(lineages_sorted, rotation=30, ha="right")
ax.set_ylabel("Mean Milo Fraction Significant")
ax.set_title("Mean Milo DA Significance per Lineage\n(CSFeatures cell types with Milo data)", fontweight="bold")
ax.grid(axis="y", alpha=0.3)
plt.tight_layout()
fig.savefig(OUT_DIR / "milo_significance_by_lineage.pdf", dpi=150, bbox_inches="tight")
plt.close(fig)
logger.info("  ✓ milo_significance_by_lineage.pdf")

# ── 6. Comprehensive Summary Table ────────────────────────────────────────────
logger.info("")
logger.info("=" * 70)
logger.info("6. Generating comprehensive summary …")

summary_rows = []
for lineage in sorted(all_ei.keys()):
    for level in ["L2", "L3"]:
        if level not in all_ei[lineage]:
            continue
        for ct, df in sorted(all_ei[lineage][level].items()):
            # Milo data
            milo_row = milo_contrasts[
                (milo_contrasts["lineage"] == lineage) &
                (milo_contrasts["level"] == level)
            ]
            ct_matched_milo = match_ct_name(ct, milo_row["cell_type"].unique()) if len(milo_row) > 0 else None
            n_milo_contrasts = 0
            n_milo_sig = 0
            if ct_matched_milo:
                ct_milo = milo_row[milo_row["cell_type"] == ct_matched_milo]
                n_milo_contrasts = len(ct_milo)
                n_milo_sig = (ct_milo["n_sig_spatialfdr"] > 0).sum()

            # Cell proportion data
            prop_row = cell_props[
                (cell_props["lineage"] == lineage) &
                (cell_props["level"] == level)
            ]
            ct_matched_prop = match_ct_name(ct, prop_row["cell_type"].unique()) if len(prop_row) > 0 else None
            dominant_tissue = ""
            dominant_frac = 0.0
            if ct_matched_prop:
                ct_prop = prop_row[prop_row["cell_type"] == ct_matched_prop]
                if len(ct_prop) > 0:
                    max_idx = ct_prop["frac_of_celltype"].idxmax()
                    dominant_tissue = ct_prop.loc[max_idx, "tissue"]
                    dominant_frac = ct_prop.loc[max_idx, "frac_of_celltype"]

            # DEG data
            n_deg_overlap = 0
            if deg_data is not None:
                deg_ct = deg_data[deg_data["cell_type"] == ct]
                if len(deg_ct) > 0:
                    sig_genes = set(deg_ct[deg_ct["padj"] < 0.05]["gene_symbol"].unique())
                    cs_top20 = set(df.head(20)["Features"].tolist())
                    n_deg_overlap = len(sig_genes & cs_top20)

            summary_rows.append({
                "lineage": lineage, "level": level, "cell_type": ct,
                "n_cells_used": (cell_props[cell_props["cell_type"] == ct_matched_prop]["n_cells"].sum()
                                if ct_matched_prop else 0),
                "cs_top1": df["Features"].iloc[0],
                "cs_top1_EI": round(df["EI"].iloc[0], 6),
                "cs_top3": ", ".join(df.head(3)["Features"].tolist()),
                "dominant_tissue": dominant_tissue,
                "dominant_tissue_frac": round(dominant_frac, 3),
                "n_milo_contrasts": n_milo_contrasts,
                "n_milo_significant": n_milo_sig,
                "n_deg_overlap_top20": n_deg_overlap,
                "n_genes": len(df),
            })

master_summary = pd.DataFrame(summary_rows)
master_summary.to_csv(OUT_DIR / "csfeatures_master_summary.tsv", sep="\t", index=False)
logger.info("  Master summary: %d cell types", len(master_summary))

# ── 7. Key Findings Summary ───────────────────────────────────────────────────
logger.info("")
logger.info("=" * 70)
logger.info("7. Key findings …")

# Top 20 most specific markers across all lineages
top_specific = master_summary.nlargest(20, "cs_top1_EI")
logger.info("\n  Top 20 Most Specific Cell-Type Markers (by Top1 EI):")
for _, r in top_specific.iterrows():
    logger.info("    %-12s %-3s %-45s -> %-15s (EI=%.4f)", r['lineage'], r['level'], r['cell_type'], r['cs_top1'], r['cs_top1_EI'])

# Cell types with both high specificity AND Milo significance
high_confidence = master_summary[
    (master_summary["cs_top1_EI"] > 0.1) &
    (master_summary["n_milo_significant"] > 0)
].sort_values("cs_top1_EI", ascending=False)
logger.info("\n  High-confidence cell types (EI>0.1 AND Milo significant): %d", len(high_confidence))
for _, r in high_confidence.head(15).iterrows():
    logger.info("    %-12s %-3s %-45s EI=%.4f  milo_sig=%d/%d  dom=%s", r['lineage'], r['level'], r['cell_type'], r['cs_top1_EI'], r['n_milo_significant'], r['n_milo_contrasts'], r['dominant_tissue'])

# DEG overlap counts
if "n_deg_overlap_top20" in master_summary.columns:
    deg_valid = master_summary[master_summary["n_deg_overlap_top20"] > 0]
    logger.info("\n  Cell types with DEG-CSFeatures overlap: %d", len(deg_valid))
    for _, r in deg_valid.head(10).iterrows():
        logger.info("    %-12s %-3s %-45s overlap=%d", r['lineage'], r['level'], r['cell_type'], r['n_deg_overlap_top20'])

logger.info("\n%s", "=" * 70)
logger.info("All outputs saved to: %s", OUT_DIR)
logger.info("Files: %s", ", ".join(sorted([f.name for f in OUT_DIR.iterdir()])))
logger.info("DONE")
