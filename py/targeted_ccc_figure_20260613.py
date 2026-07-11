#!/usr/bin/env python3
"""
Targeted Cross-Lineage Communication Figure Generator
=====================================================
Creates summary figures for the 3 targeted communication axes:
  1. Epithelial <-> Myeloid
  2. Myeloid <-> TNK
  3. Epithelial <-> Stromal

Input:  /home/h2048/data/py/20260608/cross_lineage_ccc/consensus/sender_receiver_consensus.tsv.gz
Output: /home/h2048/data/py/20260613/targeted_ccc/
"""

import os, sys, gzip, json
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec
from collections import defaultdict

# ── Config ──────────────────────────────────────────────────────────
CONSENSUS_TSV = "/home/h2048/data/py/20260608/cross_lineage_ccc/consensus/sender_receiver_consensus.tsv.gz"
OUT_DIR = "/home/h2048/data/py/20260613/targeted_ccc"
os.makedirs(OUT_DIR, exist_ok=True)

# L3 cell type → lineage mapping (from WORKLOG-20260608-cross-lineage-ccc.md)
L3_TO_LINEAGE = {
    # ── Epithelial ──
    "AT1_Canonical": "Epithelial", "AT1": "Epithelial",
    "AT2": "Epithelial",
    "Alveolar": "Epithelial",
    "Basal_Cycling": "Epithelial", "Basal_EMT_ECM": "Epithelial",
    "Basal_Inflammatory": "Epithelial", "Basal_Progenitor": "Epithelial",
    "Basal_Lineage": "Epithelial",
    "Ciliated_Mature": "Epithelial", "Ciliated_Lineage": "Epithelial",
    "Ciliogenesis_Deuterosomal": "Epithelial",
    "Goblet": "Epithelial", "Goblet_Defense_DUOX2": "Epithelial",
    "Club": "Epithelial", "Ionocyte": "Epithelial",
    "Suprabasal_Cycling": "Epithelial", "Suprabasal_Progenitor": "Epithelial",
    "SMG_Serous": "Epithelial", "SMG_Mucous": "Epithelial",
    "SMG_Duct_Secretory_Defense": "Epithelial", "SMG": "Epithelial",
    "Squamous_Metaplasia": "Epithelial",
    "Rare_Specialized": "Epithelial", "Neuroendocrine": "Epithelial",
    "Secretory_Lineage": "Epithelial",
    # ── Stromal ──
    "Fibro_adventitial": "Stromal", "Fibro_alveolar": "Stromal",
    "Fibro_myofibroblast": "Stromal", "Fibro_peribronchial": "Stromal",
    "Fibro_stress_activated": "Stromal", "Fibroblast": "Stromal",
    "Pericyte": "Stromal",
    "Muscle_pericyte_pulmonary": "Stromal", "Muscle_pericyte_systemic": "Stromal",
    "Muscle_perivascular_immune_recruiting": "Stromal",
    "Muscle_smooth_arterial_systemic": "Stromal", "Muscle_smooth_pulmonary": "Stromal",
    "Smooth_Muscle": "Stromal",
    # ── Endothelial ──
    "Endothelial": "Endothelial",
    "Endothelia_Lymphatic": "Endothelial",
    "Endothelia_vascular_arterial_pulmonary": "Endothelial",
    "Endothelia_vascular_arterial_systemic": "Endothelial",
    "Endothelia_vascular_Cap_a": "Endothelial",
    "Endothelia_vascular_Cap_g": "Endothelial",
    "Endothelia_vascular_venous_pulmonary": "Endothelial",
    "Endothelia_vascular_venous_systemic": "Endothelial",
    # ── Myeloid ──
    "Alveolar_Macrophage": "Myeloid",
    "Resident Alveolar macrophages": "Myeloid",
    "Resting Alveolar macrophages": "Myeloid",
    "Interstitial_Macrophage": "Myeloid",
    "Interstitial macrophages": "Myeloid",
    "Inflammatory Interstitial macrophages": "Myeloid",
    "Monocyte": "Myeloid",
    "Typical Classical monocytes": "Myeloid",
    "Inflammatory Classical monocytes": "Myeloid",
    "Non-classical monocytes": "Myeloid",
    "DC": "Myeloid", "Conventional cDC2": "Myeloid",
    "Langerhans-like cDC2": "Myeloid", "pDC": "Myeloid",
    "Mast_cell": "Myeloid", "Mast cells": "Myeloid",
    "Neutrophil": "Myeloid", "Neutrophils": "Myeloid",
    # ── TNK ──
    "CD4 T cells": "TNK", "CD4 Tcm": "TNK", "CD4 Tfh": "TNK",
    "CD4 Treg": "TNK", "CD4 Trm": "TNK",
    "CD8 Naive": "TNK", "CD8 T cells": "TNK",
    "CD8 Teff": "TNK", "CD8 Tem": "TNK",
    "CD8 Temra": "TNK", "CD8 Trm": "TNK",
    "NK": "TNK", "NK cells": "TNK",
    "MAIT": "TNK", "gdT": "TNK",
    # ── B cell ──
    "GC_B": "B_cell", "Memory_B": "B_cell", "Naive_B": "B_cell",
    "Plasma": "B_cell", "Plasma_IgA": "B_cell", "Plasma_IgG": "B_cell",
    "B_cell": "B_cell",
    # ── Metadata keys (not cell types) ──
    "directionality": "Unknown", "is_integrin": "Unknown",
}

# ── Styling ─────────────────────────────────────────────────────────
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 10,
    "axes.titlesize": 14,
    "axes.labelsize": 12,
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "savefig.transparent": False,
})

LINEAGE_COLORS = {
    "Epithelial": "#3B82F6",  # blue
    "Stromal": "#F59E0B",     # amber
    "Endothelial": "#EF4444", # red
    "Myeloid": "#10B981",     # emerald
    "TNK": "#8B5CF6",         # violet
    "B_cell": "#EC4899",      # pink
}

LINEAGE_ORDER = ["Epithelial", "Stromal", "Endothelial", "Myeloid", "TNK", "B_cell"]

# ── Helpers ─────────────────────────────────────────────────────────
def map_lineage(ct):
    """Map cell type name to lineage using direct dictionary lookup."""
    if pd.isna(ct):
        return "Unknown"
    ct_str = str(ct).strip()
    return L3_TO_LINEAGE.get(ct_str, "Unknown")


# ── Load Data ───────────────────────────────────────────────────────
print("Loading consensus data...")
df = pd.read_csv(CONSENSUS_TSV, sep="\t", compression="gzip")
print(f"  {len(df):,} sender-receiver pairs loaded")

# Map lineages
df["sender_lineage"] = df["sender"].apply(map_lineage)
df["receiver_lineage"] = df["receiver"].apply(map_lineage)

# Filter out Unknown
unknown_mask = (df["sender_lineage"] == "Unknown") | (df["receiver_lineage"] == "Unknown")
n_unknown = unknown_mask.sum()
if n_unknown > 0:
    print(f"  {n_unknown} rows with Unknown lineage, listing unique unknown types:")
    unknown_senders = df.loc[unknown_mask, "sender"].dropna().unique()
    unknown_receivers = df.loc[unknown_mask, "receiver"].dropna().unique()
    unknown_union = set(str(u) for u in unknown_senders) | set(str(u) for u in unknown_receivers)
    for u in sorted(unknown_union):
        print(f"    - {u}")
    df = df[~unknown_mask].copy()

print(f"  {len(df):,} rows after lineage mapping")

# Build lineage-pair key
df["lineage_pair"] = df.apply(
    lambda r: " <-> ".join(sorted([r["sender_lineage"], r["receiver_lineage"]])), axis=1
)
df["direction"] = df.apply(
    lambda r: f"{r['sender_lineage']} → {r['receiver_lineage']}", axis=1
)

# Cross-lineage only
df_cl = df[df["sender_lineage"] != df["receiver_lineage"]].copy()
print(f"  {len(df_cl):,} cross-lineage pairs")

# ── Aggregate by Lineage Pair ───────────────────────────────────────
pair_agg = df_cl.groupby("lineage_pair").agg(
    n_pairs=("n_consensus_interactions", "count"),
    total_interactions=("n_consensus_interactions", "sum"),
    mean_interactions=("n_consensus_interactions", "mean"),
    median_interactions=("n_consensus_interactions", "median"),
    max_interactions=("n_consensus_interactions", "max"),
    mean_direction_consistency=("n_consistent_direction", "mean"),
    total_direction_consistent=("n_consistent_direction", "sum"),
).reset_index()

pair_agg = pair_agg.sort_values("total_interactions", ascending=False)

# Also by direction
dir_agg = df_cl.groupby("direction").agg(
    n_pairs=("n_consensus_interactions", "count"),
    total_interactions=("n_consensus_interactions", "sum"),
).reset_index().sort_values("total_interactions", ascending=False)

print("\nTop 10 lineage pairs by total consensus interactions:")
print(pair_agg.head(10)[["lineage_pair", "total_interactions", "n_pairs"]].to_string(index=False))

# ── Targeted Axes ───────────────────────────────────────────────────
TARGET_AXES = [
    "Epithelial <-> Myeloid",
    "Myeloid <-> TNK",
    "Epithelial <-> Stromal",
]

# Filter for target axes, include all L3 details
target_data = {}
for axis in TARGET_AXES:
    lin_a, lin_b = axis.split(" <-> ")
    sub = df_cl[
        ((df_cl["sender_lineage"] == lin_a) & (df_cl["receiver_lineage"] == lin_b)) |
        ((df_cl["sender_lineage"] == lin_b) & (df_cl["receiver_lineage"] == lin_a))
    ].copy()
    # Rank L3 pairs within each contrast
    sub["rank_in_contrast"] = sub.groupby("contrast_id")["n_consensus_interactions"].rank(ascending=False, method="dense")
    target_data[axis] = sub
    print(f"\n{axis}: {len(sub)} L3 pairs, {sub['n_consensus_interactions'].sum():,} total interactions")

# ── Figure 1: Targeted Axes Summary Bar ─────────────────────────────
fig, axes = plt.subplots(1, 3, figsize=(18, 6), facecolor="white")

for i, axis in enumerate(TARGET_AXES):
    ax = axes[i]
    sub = target_data[axis]
    lin_a, lin_b = axis.split(" <-> ")

    # Aggregate by direction
    dir_counts = sub.groupby("direction")["n_consensus_interactions"].sum()
    dir_names = list(dir_counts.index)
    dir_values = list(dir_counts.values)

    colors = []
    for d in dir_names:
        sender_lin = d.split(" → ")[0]
        colors.append(LINEAGE_COLORS.get(sender_lin, "#9CA3AF"))

    bars = ax.bar(range(len(dir_names)), dir_values, color=colors, edgecolor="white", linewidth=0.5, width=0.6)
    for bar, val in zip(bars, dir_values):
        ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + max(dir_values) * 0.02,
                f"{val:,}", ha="center", va="bottom", fontsize=11, fontweight="bold", color="#374151")

    ax.set_xticks(range(len(dir_names)))
    ax.set_xticklabels([d.replace(" → ", "\n→\n") for d in dir_names], fontsize=9)
    ax.set_ylabel("Total Consensus Interactions", fontsize=11)
    ax.set_title(f"Axis {i+1}: {axis}", fontsize=13, fontweight="bold", color="#111827")

    # Add summary stats
    n_pairs = len(sub)
    total_int = int(sub["n_consensus_interactions"].sum())
    ax.text(0.98, 0.95, f"{n_pairs} L3 pairs\n{total_int:,} interactions",
            transform=ax.transAxes, ha="right", va="top", fontsize=9,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#F3F4F6", edgecolor="#D1D5DB"))

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.yaxis.grid(True, alpha=0.3)

fig.suptitle("Targeted Cross-Lineage Communication: Three Key Axes", fontsize=16, fontweight="bold", y=1.01)
plt.tight_layout()
out_png = os.path.join(OUT_DIR, "targeted_ccc_three_axes_bar.png")
out_svg = os.path.join(OUT_DIR, "targeted_ccc_three_axes_bar.svg")
fig.savefig(out_png)
fig.savefig(out_svg)
plt.close(fig)
print(f"\nSaved: {out_svg}")

# ── Figure 2: Cross-Lineage Communication Matrix (Heatmap) ──────────
lineages_sorted = ["Epithelial", "Stromal", "Endothelial", "Myeloid", "TNK", "B_cell"]
matrix = np.zeros((len(lineages_sorted), len(lineages_sorted)))
for i, sl in enumerate(lineages_sorted):
    for j, rl in enumerate(lineages_sorted):
        mask = (df_cl["sender_lineage"] == sl) & (df_cl["receiver_lineage"] == rl)
        matrix[i, j] = df_cl.loc[mask, "n_consensus_interactions"].sum()

fig, ax = plt.subplots(figsize=(9, 7.5), facecolor="white")

# Mask diagonal (intra-lineage, not shown)
matrix_display = matrix.copy()
np.fill_diagonal(matrix_display, np.nan)

im = ax.imshow(matrix_display, cmap="YlOrRd", aspect="auto", vmin=0, vmax=np.nanmax(matrix_display) * 0.8)
cbar = plt.colorbar(im, ax=ax, shrink=0.82, pad=0.02)
cbar.set_label("Total Consensus Interactions", fontsize=11)

ax.set_xticks(range(len(lineages_sorted)))
ax.set_xticklabels(lineages_sorted, fontsize=10, rotation=30, ha="right")
ax.set_yticks(range(len(lineages_sorted)))
ax.set_yticklabels(lineages_sorted, fontsize=10)
ax.set_xlabel("Receiver Lineage", fontsize=12)
ax.set_ylabel("Sender Lineage", fontsize=12)
ax.set_title("Cross-Lineage Communication Matrix\n(LIANA + CellPhoneDB Consensus)", fontsize=13, fontweight="bold")

for i in range(len(lineages_sorted)):
    for j in range(len(lineages_sorted)):
        if i != j:
            val = int(matrix[i, j])
            color = "white" if val > np.nanmax(matrix_display) * 0.5 else "#374151"
            ax.text(j, i, f"{val:,}", ha="center", va="center", fontsize=9, fontweight="bold", color=color)

# Highlight target axes
for (i1, i2, color) in [
    (0, 3, "#3B82F6"),  # Epithelial-Myeloid
    (3, 4, "#8B5CF6"),  # Myeloid-TNK
    (0, 1, "#F59E0B"),  # Epithelial-Stromal
]:
    rect1 = mpatches.Rectangle((i2 - 0.5, i1 - 0.5), 1, 1, fill=False, edgecolor=color, linewidth=2.5, linestyle="--")
    rect2 = mpatches.Rectangle((i1 - 0.5, i2 - 0.5), 1, 1, fill=False, edgecolor=color, linewidth=2.5, linestyle="--")
    ax.add_patch(rect1)
    ax.add_patch(rect2)

plt.tight_layout()
out_png = os.path.join(OUT_DIR, "targeted_ccc_cross_lineage_heatmap.png")
out_svg = os.path.join(OUT_DIR, "targeted_ccc_cross_lineage_heatmap.svg")
fig.savefig(out_png)
fig.savefig(out_svg)
plt.close(fig)
print(f"Saved: {out_svg}")

# ── Figure 3: Per-Axis Top L3 Sender→Receiver Detail ────────────────
fig = plt.figure(figsize=(22, 14), facecolor="white")
gs = GridSpec(3, 1, figure=fig, hspace=0.45, height_ratios=[1, 1, 1])

for i, axis in enumerate(TARGET_AXES):
    ax = fig.add_subplot(gs[i])
    sub = target_data[axis]

    # Top 12 L3 pairs across all contrasts
    top_pairs = sub.groupby(["sender", "receiver", "sender_lineage", "receiver_lineage"]).agg(
        total_int=("n_consensus_interactions", "sum"),
        n_contrasts=("contrast_id", "nunique"),
    ).reset_index().sort_values("total_int", ascending=False).head(12)

    colors = [LINEAGE_COLORS.get(r["sender_lineage"], "#9CA3AF") for _, r in top_pairs.iterrows()]
    labels = [f"{r['sender']}\n→ {r['receiver']}" for _, r in top_pairs.iterrows()]
    values = list(top_pairs["total_int"])

    bars = ax.barh(range(len(labels)), values, color=colors, edgecolor="white", linewidth=0.5, height=0.7)
    for j, (bar, val) in enumerate(zip(bars, values)):
        ax.text(bar.get_width() + max(values) * 0.02, bar.get_y() + bar.get_height() / 2,
                f"{int(val):,}", va="center", fontsize=9, fontweight="bold", color="#374151")

    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.set_xlabel("Total Consensus Interactions", fontsize=11)
    ax.set_title(f"Axis {i+1}: {axis} — Top L3 Sender→Receiver Pairs", fontsize=12, fontweight="bold")

    # Legend
    legend_patches = [mpatches.Patch(color=LINEAGE_COLORS[lin], label=lin) for lin in ["Epithelial", "Stromal", "Myeloid", "TNK"]]
    ax.legend(handles=legend_patches, loc="lower right", fontsize=8, framealpha=0.9)

    ax.invert_yaxis()
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.xaxis.grid(True, alpha=0.3)

fig.suptitle("Targeted Cross-Lineage Communication: Top L3 Cell Type Pairs per Axis", fontsize=16, fontweight="bold", y=1.01)
out_png = os.path.join(OUT_DIR, "targeted_ccc_top_L3_pairs.png")
out_svg = os.path.join(OUT_DIR, "targeted_ccc_top_L3_pairs.svg")
fig.savefig(out_png)
fig.savefig(out_svg)
plt.close(fig)
print(f"Saved: {out_svg}")

# ── Export Summary Tables ───────────────────────────────────────────
# Full cross-lineage pair summary
pair_agg.to_csv(os.path.join(OUT_DIR, "cross_lineage_pair_summary.tsv"), sep="\t", index=False)
dir_agg.to_csv(os.path.join(OUT_DIR, "cross_lineage_direction_summary.tsv"), sep="\t", index=False)

# Per-axis detail tables
for axis in TARGET_AXES:
    fname = axis.replace(" <-> ", "_vs_").replace(" ", "_")
    sub = target_data[axis]
    # Sort by total interactions
    sub_agg = sub.groupby(["sender", "receiver", "sender_lineage", "receiver_lineage"]).agg(
        total_interactions=("n_consensus_interactions", "sum"),
        n_contrasts=("contrast_id", "nunique"),
        mean_interactions=("n_consensus_interactions", "mean"),
    ).reset_index().sort_values("total_interactions", ascending=False)
    out_tsv = os.path.join(OUT_DIR, f"targeted_axis_{fname}_detail.tsv")
    sub_agg.to_csv(out_tsv, sep="\t", index=False)
    print(f"  Exported: {out_tsv} ({len(sub_agg)} rows)")

# ── Summary Report ──────────────────────────────────────────────────
report_lines = [
    "# Targeted Cross-Lineage Communication Report",
    f"Generated: 2026-06-13",
    "",
    "## Data Source",
    f"- Consensus file: `{CONSENSUS_TSV}`",
    f"- Total sender-receiver pairs: {len(df):,}",
    f"- Cross-lineage pairs: {len(df_cl):,}",
    "",
    "## Three Targeted Axes",
]
for axis in TARGET_AXES:
    sub = target_data[axis]
    n_pairs = len(sub)
    total_int = int(sub["n_consensus_interactions"].sum())
    report_lines.append(f"### {axis}")
    report_lines.append(f"- L3 cell type pairs: {n_pairs}")
    report_lines.append(f"- Total consensus interactions: {total_int:,}")
    # Direction breakdown
    for d in [" → ".join(axis.split(" <-> ")), " → ".join(reversed(axis.split(" <-> ")))]:
        dsub = sub[sub["direction"] == d]
        if len(dsub) > 0:
            report_lines.append(f"  - {d}: {int(dsub['n_consensus_interactions'].sum()):,} interactions ({len(dsub)} pairs)")
    report_lines.append("")

report_lines += [
    "## All Cross-Lineage Pairs (ranked)",
    "| Rank | Lineage Pair | Total Interactions | N Pairs | Mean/ Pair |",
    "|------|-------------|-------------------|---------|------------|",
]
for rank, (_, row) in enumerate(pair_agg.iterrows(), 1):
    report_lines.append(f"| {rank} | {row['lineage_pair']} | {int(row['total_interactions']):,} | {int(row['n_pairs'])} | {row['mean_interactions']:.1f} |")

report_path = os.path.join(OUT_DIR, "targeted_ccc_report.md")
with open(report_path, "w") as f:
    f.write("\n".join(report_lines))
print(f"\nReport: {report_path}")

# ── Copy to fig staging ─────────────────────────────────────────────
import shutil
staging_dir = "/home/h2048/docs/experiments/airway_fig_staging_20260611/remote_candidates/fig4"
for fname in os.listdir(OUT_DIR):
    if fname.endswith((".svg", ".png", ".tsv")):
        src = os.path.join(OUT_DIR, fname)
        dst = os.path.join(staging_dir, fname)
        shutil.copy2(src, dst)
        print(f"  Copied to staging: {dst}")

print("\nDone! Targeted CCC figures and tables generated.")
