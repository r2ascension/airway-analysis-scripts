#!/usr/bin/env python3
"""Fig3B Stromal Branch Composition Panel.

Upgrades the fallback anchor-style summary into a real stromal branch composition
panel that expresses branch identity and tissue shift, avoiding pure marker lists
and loose cluster inventories.

Inputs:
  - branch label summaries from 0508 branch rerun
  - EI marker files from CSFeatures/output_lineages/Stromal/
"""

from __future__ import annotations

import pandas as pd
import numpy as np
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec

# ── Config ─────────────────────────────────────────────────────────────────────
BRANCH_DATA_DIR = Path(
    "/home/h2048/data/py/0508/stromal_branch_rerun_rm_endothelial6_52_20260508"
)
EI_DIR = Path("/home/h2048/CSFeatures/output_lineages/Stromal")
OUTPUT_DIR = EI_DIR / "figures"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

BRANCH_LABEL_FILES = {
    "endothelial": BRANCH_DATA_DIR / "endothelial" / "endothelial_label_summary.csv",
    "fibroblast": BRANCH_DATA_DIR / "fibroblast" / "fibroblast_label_summary.csv",
    "smc": BRANCH_DATA_DIR / "smc" / "smc_label_summary.csv",
}

# L3 EI files grouped by lineage
LINEAGE_GROUPS = {
    "Endothelial": [
        "Endothelia_Lymphatic",
        "Endothelia_vascular_arterial_pulmonary",
        "Endothelia_vascular_arterial_systemic",
        "Endothelia_vascular_Cap_a",
        "Endothelia_vascular_Cap_g",
        "Endothelia_vascular_venous_pulmonary",
        "Endothelia_vascular_venous_systemic",
    ],
    "Fibroblast": [
        "Fibro_adventitial",
        "Fibro_alveolar",
        "Fibro_myofibroblast",
        "Fibro_peribronchial",
        "Fibro_stress_activated",
    ],
    "SMC_Mural": [
        "Muscle_pericyte_pulmonary",
        "Muscle_pericyte_systemic",
        "Muscle_perivascular_immune_recruiting",
        "Muscle_smooth_arterial_systemic",
        "Muscle_smooth_pulmonary",
    ],
}

LINEAGE_COLORS = {
    "Endothelial": "#E74C3C",
    "Fibroblast": "#2ECC71",
    "SMC_Mural": "#3498DB",
}

# More color variants per branch
BRANCH_PALETTES = {
    "Endothelial": ["#E74C3C", "#C0392B", "#F1948A", "#E6B0AA", "#D98880", "#A93226", "#922B21"],
    "Fibroblast": ["#2ECC71", "#27AE60", "#82E0AA", "#A9DFBF", "#1E8449"],
    "SMC_Mural": ["#3498DB", "#2980B9", "#85C1E9", "#5DADE2", "#1F618D"],
}

RNG = np.random.default_rng(42)

# ── Helpers ────────────────────────────────────────────────────────────────────


def load_branch_labels(branch: str) -> pd.DataFrame:
    """Load label summary CSV and parse tissue + L3 branch labels."""
    df = pd.read_csv(BRANCH_LABEL_FILES[branch], index_col=0)
    # Normalize tissue
    tissue_map = {
        "nose": "Nose",
        "sinus": "Sinus",
        "lung parenchyma": "Lung",
        "respiratory airway": "Airway",
        "np": "NP",
    }
    df["tissue_clean"] = df["tissue"].map(tissue_map).fillna(df["tissue"].str.title())
    # Use the original L3 label
    df["l3_branch"] = df["cell_type_L3"].astype(str)
    return df


def load_ei_markers(lineage_group: list[str], top_n: int = 5) -> dict[str, list[str]]:
    """Load top-N EI marker genes per L3 branch from EI CSV files."""
    markers = {}
    for ct in lineage_group:
        ei_path = EI_DIR / "L3" / f"{ct}_EI.csv"
        if not ei_path.exists():
            markers[ct] = []
            continue
        df = pd.read_csv(ei_path, index_col=0)
        top = df.nlargest(top_n, "EI")["Features"].tolist()
        markers[ct] = top
    return markers


# ── Step 1: Composition Table ──────────────────────────────────────────────────


def build_branch_fraction_table() -> pd.DataFrame:
    """Build branch fraction summary table across tissues for all three lineages."""
    rows = []
    for lineage_name, branch_keys in [("Endothelial", ["endothelial"]),
                                        ("Fibroblast", ["fibroblast"]),
                                        ("SMC_Mural", ["smc"])]:
        for branch_key in branch_keys:
            df = load_branch_labels(branch_key)
            total = len(df)
            for tissue in sorted(df["tissue_clean"].unique()):
                tissue_df = df[df["tissue_clean"] == tissue]
                tissue_total = len(tissue_df)
                for l3 in sorted(tissue_df["l3_branch"].unique()):
                    l3_count = (tissue_df["l3_branch"] == l3).sum()
                    rows.append({
                        "lineage": lineage_name,
                        "branch_key": branch_key,
                        "tissue": tissue,
                        "l3_branch": l3,
                        "n_cells": l3_count,
                        "tissue_fraction": round(l3_count / tissue_total, 4),
                        "global_fraction": round(l3_count / total, 4),
                    })
    df = pd.DataFrame(rows)
    return df


# ── Step 2: Composition Figure ────────────────────────────────────────────────


def build_composition_figure(comp_df: pd.DataFrame):
    """Build the Fig3B stromal branch composition panel.

    Two-row layout:
      Row 1: Stacked bar charts per lineage — L3 branch composition per tissue
      Row 2: Top marker gene table per branch
    """
    lineages = ["Endothelial", "Fibroblast", "SMC_Mural"]
    tissues = sorted(comp_df["tissue"].unique())

    fig = plt.figure(figsize=(20, 14))
    gs = GridSpec(2, 3, figure=fig, height_ratios=[1, 0.6], hspace=0.35, wspace=0.15)

    # ── Row 1: Stacked bar charts ───────────────────────────────────────────
    for li, lineage in enumerate(lineages):
        ax = fig.add_subplot(gs[0, li])
        lineage_df = comp_df[comp_df["lineage"] == lineage].copy()

        pivot = lineage_df.pivot_table(
            index="tissue", columns="l3_branch", values="n_cells", aggfunc="sum", fill_value=0
        )
        pivot = pivot.reindex(tissues, fill_value=0)
        pivot_frac = pivot.div(pivot.sum(axis=1), axis=0)

        branches = list(pivot.columns)
        if len(branches) == 0:
            ax.text(0.5, 0.5, f"No branches found\nfor {lineage}",
                    transform=ax.transAxes, ha="center", va="center")
            ax.set_title(lineage, fontsize=13, fontweight="bold")
            continue

        colors = BRANCH_PALETTES[lineage][:len(branches)]
        x = np.arange(len(tissues))
        width = 0.7

        bottom = np.zeros(len(tissues))
        for bi, branch in enumerate(branches):
            vals = pivot_frac[branch].values
            ax.bar(x, vals, width, bottom=bottom, color=colors[bi],
                   edgecolor="white", linewidth=0.5, label=branch)
            for ti, v in enumerate(vals):
                if v > 0.06:
                    ax.text(x[ti], bottom[ti] + v / 2, f"{v:.0%}",
                            ha="center", va="center", fontsize=7, fontweight="bold",
                            color="white" if v > 0.25 else "black")
            bottom += vals

        # Also show total cell count per tissue
        tissue_totals = pivot.sum(axis=1)
        for ti, total in enumerate(tissue_totals):
            ax.text(x[ti], 1.02, f"n={total:,}", ha="center", va="bottom",
                    fontsize=8, color="gray")

        ax.set_title(lineage, fontsize=14, fontweight="bold", color=LINEAGE_COLORS[lineage], pad=15)
        ax.set_xticks(x)
        ax.set_xticklabels(tissues, fontsize=10)
        ax.set_ylim(0, 1.12)
        if li == 0:
            ax.set_ylabel("Fraction of cells per tissue", fontsize=11)
        ax.tick_params(axis="y", labelsize=9)

        # Short legend labels
        short_labels = [b.replace("Endothelia_", "E.").replace("vascular_", "").replace(
            "Fibro_", "F.").replace("Muscle_", "M.") for b in branches]
        ax.legend(short_labels, loc="upper left", bbox_to_anchor=(0, -0.05),
                  fontsize=6.5, ncol=2, frameon=False)

    # ── Row 2: Marker gene table ────────────────────────────────────────────
    for li, lineage in enumerate(lineages):
        ax = fig.add_subplot(gs[1, li])
        ax.axis("off")

        marker_dict = load_ei_markers(LINEAGE_GROUPS[lineage], top_n=5)

        # Build table data
        table_data = []
        row_labels = []
        for l3_branch in LINEAGE_GROUPS[lineage]:
            cell_count = comp_df[
                (comp_df["lineage"] == lineage) & (comp_df["l3_branch"] == l3_branch)
            ]["n_cells"].sum()
            if cell_count == 0:
                continue
            markers = marker_dict.get(l3_branch, [])
            short_name = l3_branch.replace("Endothelia_vascular_", "").replace(
                "Endothelia_", "").replace("Fibro_", "").replace("Muscle_", "")
            row_labels.append(f"{short_name} (n={cell_count:,})")
            table_data.append(", ".join(markers[:5]))

        if not table_data:
            continue

        # Color header
        col_label = f"{lineage} — Top EI Markers per L3 Branch"
        ax.text(0.5, 1.05, col_label, transform=ax.transAxes, ha="center",
                fontsize=10, fontweight="bold", color=LINEAGE_COLORS[lineage])

        # Draw as text blocks for cleaner rendering than table()
        y_start = 0.95
        for ri, (label, markers) in enumerate(zip(row_labels, table_data)):
            y = y_start - ri * 0.18
            color = BRANCH_PALETTES[lineage][ri % len(BRANCH_PALETTES[lineage])]
            ax.text(0.02, y, label, transform=ax.transAxes, fontsize=7.5,
                    fontweight="bold", color=color, va="top")
            ax.text(0.02, y - 0.06, markers, transform=ax.transAxes, fontsize=6.5,
                    color="#555555", va="top")

    fig.suptitle("Fig3B: Stromal Branch Composition — L3 Branch Identity and Tissue Shift",
                 fontsize=16, fontweight="bold", y=0.99)

    out_path = OUTPUT_DIR / "fig3b_stromal_branch_composition.pdf"
    fig.savefig(out_path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Figure saved: {out_path}")
    return out_path


# ── Step 3: Branch Summary Table ──────────────────────────────────────────────


def build_branch_summary_table(comp_df: pd.DataFrame) -> pd.DataFrame:
    """Create branch identity summary: lineage -> L3 branch -> top genes + tissue distribution."""
    rows = []
    for lineage in ["Endothelial", "Fibroblast", "SMC_Mural"]:
        marker_dict = load_ei_markers(LINEAGE_GROUPS[lineage], top_n=5)
        lineage_df = comp_df[comp_df["lineage"] == lineage]

        for l3_branch in LINEAGE_GROUPS[lineage]:
            branch_df = lineage_df[lineage_df["l3_branch"] == l3_branch]
            if branch_df.empty:
                continue
            tissue_dists = branch_df.groupby("tissue")["n_cells"].sum()
            tissue_dists = tissue_dists / tissue_dists.sum()
            primary_tissue = tissue_dists.idxmax() if len(tissue_dists) > 0 else "none"
            primary_frac = tissue_dists.max() if len(tissue_dists) > 0 else 0

            markers = marker_dict.get(l3_branch, [])
            n_total = branch_df["n_cells"].sum()

            rows.append({
                "lineage": lineage,
                "l3_branch": l3_branch,
                "n_cells_total": n_total,
                "top_markers": "; ".join(markers[:5]),
                "primary_tissue": primary_tissue,
                "primary_tissue_frac": round(primary_frac, 3),
                "tissues_present": "; ".join(
                    f"{t} ({v:.0%})" for t, v in tissue_dists.sort_values(ascending=False).items()
                ),
            })

    summary_df = pd.DataFrame(rows)
    return summary_df


# ── Main ────────────────────────────────────────────────────────────────────────


def main():
    print("=" * 60)
    print("Fig3B: Stromal Branch Composition Panel")
    print("=" * 60)

    # Step 1: Verify lineage objects exist
    print("\n[1/5] Verifying lineage objects …")
    for branch_name, path in BRANCH_LABEL_FILES.items():
        assert path.exists(), f"MISSING: {path}"
        print(f"  ✓ {branch_name}: {path}")

    # Step 2: Inventory state labels
    print("\n[2/5] Inventorying state labels …")
    for lineage, l3_list in LINEAGE_GROUPS.items():
        ei_found = sum(1 for ct in l3_list if (EI_DIR / "L3" / f"{ct}_EI.csv").exists())
        print(f"  {lineage}: {len(l3_list)} expected L3 states, {ei_found} EI files found")
        for ct in l3_list:
            ei_path = EI_DIR / "L3" / f"{ct}_EI.csv"
            status = "✓" if ei_path.exists() else "✗"
            print(f"    {status} {ct}")

    # Step 3: Branch fraction summary table
    print("\n[3/5] Building branch fraction table …")
    comp_df = build_branch_fraction_table()
    comp_path = EI_DIR / "_branch_fraction_summary.csv"
    comp_df.to_csv(comp_path, index=False)
    print(f"  Saved: {comp_path}")
    print(f"  Rows: {len(comp_df)}")
    print(comp_df.groupby(["lineage", "tissue"])["n_cells"].sum().unstack().to_string())

    # Step 4: Build composition figure
    print("\n[4/5] Building composition figure …")
    build_composition_figure(comp_df)

    # Step 5: Branch summary table (identity)
    print("\n[5/5] Building branch identity summary …")
    summary_df = build_branch_summary_table(comp_df)
    summary_path = EI_DIR / "_branch_identity_summary.csv"
    summary_df.to_csv(summary_path, index=False)
    print(f"  Saved: {summary_path}")
    print(summary_df[["lineage", "l3_branch", "n_cells_total", "primary_tissue"]].to_string())

    print("\nDone. All outputs in", str(EI_DIR))


if __name__ == "__main__":
    main()
