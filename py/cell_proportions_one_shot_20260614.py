#!/usr/bin/env python3
"""
Cell Proportion Calculator — donor_lung + biopsy only (2026-06-14)

One-shot script: reads all 7 healthy main lineage h5ad files, filters to
tissue_sampling_method ∈ {donor_lung, biopsy}, computes cell proportions,
writes CSV tables and per-lineage stacked-bar PDFs.

No external file dependencies.
"""
import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
import gc
import warnings
warnings.filterwarnings("ignore")

# ── Config ──────────────────────────────────────────────────────────────────
OUTPUT_DIR = Path("/home/h2048/data/R/20260614/tissue_filter/cell_proportions")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

TISSUE_KEEP = ["donor_lung", "biopsy"]

LINEAGE_PATHS = {
    "B_cell": "/home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/bcell_tissue_comparison_final_fullgene.h5ad",
    "TNK":    "/home/h2048/data/R/0508/tnk_tissue_comparison_v2_6_4_rm_choir23_28_31_41_ofa41_66_20260508/tnk_tissue_comparison_final_fullgene.h5ad",
    "Myeloid": "/home/h2048/data/R/0416/myeloid_tissue_comparison_v1_2_3_20260416/myeloid_tissue_comparison_final_fullgene.h5ad",
    "Epithelial": "/home/h2048/data/py/20260531/main_lineage_h5ad_cleanup_20260531/epithelial/epithelial_tissue_comparison_final_fullgene_cleaned_l3refined_20260531.h5ad",
    "Stromal_Endothelial": "/home/h2048/data/R/0508/stromal_endothelial_tissue_comparison_v1_1_2_rm_choir6_52_20260508/stromal_endothelial_tissue_comparison_final_fullgene.h5ad",
    "Stromal_Fibroblast":  "/home/h2048/data/R/0414/stromal_fibroblast_tissue_comparison_v1_1_1_rm_choir_20260414/stromal_fibroblast_tissue_comparison_final_fullgene.h5ad",
    "Stromal_SMC": "/home/h2048/data/R/0414/stromal_smc_tissue_comparison_v1_1_1_neuronlike_20260414/stromal_smc_tissue_comparison_final_fullgene.h5ad",
}

LABEL_COLS = ["cell_type_L3", "cell_type_L2"]

# ── Functions ───────────────────────────────────────────────────────────────

def find_ct_col(obs_columns, lineage_name):
    for col in LABEL_COLS:
        if col in obs_columns:
            return col
    # fallback
    for pat in ["cell_type", "celltype", "CellType", "Annotation"]:
        for c in obs_columns:
            if pat.lower() in c.lower():
                return c
    return None

def compute_and_plot(adata, lineage_name):
    obs = adata.obs.copy()
    
    # Find CT column
    ct_col = find_ct_col(obs.columns, lineage_name)
    if ct_col is None:
        print(f"  [{lineage_name}] SKIP: no cell type column found")
        return None
    
    # Check tissue_sampling_method
    if "tissue_sampling_method" not in obs.columns:
        print(f"  [{lineage_name}] WARN: no tissue_sampling_method column")
        # Try to infer
        if "tissue" in obs.columns:
            print(f"  [{lineage_name}] Inferring from tissue column...")
            obs["tissue_sampling_method"] = np.where(
                obs["tissue"].isin(["lung", "lung parenchyma", "respiratory airway"]),
                "donor_lung", "biopsy"
            )
            print(f"  [{lineage_name}] Inferred: {obs['tissue_sampling_method'].value_counts().to_dict()}")
        else:
            print(f"  [{lineage_name}] SKIP: cannot determine sampling method")
            return None
    
    # Filter
    n0 = len(obs)
    keep = obs["tissue_sampling_method"].isin(TISSUE_KEEP)
    obs = obs[keep]
    n1 = len(obs)
    print(f"  [{lineage_name}] Tissue filter: {n0:,} → {n1:,} cells (donor_lung + biopsy)")
    
    if n1 == 0:
        return None
    
    # Overall proportions
    ct_counts = obs[ct_col].value_counts()
    overall = pd.DataFrame({
        "lineage": lineage_name,
        "cell_type": ct_counts.index,
        "n_cells": ct_counts.values,
        "pct_total": (100 * ct_counts.values / n1).round(2),
    }).reset_index(drop=True)
    
    # By tissue proportions
    by_tissue = None
    tissue_col = "tissue" if "tissue" in obs.columns else None
    if tissue_col is None:
        tissue_col = "tissue_type" if "tissue_type" in obs.columns else None
    
    if tissue_col is not None:
        parts = []
        for t, grp in obs.groupby(tissue_col):
            if len(grp) < 10:
                continue
            ct_t = grp[ct_col].value_counts()
            part = pd.DataFrame({
                "lineage": lineage_name,
                "tissue": t,
                "cell_type": ct_t.index,
                "n_cells": ct_t.values,
                "pct_in_tissue": (100 * ct_t.values / len(grp)).round(2),
            })
            parts.append(part)
        if parts:
            by_tissue = pd.concat(parts, ignore_index=True)
    
    # ── Plot ──
    fig, axes = plt.subplots(1, 2 if by_tissue is not None else 1,
                             figsize=(14 if by_tissue is not None else 9, 7))
    if by_tissue is None:
        axes = [axes]
    else:
        axes = axes.flatten() if hasattr(axes, 'flatten') else [axes]
    
    # Panel 1: Overall
    top = overall.nlargest(20, "pct_total")
    colors = plt.cm.tab20(np.linspace(0, 1, len(top)))
    axes[0].barh(range(len(top)), top["pct_total"].values[::-1], color=colors[::-1])
    axes[0].set_yticks(range(len(top)))
    axes[0].set_yticklabels(top["cell_type"].values[::-1], fontsize=8)
    axes[0].set_xlabel("% of cells")
    axes[0].set_title(f"{lineage_name} — Cell Type Proportions\n"
                      f"N={n1:,} (donor_lung + biopsy)")
    axes[0].invert_yaxis()
    
    # Panel 2: By tissue
    if by_tissue is not None and len(axes) > 1:
        top_ct = list(overall.nlargest(15, "n_cells")["cell_type"])
        bt = by_tissue[by_tissue["cell_type"].isin(top_ct)].copy()
        if len(bt) > 0:
            pivot = bt.pivot_table(index="tissue", columns="cell_type",
                                   values="pct_in_tissue", aggfunc="sum", fill_value=0)
            pivot.plot(kind="bar", stacked=True, ax=axes[1], colormap="tab20",
                       width=0.8)
            axes[1].set_ylabel("% in tissue")
            axes[1].set_title(f"{lineage_name} — Proportions by Tissue")
            axes[1].legend(title="", bbox_to_anchor=(1.02, 1), loc="upper left",
                           fontsize=7)
            axes[1].tick_params(axis='x', rotation=30)
    
    plt.tight_layout()
    pdf_file = OUTPUT_DIR / f"cell_proportions_{lineage_name.lower()}.pdf"
    fig.savefig(pdf_file, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  [{lineage_name}]  ✓ PDF: {pdf_file.name}")
    
    return {"overall": overall, "by_tissue": by_tissue, "n_cells": n1,
            "ct_col": ct_col, "n_ct": len(ct_counts)}


# ── Main ────────────────────────────────────────────────────────────────────
all_overall = []
all_by_tissue = []

for name, fpath in LINEAGE_PATHS.items():
    print(f"\n{'═'*50} {name} {'═'*50}")
    
    if not Path(fpath).exists():
        print(f"  [{name}] SKIP: file not found: {fpath}")
        continue
    
    try:
        print(f"  Loading: {Path(fpath).name} ...")
        adata = sc.read_h5ad(fpath)
        print(f"  Shape: {adata.shape}")
    except Exception as e:
        print(f"  [{name}] LOAD ERROR: {e}")
        continue
    
    result = compute_and_plot(adata, name)
    if result is None:
        del adata; gc.collect()
        continue
    
    if result["overall"] is not None:
        all_overall.append(result["overall"])
    if result["by_tissue"] is not None:
        all_by_tissue.append(result["by_tissue"])
    
    del adata; gc.collect()

# ── Combined CSVs ───────────────────────────────────────────────────────────
if all_overall:
    df_overall = pd.concat(all_overall, ignore_index=True)
    df_overall.to_csv(OUTPUT_DIR / "cell_proportions_all_lineages_overall.csv", index=False)
    print(f"\n✓ Overall CSV: {len(df_overall):,} rows")

if all_by_tissue:
    df_by_tissue = pd.concat(all_by_tissue, ignore_index=True)
    df_by_tissue.to_csv(OUTPUT_DIR / "cell_proportions_all_lineages_by_tissue.csv", index=False)
    print(f"✓ By-tissue CSV: {len(df_by_tissue):,} rows")

# ── Summary ─────────────────────────────────────────────────────────────────
print(f"\n{'═'*50} SUMMARY {'═'*50}")
for name in LINEAGE_PATHS:
    found = [d for d in all_overall if d["lineage"].iloc[0] == name]
    if found:
        d = found[0]
        n = d["n_cells"].sum()
        print(f"  {name:<25}: {n:>8,} cells  ({len(d):>3} CTs)")
    else:
        print(f"  {name:<25}: SKIPPED")

print(f"\nDone. Output: {OUTPUT_DIR}")
