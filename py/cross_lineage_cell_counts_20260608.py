#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Extract L1/L2/L3 cell counts per tissue across all 7 healthy-tissue lineages.
Uses h5py for fast obs-only reading.

Produces:
  - cross_lineage_cell_counts_L1_L2_L3.tsv  — full matrix
  - cross_lineage_cell_composition_report.md — human-readable summary
"""

from __future__ import annotations

import logging
from pathlib import Path

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)
OUTPUT_DIR = Path("/home/h2048/data/py/20260608/cross_lineage_milopy_synthesis")
TISSUE_ORDER = ["nose", "sinus", "respiratory airway", "lung parenchyma"]

# ── Lineage config ────────────────────────────────────────────────────────

LINEAGES = [
    {
        "lineage": "B_cell",
        "h5ad": "/home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/bcell_tissue_comparison_final_fullgene.h5ad",
        "tissue_col": "tissue",
        "l2_col": "cell_type_L2",
        "l3_col": "cell_type_L3",
        "l1_col": None,
        "l1_name": "B_cell",
    },
    {
        "lineage": "TNK",
        "h5ad": "/home/h2048/data/R/0508/tnk_tissue_comparison_v2_6_4_rm_choir23_28_31_41_ofa41_66_20260508/tnk_tissue_comparison_final_fullgene.h5ad",
        "tissue_col": "tissue",
        "l2_col": "cell_type_L2",
        "l3_col": "cell_type_L3",
        "l1_col": None,
        "l1_name": "TNK",
    },
    {
        "lineage": "Myeloid",
        "h5ad": "/home/h2048/data/R/0416/myeloid_tissue_comparison_v1_2_3_20260416/myeloid_tissue_comparison_final_fullgene.h5ad",
        "tissue_col": "tissue",
        "l2_col": "cell_type_L2",
        "l3_col": "cell_type_L3",
        "l1_col": None,
        "l1_name": "Myeloid",
    },
    {
        "lineage": "Epithelial",
        "h5ad": "/home/h2048/data/py/20260531/main_lineage_h5ad_cleanup_20260531/epithelial/epithelial_tissue_comparison_final_fullgene_cleaned_l3refined_20260531.h5ad",
        "tissue_col": "tissue",
        "l2_col": "cell_type_L2",
        "l3_col": "cell_type_L3",
        "l1_col": None,
        "l1_name": "Epithelial",
    },
    {
        "lineage": "Endothelial",
        "h5ad": "/home/h2048/data/R/0508/stromal_endothelial_tissue_comparison_v1_1_2_rm_choir6_52_20260508/stromal_endothelial_tissue_comparison_final_fullgene.h5ad",
        "tissue_col": "tissue",
        "l2_col": "cell_type_L2",
        "l3_col": "cell_type_L3",
        "l1_col": "cell_type_L1",
        "l1_name": None,
    },
    {
        "lineage": "Fibroblast",
        "h5ad": "/home/h2048/data/R/0414/stromal_fibroblast_tissue_comparison_v1_1_1_rm_choir_20260414/stromal_fibroblast_tissue_comparison_final_fullgene.h5ad",
        "tissue_col": "tissue",
        "l2_col": "cell_type_L2",
        "l3_col": "cell_type_L3",
        "l1_col": "cell_type_L1",
        "l1_name": None,
    },
    {
        "lineage": "SMC_Pericyte",
        "h5ad": "/home/h2048/data/R/0414/stromal_smc_tissue_comparison_v1_1_1_neuronlike_20260414/stromal_smc_tissue_comparison_final_fullgene.h5ad",
        "tissue_col": "tissue",
        "l2_col": "cell_type_L2",
        "l3_col": "cell_type_L3",
        "l1_col": "cell_type_L1",
        "l1_name": None,
    },
]


def read_obs_backed(h5ad_path: str, columns: list[str]) -> pd.DataFrame:
    """Read obs columns using anndata backed mode (reads only metadata, not X)."""
    import anndata as ad
    adata = ad.read_h5ad(h5ad_path, backed="r")
    existing = [c for c in columns if c in adata.obs.columns]
    obs = adata.obs[existing].copy()
    for c in columns:
        if c not in existing:
            obs[c] = "__MISSING__"
    adata.file.close()
    return obs


def compute_cell_counts(cfg: dict) -> pd.DataFrame:
    """Compute cell counts for a single lineage across all levels."""
    cols_needed = [cfg["tissue_col"], cfg["l2_col"], cfg["l3_col"]]
    if cfg["l1_col"]:
        cols_needed.append(cfg["l1_col"])
    cols_needed = list(set(cols_needed))

    obs = read_obs_backed(cfg["h5ad"], cols_needed)
    n_total_raw = len(obs)

    tissue_col = cfg["tissue_col"]

    # Filter to healthy tissues
    healthy_tissues = set(TISSUE_ORDER)
    obs = obs[obs[tissue_col].isin(healthy_tissues)].copy()
    n_total = len(obs)
    logger.info("    %d of %d cells in healthy tissues", n_total, n_total_raw)

    # Derive L1
    if cfg["l1_col"] and cfg["l1_col"] in obs.columns:
        obs["L1"] = obs[cfg["l1_col"]].astype(str)
    else:
        obs["L1"] = cfg["l1_name"]

    obs["L2"] = obs[cfg["l2_col"]].astype(str)
    obs["L3"] = obs[cfg["l3_col"]].astype(str)
    obs["tissue"] = obs[tissue_col].astype(str)

    records = []

    # L1
    l1_counts = obs.groupby(["L1", "tissue"], observed=False).size().reset_index(name="n_cells")
    l1_counts["level"] = "L1"
    l1_counts["cell_type"] = l1_counts["L1"]
    l1_counts["lineage"] = cfg["lineage"]
    records.append(l1_counts)

    # L2
    l2_counts = obs.groupby(["L2", "tissue"], observed=False).size().reset_index(name="n_cells")
    l2_counts["level"] = "L2"
    l2_counts["cell_type"] = l2_counts["L2"]
    l2_counts["lineage"] = cfg["lineage"]
    records.append(l2_counts)

    # L3
    l3_counts = obs.groupby(["L3", "tissue"], observed=False).size().reset_index(name="n_cells")
    l3_counts["level"] = "L3"
    l3_counts["cell_type"] = l3_counts["L3"]
    l3_counts["lineage"] = cfg["lineage"]
    records.append(l3_counts)

    combined = pd.concat(records, ignore_index=True)
    combined["n_total_lineage"] = n_total
    return combined


def compute_tissue_proportions(df: pd.DataFrame) -> pd.DataFrame:
    """Compute tissue proportions for each cell type at each level."""
    props = []
    for (lineage, level, cell_type), group in df.groupby(
        ["lineage", "level", "cell_type"]
    ):
        total = group["n_cells"].sum()
        for _, row in group.iterrows():
            props.append(
                {
                    "lineage": lineage,
                    "level": level,
                    "cell_type": cell_type,
                    "tissue": row["tissue"],
                    "n_cells": row["n_cells"],
                    "total_cells": total,
                    "frac_of_celltype": row["n_cells"] / total if total > 0 else 0,
                }
            )
    return pd.DataFrame(props)


def generate_report(df: pd.DataFrame, props: pd.DataFrame) -> str:
    """Generate L1/L2/L3 cell composition report."""
    lines = []
    lines.append("# Cross-Lineage Cell Composition: L1/L2/L3 by Tissue\n")

    # ── L1 totals ──
    lines.append("## Overall L1 Lineage Totals\n")
    l1_totals = (
        df[df["level"] == "L1"]
        .groupby(["lineage", "tissue"])["n_cells"]
        .sum()
        .unstack(fill_value=0)
    )
    for tissue in TISSUE_ORDER:
        if tissue not in l1_totals.columns:
            l1_totals[tissue] = 0
    l1_totals = l1_totals[TISSUE_ORDER]
    l1_totals["total"] = l1_totals.sum(axis=1)

    lines.append("| Lineage | Nose | Sinus | Resp. Airway | Lung Parenchyma | **Total** |")
    lines.append("|---------|------|-------|-------------|-----------------|-----------|")
    for lineage in sorted(l1_totals.index):
        row = l1_totals.loc[lineage]
        lines.append(
            f"| {lineage} | {int(row['nose']):,} | {int(row['sinus']):,} | "
            f"{int(row['respiratory airway']):,} | {int(row['lung parenchyma']):,} | "
            f"**{int(row['total']):,}** |"
        )
    grand = l1_totals.sum()
    lines.append(
        f"| **TOTAL** | **{int(grand['nose']):,}** | **{int(grand['sinus']):,}** | "
        f"**{int(grand['respiratory airway']):,}** | **{int(grand['lung parenchyma']):,}** | "
        f"**{int(grand['total']):,}** |"
    )
    lines.append("")

    # ── L1 tissue proportion ──
    lines.append("## L1 Tissue Proportion (% of lineage)\n")
    lines.append("| Lineage | Nose % | Sinus % | Resp. Airway % | Lung % |")
    lines.append("|---------|--------|---------|---------------|--------|")
    for lineage in sorted(l1_totals.index):
        row = l1_totals.loc[lineage]
        total = row["total"]
        lines.append(
            f"| {lineage} | {row['nose']/total*100:.1f} | {row['sinus']/total*100:.1f} | "
            f"{row['respiratory airway']/total*100:.1f} | {row['lung parenchyma']/total*100:.1f} |"
        )
    lines.append("")

    # ── L2 details ──
    lines.append("## L2 Cell Composition\n")
    for lineage in sorted(df["lineage"].unique()):
        ldf = df[(df["level"] == "L2") & (df["lineage"] == lineage)]
        pivot = ldf.pivot_table(
            index="cell_type", columns="tissue", values="n_cells",
            fill_value=0, aggfunc="sum",
        )
        for tissue in TISSUE_ORDER:
            if tissue not in pivot.columns:
                pivot[tissue] = 0
        pivot = pivot[TISSUE_ORDER]
        pivot["total"] = pivot.sum(axis=1)
        pivot = pivot.sort_values("total", ascending=False)

        lines.append(f"### {lineage} — L2 ({int(pivot['total'].sum()):,} cells)\n")
        lines.append("| Cell Type (L2) | Nose | Sinus | Resp. Airway | Lung | **Total** |")
        lines.append("|---------------|------|-------|-------------|------|-----------|")
        for ct, row in pivot.iterrows():
            lines.append(
                f"| {ct} | {int(row['nose']):,} | {int(row['sinus']):,} | "
                f"{int(row['respiratory airway']):,} | {int(row['lung parenchyma']):,} | "
                f"**{int(row['total']):,}** |"
            )
        lines.append("")

    # ── L3 key findings ──
    lines.append("## L3 Tissue-Biased Cell Types (>70% from single tissue)\n")
    l3_props = props[props["level"] == "L3"].copy()
    biased = l3_props[
        (l3_props["frac_of_celltype"] > 0.7) & (l3_props["total_cells"] >= 10)
    ].sort_values("frac_of_celltype", ascending=False)

    lines.append("| Lineage | Cell Type (L3) | Dominant Tissue | % | Total Cells |")
    lines.append("|---------|---------------|-----------------|-----|-------------|")
    for _, row in biased.iterrows():
        lines.append(
            f"| {row['lineage']} | {row['cell_type']} | {row['tissue']} | "
            f"{row['frac_of_celltype']:.1%} | {int(row['total_cells']):,} |"
        )
    lines.append("")

    # ── Single-tissue restricted L3 ──
    lines.append("## L3 Cell Types Unique to a Single Tissue\n")
    l3_pivot = l3_props.pivot_table(
        index=["lineage", "cell_type"], columns="tissue",
        values="n_cells", fill_value=0, aggfunc="sum",
    )
    unique = []
    for (lin, ct), row in l3_pivot.iterrows():
        nonzero = [t for t in TISSUE_ORDER if row.get(t, 0) > 0]
        if len(nonzero) == 1 and row[nonzero[0]] >= 10:
            unique.append({
                "lineage": lin, "cell_type": ct,
                "only_in": nonzero[0], "n_cells": int(row[nonzero[0]]),
            })
    if unique:
        unique_df = pd.DataFrame(unique).sort_values("n_cells", ascending=False)
        lines.append("| Lineage | Cell Type (L3) | Only In | N Cells |")
        lines.append("|---------|---------------|---------|---------|")
        for _, row in unique_df.iterrows():
            lines.append(
                f"| {row['lineage']} | {row['cell_type']} | {row['only_in']} | "
                f"{row['n_cells']:,} |"
            )
    else:
        lines.append("No L3 cell types restricted to a single tissue.\n")
    lines.append("")

    # ── Tissue composition similarity (Jensen-Shannon) ──
    lines.append("## Tissue Composition Similarity (L2 Jensen-Shannon Distance)\n")
    lines.append("(Lower JS = more similar composition. Averaged across all lineages.)\n")
    js_records = []
    for lineage in sorted(df["lineage"].unique()):
        l2 = df[(df["level"] == "L2") & (df["lineage"] == lineage)]
        pivot = l2.pivot_table(
            index="cell_type", columns="tissue", values="n_cells",
            fill_value=0, aggfunc="sum",
        )
        for tissue in TISSUE_ORDER:
            if tissue not in pivot.columns:
                pivot[tissue] = 0
        prop = pivot.div(pivot.sum(axis=0), axis=1).fillna(0)

        for t1, t2 in [
            ("nose", "sinus"), ("nose", "respiratory airway"),
            ("nose", "lung parenchyma"), ("sinus", "respiratory airway"),
            ("sinus", "lung parenchyma"), ("respiratory airway", "lung parenchyma"),
        ]:
            if t1 in prop.columns and t2 in prop.columns:
                p, q = prop[t1].values, prop[t2].values
                m = (p + q) / 2
                kl_pm = np.sum(p * np.log((p + 1e-12) / (m + 1e-12)))
                kl_qm = np.sum(q * np.log((q + 1e-12) / (m + 1e-12)))
                js = np.sqrt(max(0, (kl_pm + kl_qm) / 2))
                js_records.append({
                    "lineage": lineage, "tissue_a": t1, "tissue_b": t2, "js_dist": js,
                })

    js_df = pd.DataFrame(js_records)
    js_avg = js_df.groupby(["tissue_a", "tissue_b"])["js_dist"].mean().reset_index()
    js_avg = js_avg.sort_values("js_dist")

    lines.append("| Tissue A | Tissue B | Mean JS Distance | Interpretation |")
    lines.append("|----------|----------|-----------------|----------------|")
    for _, row in js_avg.iterrows():
        interp = (
            "Very similar" if row["js_dist"] < 0.2
            else "Moderately similar" if row["js_dist"] < 0.4
            else "Moderately distinct" if row["js_dist"] < 0.6
            else "Very distinct"
        )
        lines.append(
            f"| {row['tissue_a']} | {row['tissue_b']} | {row['js_dist']:.4f} | {interp} |"
        )
    lines.append("")

    # ── Key findings ──
    lines.append("## Key Observations from Cell Composition\n")

    # Most tissue-biased lineage at L1
    l1_frac = props[props["level"] == "L1"].copy()
    max_fracs = l1_frac.groupby("lineage")["frac_of_celltype"].max()
    most_biased = max_fracs.idxmax()

    lines.append(
        f"1. **{most_biased}** has the most tissue-skewed distribution at L1 "
        f"({max_fracs[most_biased]:.1%} of cells in one tissue).\n"
    )

    # Number of L2 cell types per lineage
    l2_types = df[df["level"] == "L2"].groupby("lineage")["cell_type"].nunique()
    lines.append(
        f"2. **L2 resolution**: {int(l2_types.mean())} cell types on average per lineage "
        f"(range: {int(l2_types.min())}-{int(l2_types.max())}).\n"
    )

    # Number of L3 cell types per lineage
    l3_types = df[df["level"] == "L3"].groupby("lineage")["cell_type"].nunique()
    lines.append(
        f"3. **L3 resolution**: {int(l3_types.mean())} cell types on average per lineage "
        f"(range: {int(l3_types.min())}-{int(l3_types.max())}).\n"
    )

    # Most similar tissue pair
    most_similar = js_avg.iloc[0]
    lines.append(
        f"4. **Most similar tissue pair**: {most_similar['tissue_a']} ↔ {most_similar['tissue_b']} "
        f"(JS={most_similar['js_dist']:.4f}).\n"
    )

    # Most distinct tissue pair
    most_distinct = js_avg.iloc[-1]
    lines.append(
        f"5. **Most distinct tissue pair**: {most_distinct['tissue_a']} ↔ {most_distinct['tissue_b']} "
        f"(JS={most_distinct['js_dist']:.4f}).\n"
    )

    return "\n".join(lines)


def main():
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
    logger.info("=" * 60)
    logger.info("Cross-Lineage L1/L2/L3 Cell Count Extraction (h5py fast)")
    logger.info("=" * 60)
    logger.info("")

    all_counts = []
    for cfg in LINEAGES:
        logger.info("Processing %s (%s...)", cfg["lineage"], cfg["h5ad"].split("/")[-1][:50])
        try:
            counts = compute_cell_counts(cfg)
            all_counts.append(counts)
        except Exception as e:
            logger.error("  ⚠️  ERROR: %s", e)
            import traceback
            traceback.print_exc()
            continue

    df = pd.concat(all_counts, ignore_index=True)
    logger.info("\nTotal: %d rows across L1/L2/L3", len(df))

    props = compute_tissue_proportions(df)
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    # Save
    out_cols = ["lineage", "level", "cell_type", "tissue", "n_cells", "n_total_lineage"]
    df[out_cols].to_csv(
        OUTPUT_DIR / "cross_lineage_cell_counts_L1_L2_L3.tsv", sep="\t", index=False,
    )
    logger.info("  ✓ %s", OUTPUT_DIR / "cross_lineage_cell_counts_L1_L2_L3.tsv")

    props_out = ["lineage", "level", "cell_type", "tissue", "n_cells", "total_cells", "frac_of_celltype"]
    props[props_out].to_csv(
        OUTPUT_DIR / "cross_lineage_cell_composition_props.tsv", sep="\t", index=False,
    )
    logger.info("  ✓ %s", OUTPUT_DIR / "cross_lineage_cell_composition_props.tsv")

    report = generate_report(df, props)
    report_path = OUTPUT_DIR / "cross_lineage_cell_composition_report.md"
    report_path.write_text(report)
    logger.info("  ✓ %s", report_path)

    # Print summary
    logger.info("")
    logger.info("── L1 Totals ──")
    l1 = df[df["level"] == "L1"]
    for lineage in sorted(l1["lineage"].unique()):
        ldf = l1[l1["lineage"] == lineage]
        tissues_str = ", ".join(
            f"{t}: {int(n):,}"
            for t, n in sorted(
                zip(ldf["tissue"], ldf["n_cells"]),
                key=lambda x: TISSUE_ORDER.index(x[0]) if x[0] in TISSUE_ORDER else 99,
            )
        )
        logger.info(f"  {lineage}: {int(ldf['n_cells'].sum()):,} total ({tissues_str})")
    logger.info("  GRAND TOTAL: %d", int(l1["n_cells"].sum()))

    logger.info("")
    logger.info("Done. See report for full details.")


if __name__ == "__main__":
    main()
