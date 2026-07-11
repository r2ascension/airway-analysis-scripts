#!/usr/bin/env python3
"""Prepare cross-lineage L2/L3 cell communication inputs.

Loads obs from all 7 lineage full-gene h5ad files, builds a unified metadata table
with L2/L3 cell type annotations, creates tissue-based healthy site contrasts,
and exports subset AnnData files compatible with the existing LIANA / CellPhoneDB /
CellChat L2/L3 runners (05b / 05c / 06a).

Cross-lineage by construction: all 7 lineages are pooled, so sender-receiver pairs
span epithelial ↔ myeloid ↔ stromal ↔ lymphoid.

Usage::

    BASE_ENV=/home/h2048/miniconda3/envs/scarches_stable
    OVERLAY=/home/h2048/temp/cellcomm_overlay_20260526/site-packages
    export PYTHONPATH="${OVERLAY}:/home/h2048/script/py"
    "${BASE_ENV}/bin/python" \\
        /home/h2048/script/py/lineage_ccc/prepare_cross_lineage_ccc_20260608.py \\
        --out-dir /home/h2048/data/py/20260608/cross_lineage_ccc
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

REPO_ROOT = Path("/home/h2048")

# tissue → site_group mapping
TISSUE_TO_SITE: dict[str, str] = {
    "nose": "upper_airway",
    "nasal": "upper_airway",
    "sinus": "upper_airway",
    "respiratory airway": "bronchial",
    "bronchial": "bronchial",
    "lung parenchyma": "distal_lung",
    "distal lung": "distal_lung",
    "distal_lung": "distal_lung",
    "lung": "distal_lung",
    "lower airway": "bronchial",
}

HEALTHY_LABELS = {"healthy", "control", "normal", "non-diseased", "nondiseased", "donor", "unknown"}

CONTRAST_DEFS: list[dict[str, object]] = [
    {
        "suffix": "upper_vs_bronchial",
        "left_sites": ["upper_airway"],
        "right_sites": ["bronchial"],
        "left_label": "upper_airway",
        "right_label": "bronchial",
    },
    {
        "suffix": "upper_vs_distal_lung",
        "left_sites": ["upper_airway"],
        "right_sites": ["distal_lung"],
        "left_label": "upper_airway",
        "right_label": "distal_lung",
    },
    {
        "suffix": "bronchial_vs_distal_lung",
        "left_sites": ["bronchial"],
        "right_sites": ["distal_lung"],
        "left_label": "bronchial",
        "right_label": "distal_lung",
    },
]

MIN_CELLS_PER_SAMPLE = 5
MIN_SAMPLES_PER_GROUP = 2

# Lineage h5ad registry (same as run_lineage_ccc_multimethod_20260608.sh)
LINEAGE_H5ADS: dict[str, Path] = {
    "bcell": REPO_ROOT / "data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/bcell_tissue_comparison_final_fullgene.h5ad",
    "tnk": REPO_ROOT / "data/R/0508/tnk_tissue_comparison_v2_6_4_rm_choir23_28_31_41_ofa41_66_20260508/tnk_tissue_comparison_final_fullgene.h5ad",
    "myeloid": REPO_ROOT / "data/R/0416/myeloid_tissue_comparison_v1_2_3_20260416/myeloid_tissue_comparison_final_fullgene.h5ad",
    "epithelial": REPO_ROOT / "data/py/20260531/main_lineage_h5ad_cleanup_20260531/epithelial/epithelial_tissue_comparison_final_fullgene_cleaned_l3refined_20260531.h5ad",
    "endothelial": REPO_ROOT / "data/R/0508/stromal_endothelial_tissue_comparison_v1_1_2_rm_choir6_52_20260508/stromal_endothelial_tissue_comparison_final_fullgene.h5ad",
    "fibroblast": REPO_ROOT / "data/R/0408/stromal_fibroblast_tissue_comparison_v1_0/stromal_fibroblast_tissue_comparison_final.h5ad",
    "smc": REPO_ROOT / "data/R/0408/stromal_smc_tissue_comparison_v1_0/stromal_smc_tissue_comparison_final.h5ad",
}

# obs columns to extract from each lineage h5ad
OBS_COLUMNS = [
    "sample",
    "tissue",
    "COVID_status",
    "lung_condition",
    "condition",
    "disease",
    "disease_level_2",
    "cell_type_L2",
    "cell_type_L3",
    "cell_type",
    "Annotation",
    "CellType",
    "Location",
]

# column candidates for health status (ordered by preference)
HEALTH_COL_CANDIDATES = ["COVID_status", "lung_condition", "condition", "disease", "disease_level_2"]

# column candidates for sample
SAMPLE_COL_CANDIDATES = ["sample", "sample_id", "donor", "Sample"]

# column candidates for tissue
TISSUE_COL_CANDIDATES = ["tissue", "tissue_type", "tissue_level_2", "Location", "Tissue"]


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def _find_column(columns: list[str], candidates: list[str]) -> Optional[str]:
    for c in candidates:
        if c in columns:
            return c
    return None


def _map_site_group(tissue_values: pd.Series) -> pd.Series:
    return tissue_values.astype(str).str.lower().map(TISSUE_TO_SITE).fillna("unknown")


def _is_healthy(condition_values: pd.Series) -> pd.Series:
    mapped = condition_values.astype(str).str.lower().map(
        {v.lower(): True for v in HEALTHY_LABELS}
    )
    return mapped.fillna(False)


def _sanitize_celltype(values: pd.Series) -> pd.Series:
    out = values.astype(str).str.strip()
    out = out.where(out.str.len() > 0, other=pd.NA)
    out = out.where(~out.str.lower().isin(["unknown", "nan", "", "none", "null"]), other=pd.NA)
    return out


def _load_lineage_obs(h5ad_path: Path, lineage_name: str) -> pd.DataFrame:
    """Load obs from a lineage h5ad using anndata backed mode (avoids loading full expression)."""
    import anndata as ad

    print(f"  Loading obs from {h5ad_path} ...")
    adata = ad.read_h5ad(h5ad_path, backed="r")
    try:
        available_cols = list(adata.obs.columns)

        # Determine which columns to read
        sample_col = _find_column(available_cols, SAMPLE_COL_CANDIDATES)
        tissue_col = _find_column(available_cols, TISSUE_COL_CANDIDATES)
        health_col = _find_column(available_cols, HEALTH_COL_CANDIDATES)

        has_l2 = "cell_type_L2" in available_cols
        has_l3 = "cell_type_L3" in available_cols

        # Build dataframe
        df = pd.DataFrame(index=range(adata.n_obs))

        # Read index (cell barcodes)
        df["cell_id"] = adata.obs_names.astype(str).tolist()

        # Read sample
        if sample_col:
            df["sample"] = adata.obs[sample_col].astype(str).tolist()
        else:
            df["sample"] = "unknown"

        # Read tissue
        if tissue_col:
            df["tissue_raw"] = adata.obs[tissue_col].astype(str).tolist()
        else:
            df["tissue_raw"] = "unknown"

        # Read condition
        if health_col:
            df["condition_raw"] = adata.obs[health_col].astype(str).tolist()
        else:
            df["condition_raw"] = "unknown"

        # Read cell_type_L2 and L3
        if has_l2:
            df["cell_type_L2"] = adata.obs["cell_type_L2"].astype(str).tolist()
        else:
            df["cell_type_L2"] = pd.NA

        if has_l3:
            df["cell_type_L3"] = adata.obs["cell_type_L3"].astype(str).tolist()
        else:
            df["cell_type_L3"] = pd.NA

        # Read original cell_type as fallback
        ct_col = _find_column(available_cols, ["cell_type", "Annotation", "CellType"])
        if ct_col:
            df["cell_type_original"] = adata.obs[ct_col].astype(str).tolist()
        else:
            df["cell_type_original"] = pd.NA

        n_cells = adata.n_obs
    finally:
        adata.file.close()

    df["source_lineage"] = lineage_name
    print(f"    n_cells={n_cells}, L2={has_l2}, L3={has_l3}")
    return df


def _load_all_lineage_obs() -> pd.DataFrame:
    """Load obs from all 7 lineage h5ads and combine."""
    frames: list[pd.DataFrame] = []
    for lineage_name, h5ad_path in LINEAGE_H5ADS.items():
        if not h5ad_path.exists():
            print(f"  WARNING: {lineage_name} h5ad not found at {h5ad_path}")
            continue
        try:
            df = _load_lineage_obs(h5ad_path, lineage_name)
            frames.append(df)
        except Exception as exc:
            print(f"  ERROR loading {lineage_name}: {exc}")
            continue

    combined = pd.concat(frames, ignore_index=True)
    print(f"  Combined: {len(combined)} cells from {len(frames)} lineages")
    return combined


# ---------------------------------------------------------------------------
# Main logic
# ---------------------------------------------------------------------------
def prepare_cross_lineage(
    out_dir: Path,
    *,
    max_cells_per_side_celltype: int = 300,
    random_state: int = 42,
) -> Path:
    import scanpy as sc
    import anndata as ad

    ad.settings.allow_write_nullable_strings = True

    out_dir.mkdir(parents=True, exist_ok=True)
    prepared_dir = out_dir / "prepared"
    prepared_dir.mkdir(parents=True, exist_ok=True)

    # ---- Step 1: Load all lineage obs ----
    print("Step 1: Loading obs from all lineage h5ads ...")
    obs_all = _load_all_lineage_obs()

    # ---- Step 2: Map site groups and health ----
    print("Step 2: Mapping site groups and health status ...")
    obs_all["site_group"] = _map_site_group(obs_all["tissue_raw"])
    obs_all["is_healthy"] = _is_healthy(obs_all["condition_raw"])

    print(f"  site_groups: {obs_all['site_group'].value_counts().to_dict()}")
    print(f"  healthy: {obs_all['is_healthy'].sum()} / {len(obs_all)}")

    # ---- Step 3: Clean L2/L3 annotations ----
    print("Step 3: Cleaning L2/L3 annotations ...")
    obs_all["L2_clean"] = _sanitize_celltype(obs_all["cell_type_L2"])
    obs_all["L3_clean"] = _sanitize_celltype(obs_all["cell_type_L3"])

    n_l2 = obs_all["L2_clean"].notna().sum()
    n_l3 = obs_all["L3_clean"].notna().sum()
    print(f"  L2 valid: {n_l2} / {len(obs_all)}")
    print(f"  L3 valid: {n_l3} / {len(obs_all)}")

    if n_l2 > 0:
        print(f"  L2 types: {sorted(obs_all['L2_clean'].dropna().unique())}")
    if n_l3 > 0:
        l3_types = sorted(obs_all["L3_clean"].dropna().unique())
        print(f"  L3 types ({len(l3_types)}): showing first 30")
        for ct in l3_types[:30]:
            count = (obs_all["L3_clean"] == ct).sum()
            print(f"    {ct}: {count}")

    # ---- Step 4: Build contrasts and export ----
    print("Step 4: Building cross-lineage contrasts and exporting ...")

    levels: dict[str, str] = {}
    if n_l2 > 0:
        levels["L2"] = "L2_clean"
    if n_l3 > 0:
        levels["L3"] = "L3_clean"

    manifest_rows: list[dict[str, object]] = []

    for contrast in CONTRAST_DEFS:
        left_sites = list(contrast["left_sites"])
        right_sites = list(contrast["right_sites"])
        suffix = contrast["suffix"]

        # Filter to healthy cells in these sites
        healthy = obs_all["is_healthy"]
        site_mask = obs_all["site_group"].isin(left_sites + right_sites)
        cell_mask = healthy & site_mask

        n_subset = cell_mask.sum()
        if n_subset == 0:
            print(f"  SKIP {suffix}: no healthy cells in these sites")
            continue

        # Check sample counts per side
        left_side = obs_all["site_group"].isin(left_sites)
        right_side = obs_all["site_group"].isin(right_sites)

        left_samples = obs_all.loc[cell_mask & left_side, "sample"].nunique()
        right_samples = obs_all.loc[cell_mask & right_side, "sample"].nunique()

        if left_samples < MIN_SAMPLES_PER_GROUP or right_samples < MIN_SAMPLES_PER_GROUP:
            print(
                f"  SKIP {suffix}: insufficient samples "
                f"left={left_samples} right={right_samples}"
            )
            continue

        contrast_id = f"healthy_{suffix}"
        contrast_dir = prepared_dir / contrast_id
        contrast_dir.mkdir(parents=True, exist_ok=True)

        print(f"\n  CONTRAST: {contrast_id}")
        print(f"    left_sites={left_sites}, right_sites={right_sites}")
        print(f"    n_healthy_cells={n_subset}, left_samples={left_samples}, right_samples={right_samples}")

        for level, ct_col in levels.items():
            level_dir = contrast_dir / level
            level_dir.mkdir(parents=True, exist_ok=True)

            # Build level-specific subset
            level_mask = cell_mask & obs_all[ct_col].notna()
            level_obs = obs_all.loc[level_mask].copy()

            # Assign contrast_side
            level_obs["contrast_side"] = "unknown"
            level_obs.loc[level_obs["site_group"].isin(left_sites), "contrast_side"] = "left"
            level_obs.loc[level_obs["site_group"].isin(right_sites), "contrast_side"] = "right"
            level_obs["comm_celltype"] = level_obs[ct_col].values

            # Count eligible cell types (need >=1 cell in both sides)
            eligible = []
            for ct_name in sorted(level_obs["comm_celltype"].dropna().unique()):
                ct_mask = level_obs["comm_celltype"] == ct_name
                left_ct = (ct_mask & (level_obs["contrast_side"] == "left")).sum()
                right_ct = (ct_mask & (level_obs["contrast_side"] == "right")).sum()
                left_ct_samples = level_obs.loc[
                    ct_mask & (level_obs["contrast_side"] == "left"), "sample"
                ].nunique()
                right_ct_samples = level_obs.loc[
                    ct_mask & (level_obs["contrast_side"] == "right"), "sample"
                ].nunique()
                if (
                    left_ct >= 1
                    and right_ct >= 1
                    and left_ct_samples >= MIN_SAMPLES_PER_GROUP
                    and right_ct_samples >= MIN_SAMPLES_PER_GROUP
                ):
                    eligible.append(ct_name)

            n_eligible = len(eligible)
            print(f"    {level}: n_cells={len(level_obs)}, n_eligible_ct={n_eligible}")

            if n_eligible < 2:
                row = {
                    "contrast_id": contrast_id,
                    "contrast_group": "healthy_lineage_site",
                    "level": level,
                    "status": "blocked",
                    "prepared_dir": str(level_dir),
                    "celltype_col": ct_col,
                    "n_cells": int(len(level_obs)),
                    "n_eligible_celltypes": n_eligible,
                    "left_label": str(contrast["left_label"]),
                    "right_label": str(contrast["right_label"]),
                    "left_sites": "+".join(left_sites),
                    "right_sites": "+".join(right_sites),
                    "left_disease_groups": "healthy",
                    "right_disease_groups": "healthy",
                    "analysis_compartments": "upper_airway+lower_airway+lung_parenchyma",
                    "h5ad_subset": "",
                    "counts_mtx": "",
                    "genes_tsv": "",
                    "barcodes_tsv": "",
                    "cell_metadata_tsv": "",
                    "n_export_cells": 0,
                }
                manifest_rows.append(row)
                continue

            # Filter to eligible cell types
            export_obs = level_obs.loc[level_obs["comm_celltype"].isin(eligible)].copy()

            # Downsample if needed
            target_per_ct_side = max_cells_per_side_celltype
            n_target = target_per_ct_side * n_eligible * 2
            if len(export_obs) > n_target:
                rng = np.random.RandomState(random_state)
                keep_idx = rng.choice(
                    export_obs.index,
                    size=n_target,
                    replace=False,
                )
                export_obs = export_obs.loc[keep_idx]

            n_export = len(export_obs)
            print(f"    {level}: exporting {n_export} cells ({n_eligible} cell types)")

            # Export cell metadata TSV (needed by CellPhoneDB / CellChat)
            meta_path = level_dir / "cell_metadata.tsv.gz"
            meta_df = pd.DataFrame({
                "cell_id": export_obs["cell_id"].astype(str).values,
                "contrast_side": export_obs["contrast_side"].astype(str).values,
                "comm_celltype": export_obs["comm_celltype"].astype(str).values,
                "sample": export_obs["sample"].astype(str).values,
                "source_lineage": export_obs["source_lineage"].astype(str).values,
            })
            meta_df.to_csv(meta_path, sep="\t", index=False, compression="gzip")

            # Export cell assignments TSV
            assign_path = level_dir / "cell_assignments.tsv.gz"
            export_obs[["cell_id", "contrast_side", "comm_celltype", "sample", "source_lineage"]].to_csv(
                assign_path, sep="\t", index=False, compression="gzip"
            )

            # Check if we can build a proper subset h5ad
            # For cross-lineage, we need a combined h5ad with all cells across lineages
            # We'll create a merged subset by loading from each lineage separately
            adata_path = level_dir / "adata_subset.h5ad"

            if not adata_path.exists():
                print(f"    {level}: building cross-lineage subset h5ad ...")
                _export_cross_lineage_subset(
                    export_obs, adata_path, level_dir, random_state=random_state
                )

            row: dict[str, object] = {
                "contrast_id": contrast_id,
                "contrast_group": "healthy_lineage_site",
                "level": level,
                "status": "ready",
                "prepared_dir": str(level_dir),
                "celltype_col": ct_col,
                "n_cells": int(len(level_obs)),
                "n_eligible_celltypes": n_eligible,
                "left_label": str(contrast["left_label"]),
                "right_label": str(contrast["right_label"]),
                "left_sites": "+".join(left_sites),
                "right_sites": "+".join(right_sites),
                "left_disease_groups": "healthy",
                "right_disease_groups": "healthy",
                "analysis_compartments": "upper_airway+lower_airway+lung_parenchyma",
                "h5ad_subset": str(adata_path),
                "counts_mtx": "",
                "genes_tsv": "",
                "barcodes_tsv": "",
                "cell_metadata_tsv": str(meta_path),
                "n_export_cells": n_export,
            }
            manifest_rows.append(row)

    # ---- Step 5: Write manifest ----
    manifest_path = out_dir / "prepared_inputs_manifest.tsv"
    manifest = pd.DataFrame(manifest_rows)
    if manifest.empty:
        manifest = pd.DataFrame(
            columns=[
                "contrast_id", "contrast_group", "level", "status",
                "prepared_dir", "celltype_col", "n_cells", "n_eligible_celltypes",
                "left_label", "right_label", "left_sites", "right_sites",
                "left_disease_groups", "right_disease_groups",
                "analysis_compartments",
                "h5ad_subset", "counts_mtx", "genes_tsv", "barcodes_tsv",
                "cell_metadata_tsv", "n_export_cells",
            ]
        )
    manifest.to_csv(manifest_path, sep="\t", index=False)
    print(f"\nManifest: {manifest_path}")
    print(f"  Ready: {(manifest['status'] == 'ready').sum()}")
    print(f"  Blocked: {(manifest['status'] != 'ready').sum()}")

    # Write summary
    summary = {
        "n_contrasts": int(manifest["contrast_id"].nunique()) if not manifest.empty else 0,
        "n_ready": int((manifest["status"] == "ready").sum()) if not manifest.empty else 0,
        "n_blocked": int((manifest["status"] != "ready").sum()) if not manifest.empty else 0,
        "levels": sorted(levels.keys()),
        "lineages_loaded": [
            name for name, path in LINEAGE_H5ADS.items() if path.exists()
        ],
    }
    with (out_dir / "prepare_summary.json").open("w") as f:
        json.dump(summary, f, indent=2)

    return manifest_path


def _export_cross_lineage_subset(
    export_obs: pd.DataFrame,
    adata_path: Path,
    level_dir: Path,
    *,
    random_state: int = 42,
) -> None:
    """Build a cross-lineage subset h5ad by loading cells from each lineage h5ad.

    Uses the intersection of genes across all lineages to create a merged AnnData.
    """
    import anndata as ad
    import scanpy as sc

    ad.settings.allow_write_nullable_strings = True

    lineage_cells: dict[str, list[str]] = {}
    for lineage_name in export_obs["source_lineage"].dropna().unique():
        cell_ids = export_obs.loc[
            export_obs["source_lineage"] == lineage_name, "cell_id"
        ].astype(str).tolist()
        if cell_ids:
            lineage_cells[lineage_name] = cell_ids

    if not lineage_cells:
        print("    WARNING: no lineage cells found for export")
        return

    # For cross-lineage, we need to find common genes.
    # Strategy: use the epithelial lineage as the gene reference (it has the most genes),
    # then intersect with other lineages.
    # If epithelial is not available, use the first available lineage.

    adatas: list["ad.AnnData"] = []
    common_genes: Optional[set[str]] = None

    for lineage_name, cell_ids in lineage_cells.items():
        h5ad_path = LINEAGE_H5ADS.get(lineage_name)
        if h5ad_path is None or not h5ad_path.exists():
            continue

        print(f"      loading {len(cell_ids)} cells from {lineage_name} ...")
        adata_full = sc.read_h5ad(h5ad_path, backed="r")

        # Find matching cells
        avail_cells = set(adata_full.obs_names.astype(str))
        matched_cells = [c for c in cell_ids if c in avail_cells]
        if not matched_cells:
            adata_full.file.close()
            continue

        adata_sub = adata_full[matched_cells].to_memory()
        adata_full.file.close()

        # Ensure counts layer
        if "counts" not in adata_sub.layers:
            if adata_sub.raw is not None:
                adata_sub.layers["counts"] = adata_sub.raw.X.copy()
            else:
                adata_sub.layers["counts"] = adata_sub.X.copy()

        # Track common genes
        genes = set(adata_sub.var_names.astype(str))
        if common_genes is None:
            common_genes = genes
        else:
            common_genes = common_genes & genes

        adatas.append(adata_sub)

    if not adatas:
        print("    WARNING: no lineage adatas loaded")
        return

    if common_genes is None or len(common_genes) < 100:
        print(f"    WARNING: common_genes={len(common_genes) if common_genes else 0}, using largest lineage genes")
        # Fallback: use genes from the lineage with most cells
        largest = max(adatas, key=lambda a: a.n_obs)
        common_genes = set(largest.var_names.astype(str))

    common_gene_list = sorted(common_genes)
    print(f"      common_genes={len(common_gene_list)}")

    # Subset each lineage adata to common genes and concatenate
    subsets: list["ad.AnnData"] = []
    for adata_sub in adatas:
        gene_mask = [g in common_gene_list for g in adata_sub.var_names.astype(str)]
        if sum(gene_mask) < 100:
            continue
        a = adata_sub[:, gene_mask].copy()
        # Align gene order
        a = a[:, common_gene_list].copy()
        subsets.append(a)

    if not subsets:
        print("    WARNING: no subsets after gene intersection")
        return

    merged = ad.concat(subsets, join="inner", index_unique=None)

    # Add metadata columns
    merged.obs["contrast_side"] = export_obs.set_index("cell_id").loc[
        merged.obs_names.astype(str), "contrast_side"
    ].values
    merged.obs["comm_celltype"] = export_obs.set_index("cell_id").loc[
        merged.obs_names.astype(str), "comm_celltype"
    ].values
    if "sample" in export_obs.columns:
        merged.obs["sample"] = export_obs.set_index("cell_id").loc[
            merged.obs_names.astype(str), "sample"
        ].values

    # Save
    merged.write_h5ad(adata_path, compression="gzip")
    print(f"      wrote {adata_path} ({merged.n_obs} cells × {merged.n_vars} genes)")


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Prepare cross-lineage L2/L3 cell communication inputs."
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=REPO_ROOT / "data/py/20260608/cross_lineage_ccc",
        help="Output root directory",
    )
    parser.add_argument(
        "--max-cells-per-side-celltype",
        type=int,
        default=300,
        help="Max cells per side×celltype combo (downsample)",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    manifest_path = prepare_cross_lineage(
        out_dir=args.out_dir,
        max_cells_per_side_celltype=args.max_cells_per_side_celltype,
    )
    print(f"\nDone. Manifest: {manifest_path}")


if __name__ == "__main__":
    main()
