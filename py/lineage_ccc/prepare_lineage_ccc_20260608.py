#!/usr/bin/env python3
"""Prepare per-lineage cell communication inputs.

For a single lineage full-gene h5ad:
1. Map tissue labels to site groups (upper_airway, bronchial, distal_lung)
2. Filter to healthy donors
3. Build tissue-based contrasts (left vs right)
4. For each contrast × annotation level (L2/L3), export a subset h5ad
   with ``contrast_side``, ``comm_celltype``, and raw counts.
5. Write a ``prepared_inputs_manifest.tsv`` compatible with
   the existing LIANA / CellPhoneDB / CellChat runners.

Usage::

    BASE_ENV=/home/h2048/miniconda3/envs/scarches_stable
    OVERLAY=/home/h2048/temp/cellcomm_overlay_20260526/site-packages
    export PYTHONPATH="${OVERLAY}:/home/h2048/script/py"
    "${BASE_ENV}/bin/python" \\
        /home/h2048/script/py/lineage_ccc/prepare_lineage_ccc_20260608.py \\
        --h5ad /path/to/lineage_fullgene.h5ad \\
        --lineage bcell \\
        --out-dir /home/h2048/data/py/20260608/lineage_ccc/bcell
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

# tissue → site_group mapping
TISSUE_TO_SITE: dict[str, str] = {
    "nose": "upper_airway",
    "nasal": "upper_airway",
    "sinus": "upper_airway",
    "respiratory airway": "bronchial",
    "bronchial": "bronchial",
    "lung parenchyma": "distal_lung",
    "distal_lung": "distal_lung",
    "distal lung": "distal_lung",
}

HEALTHY_LABELS = {"healthy", "Healthy", "control", "Control", "normal", "Normal"}

# column candidates for health status (ordered by preference)
HEALTH_COL_CANDIDATES = ["COVID_status", "lung_condition", "condition", "disease", "disease_level_2"]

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

# column name candidates (ordered by preference)
L2_COL_CANDIDATES = ["cell_type_L2", "Cell_Type_L2", "cell_type_level_2", "cell_type_scanvi_pred"]
L3_COL_CANDIDATES = ["cell_type_L3", "cell_type_level_3", "ann_finest_level", "cell_type_expert"]


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def _find_column(df: pd.DataFrame, candidates: list[str]) -> str | None:
    for c in candidates:
        if c in df.columns:
            return c
    return None


def _detect_tissue_column(df: pd.DataFrame) -> str:
    for c in ["tissue", "tissue_type", "tissue_level_2"]:
        if c in df.columns:
            return c
    raise KeyError("No tissue column found in h5ad.obs")


def _detect_condition_column(df: pd.DataFrame) -> str | None:
    for c in HEALTH_COL_CANDIDATES:
        if c in df.columns:
            return c
    return None


def _detect_sample_column(df: pd.DataFrame) -> str:
    for c in ["sample", "sample_id", "donor"]:
        if c in df.columns:
            return c
    raise KeyError("No sample column found in h5ad.obs")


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
    out = out.where(~out.str.lower().isin(["unknown", "nan", "", "none"]), other=pd.NA)
    return out


# ---------------------------------------------------------------------------
# Main logic
# ---------------------------------------------------------------------------
def prepare_lineage(
    h5ad_path: Path,
    lineage_name: str,
    out_dir: Path,
    *,
    max_cells_per_side_celltype: int = 500,
    random_state: int = 42,
) -> Path:
    import scanpy as sc

    out_dir.mkdir(parents=True, exist_ok=True)
    prepared_dir = out_dir / "prepared"
    prepared_dir.mkdir(parents=True, exist_ok=True)

    print(f"Loading {h5ad_path} ...")
    adata = sc.read_h5ad(h5ad_path, backed="r")

    # ---- detect columns ----
    tissue_col = _detect_tissue_column(adata.obs)
    sample_col = _detect_sample_column(adata.obs)
    cond_col = _detect_condition_column(adata.obs)
    l2_col = _find_column(adata.obs, L2_COL_CANDIDATES)
    l3_col = _find_column(adata.obs, L3_COL_CANDIDATES)

    has_counts = "counts" in adata.layers

    print(f"  n_obs={adata.n_obs}  n_var={adata.n_vars}")
    print(f"  tissue_col={tissue_col}  sample_col={sample_col}  cond_col={cond_col}")
    print(f"  L2_col={l2_col}  L3_col={l3_col}")
    print(f"  layers={list(adata.layers.keys())}  has_counts={has_counts}")
    tissues = adata.obs[tissue_col].unique()
    print(f"  tissues={list(tissues)}")

    # ---- build metadata dataframe ----
    obs_df = pd.DataFrame(index=adata.obs_names)
    obs_df["tissue_raw"] = adata.obs[tissue_col].astype(str).values
    obs_df["site_group"] = _map_site_group(obs_df["tissue_raw"]).values
    obs_df["sample"] = adata.obs[sample_col].astype(str).values

    if cond_col:
        obs_df["condition_raw"] = adata.obs[cond_col].astype(str).values
        obs_df["is_healthy"] = _is_healthy(obs_df["condition_raw"]).values
    else:
        obs_df["is_healthy"] = True  # assume all healthy if no condition column

    print(f"  healthy_cells={obs_df['is_healthy'].sum()} / {len(obs_df)}")
    print(f"  site_groups={obs_df['site_group'].value_counts().to_dict()}")

    # ---- determine viable levels ----
    levels: dict[str, str] = {}
    if l2_col:
        l2_raw = pd.Series(adata.obs[l2_col].astype(str).values, index=adata.obs_names)
        l2_clean = _sanitize_celltype(l2_raw)
        n_l2 = l2_clean.notna().sum()
        print(f"  L2 ct n_valid={n_l2}")
        if n_l2 > 0:
            levels["L2"] = l2_col
    if l3_col:
        l3_raw = pd.Series(adata.obs[l3_col].astype(str).values, index=adata.obs_names)
        l3_clean = _sanitize_celltype(l3_raw)
        n_l3 = l3_clean.notna().sum()
        print(f"  L3 ct n_valid={n_l3}")
        if n_l3 > 0:
            levels["L3"] = l3_col

    if not levels:
        print("ERROR: no usable cell type columns found")
        adata.file.close()
        return out_dir / "prepared_inputs_manifest.tsv"

    # ---- for each contrast and level, prepare subsets ----
    manifest_rows: list[dict[str, object]] = []

    for contrast in CONTRAST_DEFS:
        left_sites = list(contrast["left_sites"])
        right_sites = list(contrast["right_sites"])

        # check both sides have cells
        healthy = obs_df["is_healthy"]
        left_healthy = healthy & obs_df["site_group"].isin(left_sites)
        right_healthy = healthy & obs_df["site_group"].isin(right_sites)
        left_all = obs_df["site_group"].isin(left_sites)
        right_all = obs_df["site_group"].isin(right_sites)

        use_healthy = (left_healthy.sum() > 0 and right_healthy.sum() > 0)
        if not use_healthy:
            # fallback: use all cells
            if left_all.sum() == 0 or right_all.sum() == 0:
                print(
                    f"  SKIP {contrast['suffix']}: "
                    f"left_all={left_all.sum()} right_all={right_all.sum()}"
                )
                continue
            print(
                f"  FALLBACK {contrast['suffix']}: "
                f"healthy left={left_healthy.sum()} right={right_healthy.sum()}, "
                f"using ALL cells left={left_all.sum()} right={right_all.sum()}"
            )

        cell_mask = healthy if use_healthy else pd.Series(True, index=obs_df.index)
        n_left = (cell_mask & obs_df["site_group"].isin(left_sites)).sum()
        n_right = (cell_mask & obs_df["site_group"].isin(right_sites)).sum()

        suffix = "healthy" if use_healthy else "all"
        contrast_id = f"{suffix}_{contrast['suffix']}"
        contrast_dir = prepared_dir / contrast_id

        for level, ct_col in levels.items():
            level_dir = contrast_dir / level

            # build subset mask
            subset_mask = (cell_mask) & (
                obs_df["site_group"].isin(left_sites + right_sites)
            )
            ct_values = _sanitize_celltype(
                pd.Series(adata.obs[ct_col].astype(str).values, index=adata.obs_names)
            )
            valid_ct = ct_values.notna()
            subset_mask = subset_mask & valid_ct

            n_subset = subset_mask.sum()
            if n_subset == 0:
                print(f"  SKIP {contrast_id}/{level}: no valid cells")
                continue

            # check sample counts per side
            side = pd.Series("unknown", index=adata.obs_names)
            side[obs_df["site_group"].isin(left_sites)] = "left"
            side[obs_df["site_group"].isin(right_sites)] = "right"

            left_samples = obs_df.loc[subset_mask & (side == "left"), "sample"].nunique()
            right_samples = obs_df.loc[subset_mask & (side == "right"), "sample"].nunique()

            if left_samples < MIN_SAMPLES_PER_GROUP or right_samples < MIN_SAMPLES_PER_GROUP:
                print(
                    f"  SKIP {contrast_id}/{level}: insufficient samples "
                    f"left={left_samples} right={right_samples}"
                )
                continue

            # count eligible cell types
            ct_sub = ct_values[subset_mask]
            side_sub = side[subset_mask]
            sample_sub = obs_df.loc[subset_mask, "sample"]

            eligible = 0
            for ct_name in ct_sub.dropna().unique():
                for s in ["left", "right"]:
                    ct_side_cells = (ct_sub == ct_name) & (side_sub == s)
                    if ct_side_cells.sum() < 1:
                        continue
                eligible += 1

            if eligible < 2:
                print(f"  SKIP {contrast_id}/{level}: only {eligible} eligible cell types")
                continue

            # ---- export subset h5ad ----
            level_dir.mkdir(parents=True, exist_ok=True)
            print(
                f"  EXPORT {contrast_id}/{level}: "
                f"n_cells={n_subset} n_eligible_ct={eligible} "
                f"left_samples={left_samples} right_samples={right_samples}"
            )

            # downsample if needed
            subset_indices = list(adata.obs_names[subset_mask.values])
            if len(subset_indices) > max_cells_per_side_celltype * eligible * 2:
                rng = np.random.RandomState(random_state)
                subset_indices = rng.choice(
                    subset_indices,
                    size=max_cells_per_side_celltype * eligible * 2,
                    replace=False,
                ).tolist()
                subset_indices = sorted(set(subset_indices), key=lambda x: list(adata.obs_names).index(x))
                # rebuild mask
                subset_mask = pd.Series(False, index=adata.obs_names)
                subset_mask[subset_indices] = True

            subset_adata = adata[subset_indices].to_memory()
            subset_adata.obs["contrast_side"] = side[subset_indices].values
            subset_adata.obs["comm_celltype"] = ct_values[subset_indices].values

            # ensure counts layer
            if "counts" in subset_adata.layers:
                pass  # already there
            elif has_counts:
                subset_adata.layers["counts"] = subset_adata.layers["counts"]
            else:
                subset_adata.layers["counts"] = subset_adata.X.copy()

            # save
            adata_path = level_dir / "adata_subset.h5ad"
            try:
                import anndata as ad

                ad.settings.allow_write_nullable_strings = True
            except Exception:
                pass
            subset_adata.write_h5ad(adata_path, compression="gzip")
            print(f"    wrote {adata_path} ({subset_adata.n_obs} cells)")

            # also export cell_metadata TSV for CellPhoneDB / CellChat compatibility
            meta_tsv_path = level_dir / "cell_metadata.tsv.gz"
            meta_df = pd.DataFrame({
                "cell_id": subset_adata.obs_names.astype(str),
                "contrast_side": subset_adata.obs["contrast_side"].astype(str).values,
                "comm_celltype": subset_adata.obs["comm_celltype"].astype(str).values,
                "sample": subset_adata.obs["sample"].astype(str).values
                    if "sample" in subset_adata.obs.columns
                    else pd.NA,
            })
            meta_df.to_csv(meta_tsv_path, sep="\t", index=False, compression="gzip")
            print(f"    wrote {meta_tsv_path}")

            # export MTX files for CellChat R compatibility
            from scipy.io import mmwrite
            from scipy import sparse
            counts_mtx_path = level_dir / "counts.mtx"
            genes_tsv_path = level_dir / "genes.tsv.gz"
            barcodes_tsv_path = level_dir / "barcodes.tsv.gz"
            counts_matrix = subset_adata.layers["counts"] if "counts" in subset_adata.layers else subset_adata.X
            if not sparse.issparse(counts_matrix):
                counts_matrix = sparse.csr_matrix(counts_matrix)
            mmwrite(str(counts_mtx_path), counts_matrix.T.tocsr())
            pd.DataFrame({
                "gene_id": subset_adata.var_names.astype(str),
                "gene_symbol": subset_adata.var_names.astype(str),
            }).to_csv(genes_tsv_path, sep="\t", index=False, compression="gzip")
            pd.DataFrame({
                "cell_id": subset_adata.obs_names.astype(str),
            }).to_csv(barcodes_tsv_path, sep="\t", index=False, compression="gzip")
            print(f"    wrote MTX bundle: {counts_mtx_path.name}, {genes_tsv_path.name}, {barcodes_tsv_path.name}")

            row: dict[str, object] = {
                "contrast_id": contrast_id,
                "contrast_group": f"{suffix}_lineage_site",
                "level": level,
                "status": "ready",
                "prepared_dir": str(level_dir),
                "celltype_col": ct_col,
                "n_cells": int(subset_adata.n_obs),
                "n_eligible_celltypes": eligible,
                "left_label": str(contrast["left_label"]),
                "right_label": str(contrast["right_label"]),
                "left_sites": "+".join(left_sites),
                "right_sites": "+".join(right_sites),
                "left_disease_groups": "healthy" if use_healthy else "all",
                "right_disease_groups": "healthy" if use_healthy else "all",
                "analysis_compartments": "upper_airway+lower_airway+lung_parenchyma",
                "h5ad_subset": str(adata_path),
                "counts_mtx": str(counts_mtx_path),
                "genes_tsv": str(genes_tsv_path),
                "barcodes_tsv": str(barcodes_tsv_path),
                "cell_metadata_tsv": str(meta_tsv_path),
                "n_export_cells": int(subset_adata.n_obs),
            }
            manifest_rows.append(row)

    adata.file.close()

    # ---- write manifest ----
    manifest_path = out_dir / "prepared_inputs_manifest.tsv"
    manifest = pd.DataFrame(manifest_rows)
    if manifest.empty:
        manifest = pd.DataFrame(
            columns=[
                "contrast_id",
                "contrast_group",
                "level",
                "status",
                "prepared_dir",
                "celltype_col",
                "n_cells",
                "n_eligible_celltypes",
                "left_label",
                "right_label",
                "left_sites",
                "right_sites",
                "left_disease_groups",
                "right_disease_groups",
                "analysis_compartments",
                "h5ad_subset",
                "counts_mtx",
                "genes_tsv",
                "barcodes_tsv",
                "cell_metadata_tsv",
                "n_export_cells",
            ]
        )
    manifest.to_csv(manifest_path, sep="\t", index=False)

    # ---- write summary ----
    summary = {
        "lineage": lineage_name,
        "h5ad": str(h5ad_path),
        "n_contrasts": int(manifest["contrast_id"].nunique()) if not manifest.empty else 0,
        "n_ready": int((manifest["status"] == "ready").sum()) if not manifest.empty else 0,
        "n_blocked": int((manifest["status"] != "ready").sum()) if not manifest.empty else 0,
        "levels": list(levels.keys()),
    }
    with (out_dir / "prepare_summary.json").open("w") as f:
        json.dump(summary, f, indent=2)

    print(f"Done. {summary['n_ready']} ready, {summary['n_blocked']} blocked.")
    print(f"Manifest: {manifest_path}")
    return manifest_path


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Prepare per-lineage cell communication inputs."
    )
    parser.add_argument("--h5ad", type=Path, required=True, help="Lineage full-gene h5ad path")
    parser.add_argument("--lineage", type=str, required=True, help="Lineage name (e.g. bcell)")
    parser.add_argument("--out-dir", type=Path, required=True, help="Output root directory")
    parser.add_argument(
        "--max-cells-per-side-celltype",
        type=int,
        default=500,
        help="Max cells per side×celltype combo (downsample)",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if not args.h5ad.exists():
        print(f"ERROR: h5ad not found: {args.h5ad}", file=sys.stderr)
        sys.exit(1)
    prepare_lineage(
        h5ad_path=args.h5ad,
        lineage_name=args.lineage,
        out_dir=args.out_dir,
        max_cells_per_side_celltype=args.max_cells_per_side_celltype,
    )


if __name__ == "__main__":
    main()
