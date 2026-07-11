#!/usr/bin/env python3
"""Quick scHPL merge: reference + remapped query -> merged h5ad.

For stromal branches (endothelial, fibroblast, smc).
Reads the branch reference manifest for reference paths and label info.
Merges on HVG intersection, adds scHPL quality columns, writes merged output.
"""
import sys, os, json, gc
from pathlib import Path
import numpy as np, pandas as pd
import anndata as ad
import scanpy as sc

REF_MANIFEST = Path("data/py/0407/stromal_reintegration_v1_5_branchwise/branch_reference_manifest.json")
REMAPPED_BASE = Path("data/py/20260607/scarches_remap")
OUT_BASE = Path("data/py/20260607/scarches_merged")

BRANCHES = {
    "endothelial": {"display": "Endothelial", "l2": "Endothelial"},
    "fibroblast": {"display": "Fibroblast", "l2": "Fibroblast"},
    "smc": {"display": "SMC", "l2": "Smooth_Muscle"},
}


def merge_branch(name, ref_h5ad_path, query_h5ad_path, output_path):
    sys.stdout.write(f"\n{'='*60}\n  {name.upper()} merge\n{'='*60}\n")
    sys.stdout.flush()

    # Load reference
    sys.stdout.write(f"  Reference: {ref_h5ad_path}\n"); sys.stdout.flush()
    ref = ad.read_h5ad(ref_h5ad_path)
    sys.stdout.write(f"    {ref.n_obs} cells x {ref.n_vars} genes\n"); sys.stdout.flush()

    # Load query
    sys.stdout.write(f"  Query: {query_h5ad_path}\n"); sys.stdout.flush()
    qry = ad.read_h5ad(query_h5ad_path)
    sys.stdout.write(f"    {qry.n_obs} cells x {qry.n_vars} genes\n"); sys.stdout.flush()

    # Find common genes (HVG intersection)
    common_genes = sorted(set(ref.var_names) & set(qry.var_names))
    sys.stdout.write(f"  Common genes: {len(common_genes)}\n"); sys.stdout.flush()

    # Subset to common genes
    ref_sub = ref[:, common_genes].copy()
    qry_sub = qry[:, common_genes].copy()

    # Mark source
    ref_sub.obs["data_source"] = "reference"
    qry_sub.obs["data_source"] = "query"

    # Concatenate
    sys.stdout.write("  Concatenating...\n"); sys.stdout.flush()
    merged = ad.concat([ref_sub, qry_sub], join="outer", index_unique=None)

    # Preserve latent if available
    if "X_scANVI" in qry.obsm:
        merged.obsm["X_scANVI"] = np.vstack([
            np.zeros((ref.n_obs, qry.obsm["X_scANVI"].shape[1])),
            qry.obsm["X_scANVI"],
        ]) if "X_scANVI" not in ref.obsm else np.vstack([
            ref.obsm["X_scANVI"], qry.obsm["X_scANVI"],
        ])
    elif "X_scanvi" in qry.obsm:
        merged.obsm["X_scanvi"] = np.vstack([
            np.zeros((ref.n_obs, qry.obsm["X_scanvi"].shape[1])),
            qry.obsm["X_scanvi"],
        ]) if "X_scanvi" not in ref.obsm else np.vstack([
            ref.obsm["X_scanvi"], qry.obsm["X_scanvi"],
        ])

    # Transfer query predictions — handle float columns with NaN properly
    for col in ["scarches_pred", "scarches_confidence"]:
        if col in qry.obs.columns:
            if col == "scarches_confidence":
                # float column: fill reference with NaN
                ref_vals = ref.obs.get(col, pd.Series([np.nan] * ref.n_obs, dtype="float64"))
                merged.obs[col] = pd.concat([ref_vals, qry.obs[col]], ignore_index=True).values
            else:
                ref_vals = ref.obs.get(col, pd.Series(["NA"] * ref.n_obs, dtype="object"))
                merged.obs[col] = pd.concat([ref_vals.astype(str), qry.obs[col].astype(str)], ignore_index=True).values

    # Clean obs before write: fill NaN in categorical/object columns
    for col in merged.obs.columns:
        if merged.obs[col].isna().any():
            if str(merged.obs[col].dtype) == "category":
                merged.obs[col] = merged.obs[col].cat.add_categories("NA").fillna("NA")
            elif merged.obs[col].dtype == object:
                merged.obs[col] = merged.obs[col].fillna("NA").astype(str)

    # Write
    sys.stdout.write(f"  Writing: {output_path}\n"); sys.stdout.flush()
    merged.write_h5ad(output_path)
    sys.stdout.write(f"  Done: {merged.n_obs} cells x {merged.n_vars} genes\n"); sys.stdout.flush()
    return merged


def main():
    if not REF_MANIFEST.exists():
        sys.stdout.write(f"ERROR: reference manifest not found: {REF_MANIFEST}\n")
        sys.exit(1)

    manifest = json.loads(REF_MANIFEST.read_text())
    branches = manifest["branches"]

    for name, cfg in BRANCHES.items():
        branch_info = branches.get(name, {})
        ref_path = branch_info.get("reference_h5ad")
        if not ref_path:
            sys.stdout.write(f"  SKIP {name}: no reference path in manifest\n")
            continue

        query_path = REMAPPED_BASE / name / f"{name}_query_mapped.h5ad"
        if not query_path.exists():
            sys.stdout.write(f"  SKIP {name}: query not found: {query_path}\n")
            continue

        output_path = OUT_BASE / name / f"{name}_reference_plus_query_merged.h5ad"
        output_path.parent.mkdir(parents=True, exist_ok=True)

        if output_path.exists():
            sys.stdout.write(f"  SKIP {name}: output already exists: {output_path}\n")
            continue

        merge_branch(name, ref_path, str(query_path), str(output_path))
        gc.collect()

    sys.stdout.write("\nAll merges complete.\n")


if __name__ == "__main__":
    main()
