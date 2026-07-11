#!/usr/bin/env python3
"""
Pre-compute L2 GEP (Gene Expression Profile) from full-gene lineage h5ad files.
Saves GEP as CSV for direct loading in R.
Memory-efficient: processes one lineage at a time, keeps everything sparse.
"""
import scanpy as sc
import pandas as pd
import numpy as np
from scipy.sparse import issparse, csr_matrix, save_npz, vstack
from pathlib import Path
import json
import sys

# Configuration — must match R pipeline
LINEAGE_REFS = {
    "bcell": {
        "path": "/home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/bcell_tissue_comparison_final_fullgene.h5ad",
        "l2_col": "Cell_Type_L2",
        "l1_label": "Bcell",
        "count_layer": None,
    },
    "tnk": {
        "path": "/home/h2048/data/R/0508/tnk_tissue_comparison_v2_6_4_rm_choir23_28_31_41_ofa41_66_20260508/tnk_tissue_comparison_final_fullgene.h5ad",
        "l2_col": "cell_type_L2",
        "l1_label": "TNK",
        "count_layer": "counts",
    },
    "myeloid": {
        "path": "/home/h2048/data/R/0416/myeloid_tissue_comparison_v1_2_3_20260416/myeloid_tissue_comparison_final_fullgene.h5ad",
        "l2_col": "cell_type_L2",
        "l1_label": "Myeloid",
        "count_layer": "counts",
    },
    "epithelial": {
        "path": "/home/h2048/data/py/20260531/main_lineage_h5ad_cleanup_20260531/epithelial/epithelial_tissue_comparison_final_fullgene_cleaned_l3refined_20260531.h5ad",
        "l2_col": "cell_type_L2",
        "l1_label": "Epithelial",
        "count_layer": "counts",
    },
    "stromal_endothelial": {
        "path": "/home/h2048/data/R/0508/stromal_endothelial_tissue_comparison_v1_1_2_rm_choir6_52_20260508/stromal_endothelial_tissue_comparison_final_fullgene.h5ad",
        "l2_col": "cell_type_L2",
        "l1_label": "Stromal",
        "count_layer": "counts",
    },
    "stromal_fibroblast": {
        "path": "/home/h2048/data/R/0414/stromal_fibroblast_tissue_comparison_v1_1_1_rm_choir_20260414/stromal_fibroblast_tissue_comparison_final_fullgene.h5ad",
        "l2_col": "cell_type_L2",
        "l1_label": "Stromal",
        "count_layer": "counts",
    },
    "stromal_smc": {
        "path": "/home/h2048/data/R/0414/stromal_smc_tissue_comparison_v1_1_1_neuronlike_20260414/stromal_smc_tissue_comparison_final_fullgene.h5ad",
        "l2_col": "cell_type_L2",
        "l1_label": "Stromal",
        "count_layer": "counts",
    },
}

MIN_CELLS_PER_L2 = 20
OUTPUT_DIR = Path("/home/h2048/data/R/bulk0607/reference")

def get_counts(ad, cfg):
    """Extract raw counts from h5ad, returning sparse matrix."""
    if cfg["count_layer"] and cfg["count_layer"] in ad.layers:
        print(f"  Count source: layers['{cfg['count_layer']}']")
        X = ad.layers[cfg["count_layer"]]
    elif ad.raw is not None:
        print("  Count source: adata.raw.X")
        X = ad.raw.X
    else:
        print("  Count source: adata.X (fallback)")
        X = ad.X

    if not issparse(X):
        X = csr_matrix(X)
    return X

def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    all_gep_genes = []
    all_l2_meta = []

    print("=" * 60)
    print("Pre-computing L2 GEP from full-gene lineage h5ads")
    print("=" * 60)

    for lin_name, cfg in LINEAGE_REFS.items():
        path = cfg["path"]
        print(f"\n--- {lin_name} ---")
        print(f"  Path: {path}")

        if not Path(path).exists():
            print(f"  [WARN] File not found, skipping")
            continue

        # Read h5ad
        ad = sc.read_h5ad(path)
        print(f"  Dimensions: {ad.n_obs} cells x {ad.n_vars} genes")

        # Get L2 annotations
        if cfg["l2_col"] not in ad.obs.columns:
            print(f"  [WARN] L2 column '{cfg['l2_col']}' not found, skipping")
            continue

        l2_labels = ad.obs[cfg["l2_col"]].values.astype(str)
        l2_counts = pd.Series(l2_labels).value_counts()
        print(f"  L2 types: {dict(l2_counts)}")

        # Filter to L2 types with sufficient cells
        valid_l2 = l2_counts[l2_counts >= MIN_CELLS_PER_L2].index.tolist()
        keep = pd.Series(l2_labels).isin(valid_l2).values

        print(f"  Keeping {keep.sum()}/{len(keep)} cells in {len(valid_l2)} L2 types")

        # Get counts
        X = get_counts(ad, cfg)
        X_sub = X[keep, :]
        l2_labels_sub = l2_labels[keep]
        var_names = ad.var_names.values.astype(str)

        # Compute GEP per L2 type
        l2_types_here = sorted(set(l2_labels_sub))
        gep_rows = []
        gep_types = []
        gep_ncells = []

        for ct in l2_types_here:
            ct_mask = l2_labels_sub == ct
            ct_n = ct_mask.sum()
            gep_ct = X_sub[ct_mask, :].mean(axis=0)  # sparse mean: returns np.matrix
            gep_rows.append(np.asarray(gep_ct).flatten())
            gep_types.append(ct)
            gep_ncells.append(ct_n)

        gep = np.vstack(gep_rows)  # L2 types x genes (dense, but small!)

        # Save lineage GEP as CSV for R
        gep_df = pd.DataFrame(gep, index=gep_types, columns=var_names)
        gep_df.index.name = "cell_type_L2"
        out_path = OUTPUT_DIR / f"gep_{lin_name}.csv.gz"
        gep_df.to_csv(out_path, compression="gzip")
        print(f"  Saved: {out_path} ({gep_df.shape[0]} types x {gep_df.shape[1]} genes)")

        all_gep_genes.append(set(var_names))
        all_l2_meta.append(pd.DataFrame({
            "cell_type_L2": gep_types,
            "lineage": cfg["l1_label"],
            "lin_name": lin_name,
            "n_cells": gep_ncells,
        }))

        del ad, X, X_sub
        import gc
        gc.collect()

    # Compute union of all genes
    union_genes = sorted(set.union(*all_gep_genes))
    print(f"\nUnion gene set: {len(union_genes)} genes")

    # Save union gene list
    with open(OUTPUT_DIR / "union_genes.txt", "w") as f:
        f.write("\n".join(union_genes))

    # Save metadata
    meta = pd.concat(all_l2_meta, ignore_index=True)
    meta.to_csv(OUTPUT_DIR / "reference_l2_metadata.csv", index=False)
    print(f"Total L2 types: {len(meta)}")
    print(f"Total cells: {meta['n_cells'].sum()}")

    # Build and save combined GEP (all L2 types x union genes)
    print("\nBuilding combined GEP matrix...")
    combined_rows = []
    combined_labels = []

    for lin_name in LINEAGE_REFS:
        gep_file = OUTPUT_DIR / f"gep_{lin_name}.csv.gz"
        if not gep_file.exists():
            continue
        gep_lin = pd.read_csv(gep_file, index_col=0)
        # Reindex to union genes, fill missing with 0
        gep_lin = gep_lin.reindex(columns=union_genes, fill_value=0.0)
        combined_rows.append(gep_lin.values)
        combined_labels.extend(gep_lin.index.tolist())

    combined_gep = np.vstack(combined_rows)
    combined_df = pd.DataFrame(combined_gep, index=combined_labels, columns=union_genes)
    combined_df.index.name = "cell_type_L2"

    out_combined = OUTPUT_DIR / "combined_l2_gep.csv.gz"
    combined_df.to_csv(out_combined, compression="gzip")
    print(f"Combined GEP saved: {combined_df.shape[0]} L2 types x {combined_df.shape[1]} genes")
    print(f"File: {out_combined}")
    print(f"\nDone.")

if __name__ == "__main__":
    main()
