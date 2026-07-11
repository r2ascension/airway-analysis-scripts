#!/usr/bin/env python3
"""
Pre-compute L2 GEP for BayesPrism — Upper Airway (Nose + Sinus) Filtered Edition
=============================================================================
Key fix from v1 (bulk0607): Filter reference cells to upper airway tissues only
(nose + sinus), excluding lung parenchyma and respiratory airway.
This prevents Memory_B domination from lung B-cell profiles when deconvolving
nasal bulk samples.
"""
import scanpy as sc
import pandas as pd
import numpy as np
from scipy.sparse import issparse, csr_matrix
from pathlib import Path
import gc

# ── Configuration ──
UPPER_AIRWAY_TISSUES = {"nose", "sinus"}

LINEAGE_REFS = {
    "bcell": {
        "path": "/home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/bcell_tissue_comparison_final_fullgene.h5ad",
        "l2_col": "Cell_Type_L2",
        "l1_label": "Bcell",
        "count_layer": None,  # uses raw
        "tissue_col": "tissue",
    },
    "tnk": {
        "path": "/home/h2048/data/R/0508/tnk_tissue_comparison_v2_6_4_rm_choir23_28_31_41_ofa41_66_20260508/tnk_tissue_comparison_final_fullgene.h5ad",
        "l2_col": "cell_type_L2",
        "l1_label": "TNK",
        "count_layer": "counts",
        "tissue_col": "tissue",
    },
    "myeloid": {
        "path": "/home/h2048/data/R/0416/myeloid_tissue_comparison_v1_2_3_20260416/myeloid_tissue_comparison_final_fullgene.h5ad",
        "l2_col": "cell_type_L2",
        "l1_label": "Myeloid",
        "count_layer": "counts",
        "tissue_col": "tissue",
    },
    "epithelial": {
        "path": "/home/h2048/data/py/20260531/main_lineage_h5ad_cleanup_20260531/epithelial/epithelial_tissue_comparison_final_fullgene_cleaned_l3refined_20260531.h5ad",
        "l2_col": "cell_type_L2",
        "l1_label": "Epithelial",
        "count_layer": "counts",
        "tissue_col": "tissue",
    },
    "stromal_endothelial": {
        "path": "/home/h2048/data/R/0508/stromal_endothelial_tissue_comparison_v1_1_2_rm_choir6_52_20260508/stromal_endothelial_tissue_comparison_final_fullgene.h5ad",
        "l2_col": "cell_type_L2",
        "l1_label": "Stromal",
        "count_layer": "counts",
        "tissue_col": "tissue",
    },
    "stromal_fibroblast": {
        "path": "/home/h2048/data/R/0414/stromal_fibroblast_tissue_comparison_v1_1_1_rm_choir_20260414/stromal_fibroblast_tissue_comparison_final_fullgene.h5ad",
        "l2_col": "cell_type_L2",
        "l1_label": "Stromal",
        "count_layer": "counts",
        "tissue_col": "tissue",
    },
    "stromal_smc": {
        "path": "/home/h2048/data/R/0414/stromal_smc_tissue_comparison_v1_1_1_neuronlike_20260414/stromal_smc_tissue_comparison_final_fullgene.h5ad",
        "l2_col": "cell_type_L2",
        "l1_label": "Stromal",
        "count_layer": "counts",
        "tissue_col": "tissue",
    },
}

MIN_CELLS_PER_L2 = 20
OUTPUT_DIR = Path("/home/h2048/data/R/bulk0607_upperairway/reference")


def get_counts(ad, cfg):
    if cfg["count_layer"] and cfg["count_layer"] in ad.layers:
        X = ad.layers[cfg["count_layer"]]
    elif ad.raw is not None:
        X = ad.raw.X
    else:
        X = ad.X
    if not issparse(X):
        X = csr_matrix(X)
    return X


def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    all_gep_genes = []
    all_l2_meta = []
    tissue_stats = {}

    print("=" * 60)
    print("Pre-computing Upper Airway L2 GEP (nose + sinus only)")
    print("=" * 60)

    for lin_name, cfg in LINEAGE_REFS.items():
        path = cfg["path"]
        print(f"\n--- {lin_name} ---")
        if not Path(path).exists():
            print(f"  [WARN] File not found, skipping")
            continue

        ad = sc.read_h5ad(path)
        print(f"  Loaded: {ad.n_obs} cells x {ad.n_vars} genes")

        # ── Tissue filter ──
        tissue_col = cfg.get("tissue_col", "tissue")
        if tissue_col not in ad.obs.columns:
            # Try fallback tissue columns
            for col in ["tissue", "site_label"]:
                if col in ad.obs.columns:
                    tissue_col = col
                    break
            else:
                print(f"  [WARN] No tissue column found, using all cells")
                keep_mask = np.ones(ad.n_obs, dtype=bool)
        else:
            tissues = ad.obs[tissue_col].astype(str).str.lower().values
            keep_mask = np.array([t in UPPER_AIRWAY_TISSUES for t in tissues])
            tissue_vc = pd.Series(tissues).value_counts().to_dict()
            tissue_stats[lin_name] = {
                "total": int(ad.n_obs),
                "kept": int(keep_mask.sum()),
                "all_tissues": tissue_vc,
            }
            print(f"  Tissue filter: {tissue_col} ∈ {UPPER_AIRWAY_TISSUES}")
            print(f"  Kept {keep_mask.sum()}/{ad.n_obs} cells")

        if keep_mask.sum() < MIN_CELLS_PER_L2:
            print(f"  [SKIP] Too few cells after tissue filter")
            continue

        # ── L2 annotations ──
        if cfg["l2_col"] not in ad.obs.columns:
            print(f"  [WARN] L2 column '{cfg['l2_col']}' not found")
            continue

        l2_labels = ad.obs[cfg["l2_col"]].values.astype(str)
        l2_sub = l2_labels[keep_mask]
        l2_counts = pd.Series(l2_sub).value_counts()
        valid_l2 = l2_counts[l2_counts >= MIN_CELLS_PER_L2].index.tolist()
        final_keep = keep_mask & pd.Series(l2_labels).isin(valid_l2).values
        print(f"  L2 types: {len(valid_l2)} (≥{MIN_CELLS_PER_L2} cells each)")

        # ── Get counts ──
        X = get_counts(ad, cfg)
        X_sub = X[final_keep, :]
        l2_labels_sub = l2_labels[final_keep]
        var_names = ad.var_names.values.astype(str)

        # ── GEP per L2 type ──
        l2_types_here = sorted(set(l2_labels_sub))
        gep_rows, gep_types, gep_ncells = [], [], []
        for ct in l2_types_here:
            ct_mask = l2_labels_sub == ct
            gep_ct = X_sub[ct_mask, :].mean(axis=0)
            gep_rows.append(np.asarray(gep_ct).flatten())
            gep_types.append(ct)
            gep_ncells.append(int(ct_mask.sum()))

        gep = np.vstack(gep_rows)
        gep_df = pd.DataFrame(gep, index=gep_types, columns=var_names)
        gep_df.index.name = "cell_type_L2"

        out_path = OUTPUT_DIR / f"gep_{lin_name}.csv.gz"
        gep_df.to_csv(out_path, compression="gzip")
        print(f"  Saved GEP: {gep_df.shape[0]} types x {gep_df.shape[1]} genes")

        all_gep_genes.append(set(var_names))
        all_l2_meta.append(pd.DataFrame({
            "cell_type_L2": gep_types,
            "lineage": cfg["l1_label"],
            "lin_name": lin_name,
            "n_cells": gep_ncells,
        }))

        del ad, X, X_sub
        gc.collect()

    # ── Union genes ──
    union_genes = sorted(set.union(*all_gep_genes))
    print(f"\nUnion gene set: {len(union_genes)} genes")
    with open(OUTPUT_DIR / "union_genes.txt", "w") as f:
        f.write("\n".join(union_genes))

    # ── Metadata ──
    meta = pd.concat(all_l2_meta, ignore_index=True)
    meta.to_csv(OUTPUT_DIR / "reference_l2_metadata.csv", index=False)
    print(f"Total L2 types: {len(meta)}")
    print(f"Total reference cells (upper airway): {meta['n_cells'].sum()}")

    # ── Combined GEP ──
    print("\nBuilding combined GEP matrix...")
    combined_rows, combined_labels = [], []
    for lin_name in LINEAGE_REFS:
        gep_file = OUTPUT_DIR / f"gep_{lin_name}.csv.gz"
        if not gep_file.exists():
            continue
        gep_lin = pd.read_csv(gep_file, index_col=0)
        gep_lin = gep_lin.reindex(columns=union_genes, fill_value=0.0)
        combined_rows.append(gep_lin.values)
        combined_labels.extend(gep_lin.index.tolist())

    combined_gep = np.vstack(combined_rows)
    combined_df = pd.DataFrame(combined_gep, index=combined_labels, columns=union_genes)
    combined_df.index.name = "cell_type_L2"
    out_combined = OUTPUT_DIR / "combined_l2_gep.csv.gz"
    combined_df.to_csv(out_combined, compression="gzip")
    print(f"Combined GEP: {combined_df.shape[0]} L2 types x {combined_df.shape[1]} genes")

    # ── Tissue filter summary ──
    print("\n=== Tissue Filter Summary ===")
    for lin, stats in tissue_stats.items():
        print(f"  {lin}: kept {stats['kept']}/{stats['total']} cells"
              f"  |  all tissues: {stats['all_tissues']}")

    print(f"\n✅ Done. Output: {OUTPUT_DIR}")
    print(f"   combined_l2_gep.csv.gz  —  for BayesPrism R pipeline")
    print(f"   reference_l2_metadata.csv  —  cell counts per L2 type")


if __name__ == "__main__":
    main()
