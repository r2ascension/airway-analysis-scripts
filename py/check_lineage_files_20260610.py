#!/usr/bin/env python3
"""Quick check of per-lineage h5ad files for L1 Milo readiness."""
import os, sys
import anndata as ad

LINEAGE_FILES = {
    'B_cell': '/home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/bcell_tissue_comparison_final.h5ad',
    'Endothelial': '/home/h2048/data/R/0414/stromal_endothelial_tissue_comparison_v1_1_1_rm_choir_20260414/stromal_endothelial_tissue_comparison_final.h5ad',
    'Epithelial': '/home/h2048/data/py/0417/epithelial_scanvi_v2_8_gpu_rerun/epithelial_scanvi_v2_8_gpu_SELF_for_R.h5ad',
    'Fibroblast': '/home/h2048/data/R/0414/stromal_fibroblast_tissue_comparison_v1_1_1_rm_choir_20260414/stromal_fibroblast_tissue_comparison_final.h5ad',
    'Myeloid': '/home/h2048/data/R/0416/myeloid_tissue_comparison_v1_2_3_20260416/myeloid_tissue_comparison_final.h5ad',
    'SMC_Pericyte': '/home/h2048/data/R/0414/stromal_smc_tissue_comparison_v1_1_1_neuronlike_20260414/stromal_smc_tissue_comparison_final.h5ad',
    'TNK': '/home/h2048/data/R/0414/tnk_tissue_comparison_v2_6_3_20260414_relabel_helper/tnk_tissue_comparison_final.h5ad',
}

for lineage, path in LINEAGE_FILES.items():
    if not os.path.exists(path):
        print(f"{lineage}: MISSING {path}")
        continue
    try:
        a = ad.read_h5ad(path, backed='r')
        n = a.n_obs
        has_sample = 'sample' in a.obs.columns
        has_tissue = 'tissue' in a.obs.columns

        l2_cols = [c for c in a.obs.columns if 'L2' in c or 'level_2' in c.lower()]
        l3_cols = [c for c in a.obs.columns if 'L3' in c or 'level_3' in c.lower()]
        l1_cols = [c for c in a.obs.columns if 'L1' in c or 'level_1' in c.lower()]

        tissues = list(a.obs['tissue'].unique()) if has_tissue else []
        n_samples = a.obs['sample'].nunique() if has_sample else 0
        tissue_counts = a.obs['tissue'].value_counts().to_dict() if has_tissue else {}

        obsm_keys = [k for k in a.obsm.keys() if 'scanvi' in k.lower() or 'scvi' in k.lower()]

        print(f"{lineage}: {n} cells, {n_samples} samples, tissues={tissue_counts}")
        print(f"  obsm: {obsm_keys[:3]}")
        print(f"  L1 cols: {l1_cols}")
        print(f"  L2 cols: {l2_cols}")
        print(f"  L3 cols: {l3_cols}")

        a.file.close()
    except Exception as e:
        print(f"{lineage}: ERROR {e}")
