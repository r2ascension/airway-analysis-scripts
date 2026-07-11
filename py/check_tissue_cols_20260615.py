#!/usr/bin/env python3
"""Quick check of tissue/disease columns in lineage h5ad files."""
import scanpy as sc
for label, path in [
    ('myeloid', '/home/h2048/data/core20260322/adata_myeloid_refined_FINAL.h5ad'),
    ('epithelial', '/home/h2048/data/core20260322/epithelial_scanvi_v2_7_HOTFIX_SELF_final.h5ad'),
    ('tnk', '/home/h2048/data/core20260322/adata_tnk_scanvi_ref_retrain_v1_2.h5ad'),
]:
    adata = sc.read_h5ad(path, backed='r')
    print(f'\n=== {label} ===')
    for col in ['tissue', 'tissue_type', 'disease', 'Group', 'COVID_status', 'site_group']:
        if col in adata.obs.columns:
            vals = sorted(adata.obs[col].astype(str).unique())
            print(f'{col}: {vals[:20]}')
            if len(vals) > 20:
                print(f'  ... +{len(vals)-20} more')
