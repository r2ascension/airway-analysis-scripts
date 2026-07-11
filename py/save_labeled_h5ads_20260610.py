#!/usr/bin/env python3
"""Save labeled h5ad copies with group_5way column for downstream analysis."""
import h5py, numpy as np
import json, os

OUTDIR = '/home/h2048/data/py/20260610/crs_5group_comparison/'
os.makedirs(OUTDIR, exist_ok=True)

with open(os.path.join(OUTDIR, 'all_sample_group_mappings.json')) as f:
    ALL_MAPPINGS = json.load(f)

DISEASE_H5ADS = {
    'epithelial': '/home/h2048/data/py/0523/full_nocovid_20260523/epithelial_merge_schpl_v1_0_nocovid_20260523/epithelial_reference_plus_query_schpl_v1_0_nocovid_20260523.h5ad',
    'bcell': '/home/h2048/data/py/0523/full_nocovid_20260523/bcell_merge_schpl_nocovid_20260523/bcell_reference_plus_query_schpl_v1_0_nocovid_20260523.h5ad',
    'tnk': '/home/h2048/data/py/20260318/tcell_only_merged_pipeline_v2_3_filtered/tcell_merged_v2_3_results.h5ad',
    'myeloid': '/home/h2048/data/py/20260308/myeloid_only_merged_pipeline_v2_1_filtered/myeloid_merged_v2_1_results.h5ad',
}

def save_labeled_copy(lineage, src_path):
    """Save a labeled copy of the h5ad with group_5way obs column."""
    mapping = ALL_MAPPINGS.get(lineage, {})
    dst_path = os.path.join(OUTDIR, 'labeled_h5ads', f'{lineage}_5group_labeled.h5ad')

    if os.path.exists(dst_path):
        print(f"[{lineage}] Already exists: {dst_path}")
        return dst_path

    os.makedirs(os.path.dirname(dst_path), exist_ok=True)

    print(f"[{lineage}] Creating labeled copy...")
    import scanpy as sc

    adata = sc.read_h5ad(src_path)

    # Build group labels from sample mapping
    group_per_cell = np.full(adata.n_obs, 'Uncertain', dtype=object)
    samples = adata.obs['sample'].values
    for sname, info in mapping.items():
        group_per_cell[samples == sname] = info['group']

    import pandas as pd
    adata.obs['group_5way'] = pd.Categorical(
        group_per_cell,
        categories=['Normal_Nasal', 'Normal_Sinus', 'CRS_Nasal', 'CRS_Sinus', 'Nasal_Polyp', 'Uncertain']
    )

    # Keep only classified cells (exclude Uncertain)
    adata_labeled = adata[adata.obs['group_5way'] != 'Uncertain'].copy()

    # Summary
    for g in ['Normal_Nasal', 'Normal_Sinus', 'CRS_Nasal', 'CRS_Sinus', 'Nasal_Polyp']:
        n = (adata_labeled.obs['group_5way'] == g).sum()
        print(f"  {g}: {n:,} cells")

    adata_labeled.write(dst_path)
    print(f"  ✅ Saved: {dst_path} ({adata_labeled.n_obs:,} cells)")
    return dst_path


def main():
    for lineage, path in DISEASE_H5ADS.items():
        if os.path.exists(path):
            save_labeled_copy(lineage, path)

    print("\n✅ All labeled h5ads saved.")
    print(f"Output: {OUTDIR}/labeled_h5ads/")


if __name__ == '__main__':
    main()
