#!/usr/bin/env python3
"""
Export sampled expression matrices + metadata for R-based Methods 7 (hdWGCNA) + 13 (Pseudotime).
Saves per-celltype CSV files sized for R's memory (~5K cells per cell type).
"""
import h5py, numpy as np
import json, os
from scipy.sparse import issparse
import scanpy as sc

OUTDIR = '/home/h2048/data/py/20260610/crs_5group_comparison/07_hdwgcna/'
os.makedirs(OUTDIR, exist_ok=True)
PSEUDO_DIR = '/home/h2048/data/py/20260610/crs_5group_comparison/13_pseudotime/'
os.makedirs(PSEUDO_DIR, exist_ok=True)

with open('/home/h2048/data/py/20260610/crs_5group_comparison/all_sample_group_mappings.json') as f:
    ALL_MAPPINGS = json.load(f)

H5AD_PATH = '/home/h2048/data/py/0523/full_nocovid_20260523/epithelial_merge_schpl_v1_0_nocovid_20260523/epithelial_reference_plus_query_schpl_v1_0_nocovid_20260523.h5ad'
GROUPS = ['Normal_Nasal', 'Normal_Sinus', 'CRS_Nasal', 'CRS_Sinus', 'Nasal_Polyp']

print("Loading epithelial h5ad...")
adata = sc.read_h5ad(H5AD_PATH)

# Apply group labels
mapping = ALL_MAPPINGS['epithelial']
group_per_cell = np.full(adata.n_obs, 'Uncertain', dtype=object)
samples = adata.obs['sample'].values
for sname, info in mapping.items():
    group_per_cell[samples == sname] = info['group']
adata.obs['group_5way'] = group_per_cell

# Subset to classified
adata = adata[np.isin(group_per_cell, GROUPS)].copy()
print(f"Classified cells: {adata.n_obs:,}")

# Gene filtering
gene_names = list(adata.var_names)
real_gene_mask = []
for g in gene_names:
    gu = str(g).upper()
    ok = True
    if gu.startswith('MT-') or gu.startswith('MTRNR') or gu.startswith('ENSG'): ok = False
    if any(gu.startswith(p) for p in ['RPS','RPL','MRPS','MRPL','AC0','AL0','AP0','RP11','CTD-','LINC']): ok = False
    real_gene_mask.append(ok)
real_gene_mask = np.array(real_gene_mask)
gene_names = [g for g, m in zip(gene_names, real_gene_mask) if m]
adata = adata[:, real_gene_mask].copy()
print(f"Genes after filtering: {len(gene_names)}")

# Process per L3 cell type
l3_col = 'cell_type_L3'
raw_ct = [str(ct) if not (isinstance(ct, float) and np.isnan(ct)) else 'NA' for ct in adata.obs[l3_col].values]
cell_types = sorted(set(raw_ct))
cell_types = [ct for ct in cell_types if ct not in ['NA', 'Unknown', 'nan', 'None', '']]

print(f"Processing {len(cell_types)} cell types...")

for ct in cell_types:
    ct_safe = str(ct).replace('/', '_').replace(' ', '_')
    ct_mask = np.array([str(x) if not (isinstance(x, float) and np.isnan(x)) else 'NA' for x in adata.obs[l3_col].values]) == ct
    n_ct = ct_mask.sum()
    if n_ct < 200:
        continue

    ct_adata = adata[ct_mask].copy()

    # Sample up to 5000 cells per cell type, balanced across groups
    sampled_indices = []
    for g in GROUPS:
        g_mask = ct_adata.obs['group_5way'] == g
        g_n = g_mask.sum()
        if g_n > 0:
            n_sample = min(g_n, 1000)  # Max 1000 per group
            g_idx = np.where(g_mask)[0]
            if len(g_idx) > n_sample:
                g_idx = np.random.choice(g_idx, n_sample, replace=False)
            sampled_indices.extend(g_idx)

    if len(sampled_indices) > 5000:
        sampled_indices = np.random.choice(sampled_indices, 5000, replace=False)

    ct_adata = ct_adata[sampled_indices].copy()

    # Export expression matrix (log-normalized)
    if issparse(ct_adata.X):
        expr = ct_adata.X.toarray()
    else:
        expr = ct_adata.X

    # Save CSV: genes × cells format for R
    import pandas as pd
    expr_df = pd.DataFrame(
        expr.T,
        index=gene_names,
        columns=[f"cell_{i}" for i in range(expr.shape[0])]
    )
    expr_df.to_csv(os.path.join(PSEUDO_DIR, f'{ct_safe}_expression.csv.gz'), compression='gzip')

    # Save metadata
    meta_df = ct_adata.obs[['group_5way', 'sample', l3_col]].copy()
    meta_df.to_csv(os.path.join(PSEUDO_DIR, f'{ct_safe}_metadata.csv'))

    # For hdWGCNA: save Seurat-compatible format
    # (gene × cells count matrix + metadata)
    hd_dir = os.path.join(OUTDIR, ct_safe)
    os.makedirs(hd_dir, exist_ok=True)
    expr_df.to_csv(os.path.join(hd_dir, 'counts.csv.gz'), compression='gzip')
    meta_df.to_csv(os.path.join(hd_dir, 'metadata.csv'))

    print(f"  {ct_safe}: {expr.shape[0]:,} cells × {expr.shape[1]:,} genes ({expr_df.memory_usage().sum()/1e6:.1f} MB)")

print(f"\n✅ Exported to: {PSEUDO_DIR} and {OUTDIR}")
print(f"   Cell types: {len([d for d in os.listdir(PSEUDO_DIR) if d.endswith('_metadata.csv')])}")
