#!/usr/bin/env python3
"""SMC merge only — reference + remapped query."""
import os, numpy as np, pandas as pd, anndata as ad

ref_path = "data/py/0407/stromal_reintegration_v1_5_branchwise/smc/adata_smc_reference_v1_5_branchwise.h5ad"
query_path = "data/py/20260607/scarches_remap/smc/smc_query_mapped.h5ad"
output_path = "data/py/20260607/scarches_merged/smc/smc_reference_plus_query_merged.h5ad"
os.makedirs(os.path.dirname(output_path), exist_ok=True)

ref = ad.read_h5ad(ref_path)
qry = ad.read_h5ad(query_path)
print(f"ref={ref.n_obs}c x {ref.n_vars}g, qry={qry.n_obs}c x {qry.n_vars}g")

common = sorted(set(ref.var_names) & set(qry.var_names))
print(f"common genes: {len(common)}")

ref_sub, qry_sub = ref[:, common].copy(), qry[:, common].copy()
ref_sub.obs["data_source"] = "reference"
qry_sub.obs["data_source"] = "query"

merged = ad.concat([ref_sub, qry_sub], join="outer", index_unique=None)

for key in ["X_scANVI", "X_scanvi"]:
    if key in qry.obsm:
        z = np.zeros((ref.n_obs, qry.obsm[key].shape[1])) if key not in ref.obsm else ref.obsm[key]
        merged.obsm[key] = np.vstack([z, qry.obsm[key]])
        break

for col in merged.obs.columns:
    if merged.obs[col].isna().any():
        if str(merged.obs[col].dtype) == "category":
            merged.obs[col] = merged.obs[col].cat.add_categories("NA").fillna("NA")
        elif merged.obs[col].dtype == object:
            merged.obs[col] = merged.obs[col].fillna("NA").astype(str)

merged.write_h5ad(output_path)
print(f"Done: {os.path.getsize(output_path)/1024/1024:.1f} MB, {merged.n_obs} cells")
