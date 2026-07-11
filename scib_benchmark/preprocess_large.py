"""Lightweight preprocessing for large datasets using h5py (avoids slow backed-mode scanpy load)."""
import logging
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.sparse import csr_matrix
from pathlib import Path
from config import DATASETS, PROCESSED_DIR

logger = logging.getLogger(__name__)


def load_and_preprocess_large(dataset_id: str, force: bool = False) -> sc.AnnData:
    """Load large dataset via h5py for speed, subset to HVGs, build in-memory AnnData."""
    cfg = DATASETS[dataset_id]
    processed_path = PROCESSED_DIR / f"{dataset_id}_processed.h5ad"

    if processed_path.exists() and not force:
        logger.info(f"Loading cached processed adata: {processed_path}")
        return sc.read_h5ad(processed_path)

    path = cfg["path"]
    batch_col = cfg["batch_col"]
    label_col = cfg["label_col"]
    n_hvg = cfg.get("n_hvg", 2000)

    logger.info(f"Loading {dataset_id} via h5py (lightweight)...")

    with h5py.File(path, 'r') as f:
        n_obs_total = len(f['obs']['_index'])
        n_vars_total = len(f['var']['_index'])
        logger.info(f"  Full shape: {n_obs_total} × {n_vars_total}")

        # ── Read obs columns ──────────────────────────────
        obs_dict = {}
        for col in [batch_col, label_col, '_index']:
            if col in f['obs']:
                vals = f['obs'][col]
                if 'categories' in vals.attrs:
                    # Categorical
                    cats = list(vals.attrs['categories'])
                    codes = vals[:]
                    obs_dict[col] = pd.Categorical.from_codes(codes, categories=cats)
                else:
                    obs_dict[col] = vals.asstr()[:] if hasattr(vals, 'asstr') else vals[:]

        obs = pd.DataFrame(obs_dict)
        if '_index' in obs.columns:
            obs.index = obs['_index']
            obs = obs.drop(columns=['_index'])
        else:
            obs.index = obs.index.astype(str)

        # ── Filter Unknown labels ─────────────────────────
        n_before = len(obs)
        label_vals = obs[label_col]
        unknown_mask = label_vals.isna() | (label_vals == 'Unknown') | (label_vals == 'nan') | (label_vals == '')
        if unknown_mask.sum() > 0:
            logger.info(f"  Filtering {unknown_mask.sum()} Unknown cells")
            obs = obs[~unknown_mask]
            keep_idx = np.where(~unknown_mask)[0]
        else:
            keep_idx = np.arange(n_before)
        logger.info(f"  After filtering: {len(obs)} cells")

        # Ensure categorical
        obs[batch_col] = obs[batch_col].astype('category')
        obs[label_col] = obs[label_col].astype('category')
        logger.info(f"  Batches: {dict(obs[batch_col].value_counts())}")
        logger.info(f"  Labels ({obs[label_col].nunique()}): {dict(list(obs[label_col].value_counts().items())[:10])}")

        # ── Identify HVGs ─────────────────────────────────
        logger.info(f"  Selecting {n_hvg} HVGs...")
        # Read gene means and variances to approximate HVGs
        X_dset = f['X'] if 'X' in f else f['layers/log1p']
        # Read mean expression across all cells for each gene (sampled to avoid OOM)
        n_sample = min(n_obs_total, 50000)
        sample_idx = np.sort(np.random.choice(n_obs_total, n_sample, replace=False))
        X_sample = X_dset[sample_idx, :]
        if hasattr(X_sample, 'toarray'):
            X_sample = X_sample.toarray()
        gene_means = np.array(X_sample.mean(axis=0)).flatten()
        gene_vars = np.array(X_sample.var(axis=0)).flatten()
        # Use dispersion-based HVG selection (simple approximation)
        dispersion = gene_vars / (gene_means + 1e-8)
        hvg_idx = np.argsort(-dispersion)[:n_hvg]
        hvg_idx = np.sort(hvg_idx)
        logger.info(f"  Selected {len(hvg_idx)} HVGs")

        # ── Build expression matrix (HVG subset) ──────────
        logger.info(f"  Building in-memory expression matrix...")
        X_subset = X_dset[keep_idx, :][:, hvg_idx]
        if hasattr(X_subset, 'toarray'):
            X_subset = X_subset.toarray()
        X_subset = csr_matrix(X_subset.astype(np.float32))

        # Build AnnData
        var_names = f['var/_index'][hvg_idx] if 'var' in f else [f'gene_{i}' for i in hvg_idx]
        if hasattr(var_names, 'asstr'):
            var_names = var_names.asstr()[:]
        adata = sc.AnnData(X=X_subset, obs=obs, var=pd.DataFrame(index=var_names))

    # ── Add counts layer (also subset to HVGs) ────────────
    with h5py.File(path, 'r') as f:
        if 'layers/counts' in f:
            counts_dset = f['layers/counts']
            counts_subset = counts_dset[keep_idx, :][:, hvg_idx]
            if hasattr(counts_subset, 'toarray'):
                counts_subset = counts_subset.toarray()
            adata.layers['counts'] = csr_matrix(counts_subset.astype(np.float32))
        else:
            adata.layers['counts'] = adata.X.copy()

    adata.layers['log1p'] = adata.X.copy()

    logger.info(f"  Done: {adata.shape}")
    adata.uns['scib_benchmark_label_col'] = label_col
    adata.uns['scib_benchmark_batch_col'] = batch_col

    # Save
    logger.info(f"  Saving processed adata to {processed_path}")
    adata.write_h5ad(processed_path)

    return adata
