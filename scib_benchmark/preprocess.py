"""Preprocessing: load datasets, filter, select HVGs, save processed copies."""
import logging
import numpy as np
import pandas as pd
import scanpy as sc
from pathlib import Path

from config import (
    DATASETS, OUTPUT_ROOT, PROCESSED_DIR, RANDOM_SEED, N_CORES,
)

logger = logging.getLogger(__name__)


def load_and_preprocess(dataset_id: str, force: bool = False) -> sc.AnnData:
    """Load a dataset, filter Unknown labels, select HVGs, save processed copy.

    Parameters
    ----------
    dataset_id : str
        Key in DATASETS config
    force : bool
        If True, re-run preprocessing even if cached file exists

    Returns
    -------
    adata : scanpy.AnnData
        Processed adata (in-memory)
    """
    cfg = DATASETS[dataset_id]
    processed_path = PROCESSED_DIR / f"{dataset_id}_processed.h5ad"

    if processed_path.exists() and not force:
        logger.info(f"Loading cached processed adata: {processed_path}")
        return sc.read_h5ad(processed_path)

    # ── Load ─────────────────────────────────────────────────
    path = cfg["path"]
    logger.info(f"Loading {dataset_id} from {path}")

    use_backed = dataset_id == "epithelial"  # >200K cells
    if use_backed:
        adata = sc.read_h5ad(path, backed="r")
        logger.info(f"  Loaded backed mode: {adata.shape}")
    else:
        adata = sc.read_h5ad(path)
        logger.info(f"  Loaded in-memory: {adata.shape}")

    # ── Check available columns ──────────────────────────────
    batch_col = cfg["batch_col"]
    label_col = cfg["label_col"]

    # Validate batch column
    if batch_col not in adata.obs.columns:
        raise KeyError(f"Batch column '{batch_col}' not found. Available: {list(adata.obs.columns)[:30]}")

    # Validate or find label column
    if label_col not in adata.obs.columns:
        logger.warning(f"Label column '{label_col}' not found. Available: {list(adata.obs.columns)}")
        # Try fallbacks
        for fallback in ["cell_type_scanvi_pred", "L3_scanvi_pred", "L2_scanvi_pred",
                         "ann_level_2", "ann_level_1", "CellType", "BroadCellType"]:
            if fallback in adata.obs.columns:
                label_col = fallback
                logger.info(f"  Using fallback label column: {label_col}")
                cfg["label_col"] = label_col
                break

    # ── Filter Unknown labels ────────────────────────────────
    n_before = adata.n_obs
    label_vals = adata.obs[label_col]
    unknown_mask = label_vals.isna() | (label_vals == "Unknown") | (label_vals == "nan") | (label_vals == "")

    if unknown_mask.sum() > 0:
        logger.info(f"  Filtering {unknown_mask.sum()} cells with Unknown/{label_col}")
        if use_backed:
            obs_idx = adata.obs_names[~unknown_mask]
            adata = adata[obs_idx].to_memory()
            use_backed = False  # no longer backed after slicing
        else:
            adata = adata[~unknown_mask].copy()
        logger.info(f"  After filtering: {adata.n_obs} cells (removed {n_before - adata.n_obs})")

    # Ensure batch col is categorical
    if not isinstance(adata.obs[batch_col].dtype, pd.CategoricalDtype):
        adata.obs[batch_col] = adata.obs[batch_col].astype("category")

    # Ensure label col is categorical
    if not isinstance(adata.obs[label_col].dtype, pd.CategoricalDtype):
        adata.obs[label_col] = adata.obs[label_col].astype("category")

    batch_counts = adata.obs[batch_col].value_counts()
    label_counts = adata.obs[label_col].value_counts()
    logger.info(f"  Batches: {dict(batch_counts)}")
    logger.info(f"  Labels ({len(label_counts)}): {dict(list(label_counts.items())[:10])}")

    # ── Select HVGs ──────────────────────────────────────────
    n_hvg = cfg.get("n_hvg", 2000)
    logger.info(f"  Selecting {n_hvg} HVGs (batch-aware)...")

    if n_hvg > adata.n_vars:
        n_hvg = adata.n_vars
        logger.info(f"  Reduced n_hvg to {n_hvg} (n_vars)")

    try:
        # Use scib's batch-aware HVG selection
        from scib.preprocessing import hvg_batch
        hvg_list = hvg_batch(
            adata, batch_key=batch_col, target_genes=n_hvg, adataOut=False
        )
    except Exception as e:
        logger.warning(f"  scib hvg_batch failed: {e}. Using scanpy default HVG.")
        sc.pp.highly_variable_genes(
            adata, n_top_genes=n_hvg, flavor="seurat_v3", batch_key=batch_col
        )
        hvg_list = adata.var_names[adata.var.highly_variable].tolist()

    logger.info(f"  Selected {len(hvg_list)} HVGs")

    # ── Subset to HVGs & make in-memory ──────────────────────
    adata = adata[:, hvg_list].copy()

    # Ensure log-normalized data in adata.X
    if "log1p" in adata.layers:
        adata.X = adata.layers["log1p"].copy()
        logger.info("  Set adata.X = layers['log1p']")
    else:
        logger.info("  No log1p layer found, using current adata.X")

    # Ensure sparse CSR for efficiency
    from scipy.sparse import issparse, csr_matrix
    if not issparse(adata.X):
        adata.X = csr_matrix(adata.X)

    # ── Store metadata ───────────────────────────────────────
    adata.uns["scib_benchmark_label_col"] = label_col
    adata.uns["scib_benchmark_batch_col"] = batch_col

    # ── Save processed copy ──────────────────────────────────
    logger.info(f"  Saving processed adata to {processed_path}")
    adata.write_h5ad(processed_path)

    logger.info(f"  Done: {adata.shape}")
    return adata


