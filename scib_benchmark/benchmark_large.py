#!/usr/bin/env python3
"""Benchmark large datasets using pre-existing embeddings from h5ad (fast h5py read).

For these large datasets, we use embeddings already stored in the h5ad:
- PCA: X_pca from obsm
- scVI: X_scvi from obsm
- scANVI: X_scanvi from obsm
- Harmony v1/v2: computed on X_pca
- BBKNN: skipped (requires full expression matrix)

All methods are evaluated on the SAME cells with the SAME labels — a fair comparison
of embedding spaces.
"""
import sys, os, logging, time, json
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
import scanpy as sc

sys.path.insert(0, str(Path(__file__).parent))
from config import OUTPUT_ROOT, RESULTS_DIR, SUMMARY_DIR, DATASETS, PCA_N_COMPS
from evaluate import compute_metrics_fast, compute_overall_score

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger(__name__)


def build_adata_from_h5ad(path: str, batch_col: str, label_col: str,
                          emb_keys: dict) -> sc.AnnData:
    """Build lightweight AnnData with obs + embeddings from h5ad using h5py."""
    logger.info(f"  Reading metadata from {Path(path).name}...")
    with h5py.File(path, 'r') as f:
        n_obs = len(f['obs']['_index'])
        n_vars = len(f['var']['_index'])
        logger.info(f"  Shape: {n_obs} × {n_vars}")

        # Read obs — handle both Group (categorical: {categories, codes}) and Dataset formats
        obs_dict = {}
        for col in [batch_col, label_col]:
            if col not in f['obs']:
                logger.warning(f"  Column '{col}' not found in obs. Available: {list(f['obs'].keys())[:20]}")
                continue
            dset = f['obs'][col]
            try:
                if isinstance(dset, h5py.Group) and 'categories' in dset and 'codes' in dset:
                    # Categorical stored as group
                    cats = np.array(dset['categories'][:])
                    if cats.dtype.kind == 'S':
                        cats = np.array([c.decode('utf-8') for c in cats])
                    codes = np.array(dset['codes'][:], dtype=int)
                    obs_dict[col] = pd.Categorical.from_codes(codes, categories=list(cats))
                elif hasattr(dset, 'attrs') and 'categories' in dset.attrs:
                    cats = [c.decode() if isinstance(c, bytes) else c for c in dset.attrs['categories']]
                    codes = np.array(dset[:], dtype=int)
                    obs_dict[col] = pd.Categorical.from_codes(codes, categories=cats)
                elif hasattr(dset, 'asstr'):
                    obs_dict[col] = np.array(dset.asstr()[:])
                elif hasattr(dset, 'shape'):
                    raw = np.array(dset[:])
                    if raw.dtype.kind == 'S':
                        raw = np.array([x.decode('utf-8') if isinstance(x, bytes) else x for x in raw])
                    obs_dict[col] = raw
                else:
                    logger.warning(f"  Cannot read column '{col}': type={type(dset)}")
            except Exception as e:
                logger.error(f"  Failed to read column '{col}': {e}")
                raise

        obs = pd.DataFrame(obs_dict, index=range(n_obs))

        # Filter Unknown labels
        n_before = len(obs)
        label_vals = obs[label_col]
        unknown_mask = label_vals.isna() | (label_vals == 'Unknown') | (label_vals == 'nan') | (label_vals == '')
        if unknown_mask.sum() > 0:
            logger.info(f"  Filtering {unknown_mask.sum()} Unknown cells")
            obs = obs[~unknown_mask]
            keep_idx = np.where(~unknown_mask)[0]
        else:
            keep_idx = np.arange(n_before)

        obs[batch_col] = obs[batch_col].astype('category')
        obs[label_col] = obs[label_col].astype('category')
        logger.info(f"  After filter: {len(obs)} cells")
        logger.info(f"  Batches: {dict(obs[batch_col].value_counts())}")
        logger.info(f"  Labels: {obs[label_col].nunique()} types")

        # Read embeddings
        obs_idx = obs.index.tolist()
        adata = sc.AnnData(obs=obs)
        adata.uns['scib_benchmark_label_col'] = label_col
        adata.uns['scib_benchmark_batch_col'] = batch_col

        for method_key, obsm_key in emb_keys.items():
            if obsm_key in f['obsm']:
                emb = f['obsm'][obsm_key][keep_idx, :]
                adata.obsm[method_key] = emb
                logger.info(f"  Loaded {obsm_key} → obsm['{method_key}']: {emb.shape}")

        return adata


def run_benchmark_large(dataset_id: str):
    """Run benchmark for large dataset using existing embeddings."""
    cfg = DATASETS[dataset_id]
    path = cfg["path"]
    batch_col = cfg["batch_col"]
    label_col = cfg["label_col"]

    logger.info(f"{'='*60}")
    logger.info(f"BENCHMARK (large): {dataset_id}")
    logger.info(f"{'='*60}")

    # Define which embeddings to extract
    emb_keys = {
        "X_pca": "X_pca",
        "X_scvi": "X_scvi",
        "X_scanvi": "X_scanvi",
    }

    # Load
    adata = build_adata_from_h5ad(path, batch_col, label_col, emb_keys)

    # Ensure X_pca exists (compute if not)
    if "X_pca" not in adata.obsm:
        logger.info("  No X_pca found, need to compute...")
        # This requires expression data — skip for now
        logger.warning("  Skipping PCA — no expression data available")
    else:
        logger.info(f"  Using existing X_pca: {adata.obsm['X_pca'].shape}")

    # ── Run methods ────────────────────────────────────────
    methods_to_run = []
    if "X_pca" in adata.obsm:
        methods_to_run.extend(["pca", "harmony_v1", "harmony_v2"])
    if "X_scvi" in adata.obsm:
        methods_to_run.append("scvi")
    if "X_scanvi" in adata.obsm:
        methods_to_run.append("scanvi")

    for method_name in methods_to_run:
        logger.info(f"\n  --- {method_name} ---")
        start_time = time.time()

        try:
            adata_int = adata.copy()

            if method_name == "pca":
                adata_int.obsm["X_emb"] = adata_int.obsm["X_pca"]
            elif method_name == "scvi":
                adata_int.obsm["X_emb"] = adata_int.obsm["X_scvi"]
            elif method_name == "scanvi":
                adata_int.obsm["X_emb"] = adata_int.obsm["X_scanvi"]
            elif method_name == "harmony_v1":
                import harmonypy
                emb = harmonypy.run_harmony(
                    adata_int.obsm["X_pca"], adata_int.obs, batch_col,
                    max_iter_harmony=10, random_state=42, verbose=False,
                )
                adata_int.obsm["X_emb"] = emb.Z_corr.values if hasattr(emb.Z_corr, 'values') else emb.Z_corr
            elif method_name == "harmony_v2":
                from harmony import harmonize
                result = harmonize(adata_int.obsm["X_pca"], adata_int.obs, batch_key=batch_col)
                adata_int.obsm["X_emb"] = result

            # Compute metrics (fast mode — no NMI/ARI for large datasets)
            metrics_series = compute_metrics_fast(
                adata_int, batch_key=batch_col, label_key=label_col,
            )
            scores = compute_overall_score(metrics_series)
            elapsed = time.time() - start_time
            logger.info(f"  Elapsed: {elapsed:.1f}s")
            logger.info(f"  Overall: {scores['overall_score']:.4f} | "
                        f"Batch correction: {scores['batch_correction_score']:.4f} | "
                        f"Bio conservation: {scores['bio_conservation_score']:.4f}")

            # Save
            result_path = RESULTS_DIR / f"{dataset_id}_{method_name}_metrics.csv"
            metrics_series.to_csv(result_path, header=True)

        except Exception as e:
            elapsed = time.time() - start_time
            logger.error(f"  {method_name} FAILED after {elapsed:.1f}s: {e}", exc_info=True)

    logger.info(f"  Done: {dataset_id}")


def main():
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--dataset", type=str, nargs="*", help="Datasets to benchmark")
    args = parser.parse_args()

    if args.dataset:
        run_list = [d for d in args.dataset if d in DATASETS]
    else:
        run_list = ["epithelial", "allcells_L1"]

    for ds in run_list:
        run_benchmark_large(ds)

    logger.info("All done!")


if __name__ == "__main__":
    main()
