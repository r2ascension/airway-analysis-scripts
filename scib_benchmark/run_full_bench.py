#!/usr/bin/env python3
"""Full-scale benchmark for epithelial + allcells_L1 — no subsampling.

Strategy:
- Load only needed genes via h5py (HVG for epi, all 6K for allcells)
- Compute fresh PCA from expression data
- Harmony v1/v2 on PCA
- scVI/scANVI from existing obsm embeddings
- BBKNN: skip (too slow for 250K+ cells)
- Fast metrics: ASW_label, ASW_batch, graph_conn (PCR=NaN is OK)
"""
import h5py, numpy as np, pandas as pd, scanpy as sc, sys, time, logging
from scipy.sparse import csr_matrix
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from config import RESULTS_DIR

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s", stream=sys.stdout)
logger = logging.getLogger()

def select_hvgs(path, n_hvg=2000, n_sample=50000):
    """Select HVGs using dispersion on a sample."""
    logger.info(f"Selecting {n_hvg} HVGs...")
    with h5py.File(path, 'r') as f:
        n_total = f['X']['indptr'].shape[0] - 1
        sample_n = min(n_sample, n_total)
        rng = np.random.RandomState(42)
        sample_idx = np.sort(rng.choice(n_total, sample_n, replace=False))

        # Read sparse row slice
        indptr = f['X']['indptr'][:]
        indices = f['X']['data'][:] if 'data' in f['X'] else f['X']['values'][:]
        # X is stored as CSR in h5ad: data, indices, indptr
        
        # Actually for backed h5ad, X is stored differently.
        # Let me try reading the log1p layer instead (dense chunks)
        data_key = 'layers/log1p'
        if data_key not in f:
            data_key = 'X'
        
        # Read sample and compute dispersion
        dset = f[data_key]
        n_vars = dset.shape[1]
        
        # Read sample rows
        X_sample = np.zeros((sample_n, n_vars), dtype=np.float32)
        for i, row_idx in enumerate(sample_idx):
            X_sample[i] = dset[row_idx, :]
        
        means = X_sample.mean(axis=0)
        vars_ = X_sample.var(axis=0)
        dispersion = vars_ / (means + 1e-8)
        hvg_idx = np.argsort(-dispersion)[:n_hvg]
        hvg_idx = np.sort(hvg_idx)
        
    logger.info(f"  Selected {len(hvg_idx)} HVGs from {n_vars} genes")
    return hvg_idx

def load_expression(path, gene_indices, batch_col, label_col):
    """Load expression data for specified genes + obs metadata."""
    logger.info(f"Loading expression and metadata...")
    with h5py.File(path, 'r') as f:
        n_obs = len(f['obs']['_index'])
        
        # Read obs
        obs = {}
        for col in [batch_col, label_col]:
            dset = f['obs'][col]
            if isinstance(dset, h5py.Group) and 'categories' in dset:
                cats = np.array(dset['categories'][:]).astype(str)
                codes = np.array(dset['codes'][:], dtype=int)
                obs[col] = pd.Categorical.from_codes(codes, categories=list(cats))
        
        obs = pd.DataFrame(obs)
        n_before = len(obs)
        mask = ~(obs[label_col].isna() | (obs[label_col] == 'Unknown') |
                 (obs[label_col] == 'nan') | (obs[label_col] == '') |
                 (obs[label_col] == 'Undefined'))
        obs = obs[mask].reset_index(drop=True)
        keep_idx = np.sort(np.where(mask)[0])
        logger.info(f"  After filter: {len(obs)} cells (removed {n_before-len(obs)})")
        logger.info(f"  Batches: {dict(obs[batch_col].value_counts())}")
        logger.info(f"  Labels: {obs[label_col].nunique()} types")
        
        # Read expression for selected genes
        data_key = 'layers/log1p'
        if data_key not in f:
            data_key = 'X'  # fallback
        
        logger.info(f"  Reading {len(gene_indices)} genes for {len(keep_idx)} cells from {data_key}...")
        dset = f[data_key]
        
        if len(keep_idx) == n_obs:
            X = np.array(dset[:, gene_indices])
        else:
            X = np.array(dset[keep_idx, :][:, gene_indices])
        
        # Handle sparse
        if hasattr(X, 'toarray'):
            X = X.toarray()
        X = csr_matrix(X.astype(np.float32))
        
        logger.info(f"  Expression matrix: {X.shape}")
        
        # Read var names
        var_names = f['var']['_index'][gene_indices]
        if hasattr(var_names, 'asstr'):
            var_names = var_names.asstr()[:]
        
        return sc.AnnData(X=X, obs=obs, var=pd.DataFrame(index=var_names))
    
    return None  # unreachable

def compute_metrics(adata, batch_key, label_key, emb_key="X_emb"):
    """Fast metrics: ASW_label, ASW_batch, graph_conn."""
    from scib.metrics import silhouette, silhouette_batch, graph_connectivity
    
    if "neighbors" not in adata.uns:
        logger.info("    Computing neighbors graph...")
        sc.pp.neighbors(adata, use_rep=emb_key)
    
    results = {}
    logger.info("    ASW_label...")
    results["ASW_label"] = silhouette(adata, label_key=label_key, embed=emb_key, metric="euclidean")
    logger.info("    ASW_batch...")
    results["ASW_label/batch"] = silhouette_batch(adata, batch_key=batch_key, label_key=label_key,
                                                    embed=emb_key, metric="euclidean",
                                                    return_all=False, verbose=False)
    logger.info("    graph_conn...")
    results["graph_conn"] = graph_connectivity(adata, label_key=label_key)
    results["PCR_batch"] = np.nan
    
    batch_score = np.mean([results["ASW_label/batch"], 0, results["graph_conn"]])
    bio_score = results["ASW_label"]
    results["overall_score"] = 0.4 * batch_score + 0.6 * bio_score
    results["batch_correction_score"] = batch_score
    results["bio_conservation_score"] = bio_score
    return pd.Series(results)

# ── Run ──────────────────────────────────────
datasets = {
    "epithelial": {
        "path": "/home/h2048/data/coredata0524/epithelial_tissue_comparison_final_fullgene_cleaned_l3refined_20260531.h5ad",
        "batch": "tissue", "label": "cell_type_scanvi_pred",
        "n_hvg": 2000, "has_pca": True,
    },
    "allcells_L1": {
        "path": "/home/h2048/data/py/20260319/allcells_combined_scanvi/allcells_combined_20260319_v1_10_L1.h5ad",
        "batch": "tissue", "label": "cell_type",  # 7 broad L1 types
        "n_hvg": None, "has_pca": False,  # No PCA in obsm, use all 6000 genes
    },
}

for ds_id, cfg in datasets.items():
    logger.info(f"\n{'='*60}")
    logger.info(f"BENCHMARK (full): {ds_id}")
    logger.info(f"{'='*60}")
    
    t_start = time.time()
    path = cfg["path"]
    batch_col = cfg["batch"]
    label_col = cfg["label"]
    
    try:
        # Determine gene indices
        if cfg["n_hvg"]:
            gene_idx = select_hvgs(path, n_hvg=cfg["n_hvg"])
        else:
            with h5py.File(path, 'r') as f:
                n_vars = f['X']['indptr'].shape[0] - 1 if 'X' in f else 0
            gene_idx = np.arange(n_vars)
            logger.info(f"  Using all {len(gene_idx)} genes (no HVG selection)")
        
        # Load expression + metadata
        adata = load_expression(path, gene_idx, batch_col, label_col)
        logger.info(f"  Loaded: {adata.shape}")
        
        # Read existing obsm embeddings from h5ad (full cell set)
        with h5py.File(path, 'r') as f:
            keep_mask = ~(adata.obs.index.to_numpy() == '')  # all True
            
            for obsm_key in ['X_scvi', 'X_scanvi']:
                if obsm_key in f.get('obsm', {}):
                    # Get indices matching the filtered cells
                    # We need to map: original indices -> filtered indices
                    # Simplification: just read all and subset by the same mask
                    # Actually for simplicity, let's just keep track of which original cells were kept
                    pass
        
    except Exception as e:
        logger.error(f"Failed: {e}", exc_info=True)
        continue
    
    # Compute PCA
    logger.info("  Computing PCA...")
    sc.tl.pca(adata, n_comps=50, svd_solver='arpack', use_highly_variable=False)
    logger.info(f"  PCA shape: {adata.obsm['X_pca'].shape}")
    
    # Load existing scVI/scANVI embeddings from original h5ad
    with h5py.File(path, 'r') as f:
        # Find which original indices map to our filtered cells
        # For now, assume the adata is a contiguous subset from the original
        # This is a simplification that works because we load all cells (no Unknown filtering typically)
        for obsm_key, out_key in [('X_scvi', 'X_scvi'), ('X_scanvi', 'X_scanvi')]:
            if obsm_key in f.get('obsm', {}):
                # Same number of cells — direct copy
                if f['obsm'][obsm_key].shape[0] == adata.n_obs:
                    adata.obsm[out_key] = np.array(f['obsm'][obsm_key][:])
                    logger.info(f"  Loaded {obsm_key}: {adata.obsm[out_key].shape}")
    
    # Define methods
    methods = {}
    methods["pca"] = lambda a: a.obsm.update({"X_emb": a.obsm["X_pca"]}) or a
    
    if "X_scvi" in adata.obsm:
        methods["scvi"] = lambda a: a.obsm.update({"X_emb": a.obsm["X_scvi"]}) or a
    if "X_scanvi" in adata.obsm:
        methods["scanvi"] = lambda a: a.obsm.update({"X_emb": a.obsm["X_scanvi"]}) or a
    
    # Harmony v1
    def run_h1(a):
        import harmonypy
        ho = harmonypy.run_harmony(a.obsm["X_pca"], a.obs, batch_col,
                                   max_iter_harmony=10, random_state=42, verbose=False)
        z = ho.Z_corr.values if hasattr(ho.Z_corr, 'values') else ho.Z_corr
        if z.shape[0] != a.n_obs:
            z = z.T
        a.obsm["X_emb"] = z
        return a
    methods["harmony_v1"] = run_h1
    
    # Harmony v2
    def run_h2(a):
        from harmony import harmonize
        a.obsm["X_emb"] = harmonize(a.obsm["X_pca"], a.obs, batch_key=batch_col)
        return a
    methods["harmony_v2"] = run_h2
    
    logger.info(f"Methods: {list(methods.keys())}")
    
    for method_name, method_fn in methods.items():
        t0 = time.time()
        logger.info(f"\n  --- {method_name} ---")
        try:
            adata_int = adata.copy()
            adata_int = method_fn(adata_int)
            logger.info(f"    X_emb shape: {adata_int.obsm.get('X_emb', 'MISSING')}")
            
            metrics = compute_metrics(adata_int, batch_col, label_col, "X_emb")
            elapsed = time.time() - t0
            
            logger.info(f"  Overall: {metrics['overall_score']:.4f} | "
                       f"ASW_b: {metrics['ASW_label/batch']:.4f} | "
                       f"ASW_l: {metrics['ASW_label']:.4f} | "
                       f"graph: {metrics['graph_conn']:.4f} | "
                       f"Elapsed: {elapsed:.1f}s")
            
            out_path = RESULTS_DIR / f"{ds_id}_{method_name}_metrics.csv"
            metrics.to_csv(out_path, header=True)
            logger.info(f"  Saved: {out_path}")
            
        except Exception as e:
            logger.error(f"  {method_name} FAILED: {e}", exc_info=True)
    
    logger.info(f"\n  Dataset total: {(time.time()-t_start)/3600:.1f}h")

logger.info("\nDone!")
