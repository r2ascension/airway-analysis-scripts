"""Full-scale benchmark for large datasets. No subsampling."""
import h5py, numpy as np, pandas as pd, scanpy as sc, time, logging, sys
from scipy.sparse import csr_matrix
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from config import RESULTS_DIR

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s", stream=sys.stdout)
logger = logging.getLogger()

def run_one(ds_id, path, batch_col, label_col, need_hvg=False):
    t_start = time.time()
    logger.info(f"\n{'='*60}")
    logger.info(f"BENCHMARK: {ds_id} (full scale)")
    logger.info(f"{'='*60}")

    # Step 1: HVG selection (if needed)
    hvg_names = None
    if need_hvg:
        logger.info("Selecting HVGs via h5py sample...")
        with h5py.File(path, 'r') as f:
            n_obs = len(f['obs']['_index'])
            n_var = f['layers/log1p'].shape[1]
            sample_n = min(50000, n_obs)
            rng = np.random.RandomState(42)
            idx = np.sort(rng.choice(n_obs, sample_n, replace=False))
            X_sample = np.array(f['layers/log1p'][idx, :], dtype=np.float32)
            means = X_sample.mean(axis=0)
            dispersion = X_sample.var(axis=0) / (means + 1e-8)
            hvg_idx = np.sort(np.argsort(-dispersion)[:2000])
            hvg_names_raw = f['var']['_index'][hvg_idx]
            hvg_names = list(hvg_names_raw.asstr()[:] if hasattr(hvg_names_raw, 'asstr') else hvg_names_raw)
            logger.info(f"  Selected {len(hvg_names)} HVGs in {time.time()-t_start:.1f}s")

    # Step 2: Backed load + subset + convert
    t1 = time.time()
    logger.info("Loading backed...")
    adata = sc.read_h5ad(path, backed='r')
    logger.info(f"  Backed load: {time.time()-t1:.1f}s")

    t1 = time.time()
    if hvg_names:
        adata = adata[:, hvg_names]
    adata = adata.to_memory()
    logger.info(f"  to_memory: {time.time()-t1:.1f}s, shape={adata.shape}")

    # Use log1p as X
    adata.X = adata.layers['log1p'].copy()

    # Filter labels if needed
    mask = ~(adata.obs[label_col].isna() | (adata.obs[label_col] == 'Unknown') |
             (adata.obs[label_col] == 'nan') | (adata.obs[label_col] == '') |
             (adata.obs[label_col] == 'Undefined'))
    if not mask.all():
        adata = adata[mask].copy()
        logger.info(f"  After filter: {adata.shape}")

    logger.info(f"  Batches: {dict(adata.obs[batch_col].value_counts())}")
    logger.info(f"  Labels: {adata.obs[label_col].nunique()} types")

    # Step 3: PCA
    t1 = time.time()
    logger.info("Computing PCA...")
    sc.tl.pca(adata, n_comps=50, svd_solver='arpack', use_highly_variable=False)
    logger.info(f"  PCA: {time.time()-t1:.1f}s, shape={adata.obsm['X_pca'].shape}")

    # Step 4: Load existing scVI/scANVI from original h5ad
    logger.info("Loading existing scVI/scANVI embeddings...")
    with h5py.File(path, 'r') as f:
        for obsm_key in ['X_scvi', 'X_scanvi']:
            if obsm_key in f.get('obsm', {}):
                emb = np.array(f['obsm'][obsm_key][:])
                if emb.shape[0] == adata.n_obs:
                    adata.obsm[obsm_key] = emb
                    logger.info(f"  {obsm_key}: {emb.shape}")

    # Step 5: Run methods + fast metrics
    from scib.metrics import silhouette, silhouette_batch, graph_connectivity

    def do_metrics(a, emb_key="X_emb"):
        sc.pp.neighbors(a, use_rep=emb_key)
        r = {}
        r["ASW_label"] = silhouette(a, label_key=label_col, embed=emb_key, metric="euclidean")
        r["ASW_label/batch"] = silhouette_batch(a, batch_key=batch_col, label_key=label_col,
                                                  embed=emb_key, metric="euclidean",
                                                  return_all=False, verbose=False)
        r["graph_conn"] = graph_connectivity(a, label_key=label_col)
        r["PCR_batch"] = np.nan
        bs = np.mean([r["ASW_label/batch"], 0, r["graph_conn"]])
        r["overall_score"] = 0.4 * bs + 0.6 * r["ASW_label"]
        r["batch_correction_score"] = bs
        r["bio_conservation_score"] = r["ASW_label"]
        return pd.Series(r)

    methods = {}
    methods["pca"] = lambda a: (a.obsm.update({"X_emb": a.obsm["X_pca"]}), a)[1]

    def run_h1(a):
        import harmonypy
        ho = harmonypy.run_harmony(a.obsm["X_pca"], a.obs, batch_col,
                                   max_iter_harmony=10, random_state=42, verbose=False)
        z = ho.Z_corr.values if hasattr(ho.Z_corr, 'values') else ho.Z_corr
        if z.shape[0] != a.n_obs: z = z.T
        a.obsm["X_emb"] = z; return a
    methods["harmony_v1"] = run_h1

    def run_h2(a):
        from harmony import harmonize
        a.obsm["X_emb"] = harmonize(a.obsm["X_pca"], a.obs, batch_key=batch_col)
        return a
    methods["harmony_v2"] = run_h2

    if "X_scvi" in adata.obsm:
        methods["scvi"] = lambda a: (a.obsm.update({"X_emb": a.obsm["X_scvi"]}), a)[1]
    if "X_scanvi" in adata.obsm:
        methods["scanvi"] = lambda a: (a.obsm.update({"X_emb": a.obsm["X_scanvi"]}), a)[1]

    logger.info(f"Methods: {list(methods.keys())}")

    for mname, mfn in methods.items():
        t0 = time.time()
        logger.info(f"\n  --- {mname} ---")
        try:
            ai = adata.copy()
            ai = mfn(ai)
            logger.info(f"    X_emb: {ai.obsm.get('X_emb', '?').shape}")
            metrics = do_metrics(ai)
            e = time.time() - t0
            logger.info(f"  Overall: {metrics['overall_score']:.4f} | "
                       f"ASW_b: {metrics['ASW_label/batch']:.4f} | "
                       f"ASW_l: {metrics['ASW_label']:.4f} | "
                       f"graph: {metrics['graph_conn']:.4f} | "
                       f"Elapsed: {e:.1f}s")
            metrics.to_csv(RESULTS_DIR / f"{ds_id}_{mname}_metrics.csv", header=True)
        except Exception as ex:
            logger.error(f"  FAILED: {ex}", exc_info=True)

    logger.info(f"\n  Dataset done: {ds_id} ({((time.time()-t_start)/60):.1f} min)")

# ── Run ──
run_one("allcells_L1",
        "/home/h2048/data/py/20260319/allcells_combined_scanvi/allcells_combined_20260319_v1_10_L1.h5ad",
        "tissue", "cell_type", need_hvg=False)

run_one("epithelial",
        "/home/h2048/data/coredata0524/epithelial_tissue_comparison_final_fullgene_cleaned_l3refined_20260531.h5ad",
        "tissue", "cell_type_scanvi_pred", need_hvg=True)

logger.info("\nAll done!")
