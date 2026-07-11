"""Integration method implementations for scIB benchmark.

Each method takes an AnnData object with log-normalized data in .X and
counts in .layers['counts'], and writes the integrated embedding to .obsm['X_emb'].
"""
import logging
import numpy as np
import scanpy as sc

logger = logging.getLogger(__name__)


def run_pca(adata: sc.AnnData, n_comps: int = 50) -> sc.AnnData:
    """PCA baseline (no batch correction).

    Uses log-normalized data in adata.X.
    """
    logger.info("  Running PCA baseline...")
    adata_int = adata.copy()
    sc.tl.pca(adata_int, n_comps=n_comps, svd_solver="arpack", use_highly_variable=False)
    adata_int.obsm["X_emb"] = adata_int.obsm["X_pca"]
    logger.info(f"    PCA done: X_emb shape={adata_int.obsm['X_emb'].shape}")
    return adata_int


def run_harmony_v1(adata: sc.AnnData, batch_key: str, n_comps: int = 50) -> sc.AnnData:
    """Harmony v1 using harmonypy (Kamil Slowikowski port of R harmony).

    https://github.com/slowkow/harmonypy

    Signature: run_harmony(data_mat, meta_data, vars_use, theta=..., ...)
      data_mat: ndarray (cells x PCs)
      meta_data: DataFrame
      vars_use: column name in meta_data for batch
    """
    logger.info("  Running Harmony v1 (harmonypy)...")
    import harmonypy

    adata_int = adata.copy()

    # Run PCA first (harmonypy needs PCA input)
    if "X_pca" not in adata_int.obsm:
        sc.tl.pca(adata_int, n_comps=n_comps, svd_solver="arpack", use_highly_variable=False)

    # harmonypy.run_harmony expects ndarray, DataFrame, and batch column name
    ho = harmonypy.run_harmony(
        adata_int.obsm["X_pca"],          # ndarray: cells x PCs
        adata_int.obs,                      # DataFrame with metadata
        batch_key,                          # column name for batch
        max_iter_harmony=10,
        random_state=42,
        verbose=False,
    )
    # ho.Z_corr is a DataFrame (cells x PCs); take values for ndarray
    z_corr = ho.Z_corr.values if hasattr(ho.Z_corr, 'values') else ho.Z_corr
    # Handle transposed output (PCs x cells instead of cells x PCs)
    if z_corr.shape[0] != adata_int.n_obs:
        z_corr = z_corr.T
    adata_int.obsm["X_emb"] = z_corr

    logger.info(f"    Harmony v1 done: X_emb shape={adata_int.obsm['X_emb'].shape}")
    return adata_int


def run_harmony_v2(adata: sc.AnnData, batch_key: str, n_comps: int = 50) -> sc.AnnData:
    """Harmony v2 using harmony-pytorch.

    https://github.com/lilab-bcb/harmony-pytorch
    """
    logger.info("  Running Harmony v2 (harmony-pytorch)...")
    from harmony import harmonize
    import pandas as pd

    adata_int = adata.copy()

    # Run PCA first
    if "X_pca" not in adata_int.obsm:
        sc.tl.pca(adata_int, n_comps=n_comps, svd_solver="arpack", use_highly_variable=False)

    # harmony-pytorch's harmonize expects PCA as ndarray and obs as DataFrame
    result = harmonize(
        adata_int.obsm["X_pca"],
        adata_int.obs,
        batch_key=batch_key,
    )
    adata_int.obsm["X_emb"] = result
    logger.info(f"    Harmony v2 done: X_emb shape={adata_int.obsm['X_emb'].shape}")
    return adata_int


def run_bbknn(adata: sc.AnnData, batch_key: str, n_comps: int = 50) -> sc.AnnData:
    """BBKNN: Batch-Balanced kNN.

    Uses the scib wrapper which handles PCA internally.
    """
    logger.info("  Running BBKNN...")
    import bbknn

    adata_int = adata.copy()

    # BBKNN needs PCA first
    if "X_pca" not in adata_int.obsm:
        sc.tl.pca(adata_int, n_comps=n_comps, svd_solver="arpack", use_highly_variable=False)

    # bbknn modifies adata in place, use copy
    adata_int = bbknn.bbknn(
        adata_int,
        batch_key=batch_key,
        copy=True,
        neighbors_within_batch=min(25, int(adata_int.n_obs / len(adata_int.obs[batch_key].cat.categories) * 0.5)),
    )

    # Compute UMAP on bbknn graph to get X_emb (scib uses neighbors embedding)
    sc.tl.umap(adata_int)
    adata_int.obsm["X_emb"] = adata_int.obsm["X_umap"]
    logger.info(f"    BBKNN done: X_emb (UMAP) shape={adata_int.obsm['X_emb'].shape}")
    return adata_int


def run_scvi_integration(adata: sc.AnnData, batch_key: str, max_epochs: int = None) -> sc.AnnData:
    """scVI integration.

    Uses raw counts from adata.layers['counts']. Requires GPU.
    """
    logger.info("  Running scVI integration...")

    adata_int = adata.copy()

    # Ensure counts layer exists
    if "counts" not in adata_int.layers:
        raise ValueError("adata.layers['counts'] is required for scVI")

    # scVI setup
    from scvi.model import SCVI
    SCVI.setup_anndata(adata_int, layer="counts", batch_key=batch_key)

    # Model configuration
    n_latent = 30
    model = SCVI(
        adata_int,
        gene_likelihood="nb",
        n_layers=2,
        n_latent=n_latent,
        n_hidden=128,
    )

    if max_epochs is None:
        max_epochs = int(min([round((20000 / adata_int.n_obs) * 400), 400]))

    logger.info(f"    Training scVI for {max_epochs} epochs...")
    model.train(
        max_epochs=max_epochs,
        train_size=1.0,
        accelerator="gpu",
        devices=1,
        plan_kwargs={"lr": 1e-3},
    )

    adata_int.obsm["X_emb"] = model.get_latent_representation()
    logger.info(f"    scVI done: X_emb shape={adata_int.obsm['X_emb'].shape}")
    return adata_int


def run_scvi_from_existing(
    adata: sc.AnnData,
    original_path: str,
    **kwargs,
) -> sc.AnnData:
    """scVI — read pre-computed X_scvi embedding from original full-gene h5ad.

    No training needed; the original h5ad already has X_scvi in obsm.
    Maps embedding by cell barcode to the processed (HVG-subsetted) adata.
    """
    logger.info("  Loading pre-existing scVI embedding...")
    adata_src = sc.read_h5ad(original_path, backed="r")
    logger.info(f"    Source shape: {adata_src.shape}")

    # Get embedding for cells present in processed adata
    common_cells = adata.obs_names.intersection(adata_src.obs_names)
    logger.info(f"    Common cells: {len(common_cells)} / {adata.n_obs}")

    if "X_scvi" not in adata_src.obsm:
        raise KeyError(f"X_scvi not found in obsm. Available: {list(adata_src.obsm.keys())}")

    emb_full = adata_src[common_cells].obsm["X_scvi"]
    # Convert to dense if backed mode returns sparse
    if hasattr(emb_full, "toarray"):
        emb_full = emb_full.toarray()
    elif hasattr(emb_full, "to_numpy"):
        emb_full = emb_full.to_numpy()

    del adata_src

    adata_int = adata.copy()
    adata_int.obsm["X_emb"] = emb_full
    logger.info(f"    scVI (existing) done: X_emb shape={emb_full.shape}")
    return adata_int


def run_scanvi_from_existing(
    adata: sc.AnnData,
    original_path: str,
    **kwargs,
) -> sc.AnnData:
    """scANVI — read pre-computed X_scanvi embedding from original full-gene h5ad.

    No training needed; the original h5ad already has X_scanvi in obsm.
    Maps embedding by cell barcode to the processed (HVG-subsetted) adata.
    """
    logger.info("  Loading pre-existing scANVI embedding...")
    adata_src = sc.read_h5ad(original_path, backed="r")
    logger.info(f"    Source shape: {adata_src.shape}")

    # Get embedding for cells present in processed adata
    common_cells = adata.obs_names.intersection(adata_src.obs_names)
    logger.info(f"    Common cells: {len(common_cells)} / {adata.n_obs}")

    if "X_scanvi" not in adata_src.obsm:
        raise KeyError(f"X_scanvi not found in obsm. Available: {list(adata_src.obsm.keys())}")

    emb_full = adata_src[common_cells].obsm["X_scanvi"]
    if hasattr(emb_full, "toarray"):
        emb_full = emb_full.toarray()
    elif hasattr(emb_full, "to_numpy"):
        emb_full = emb_full.to_numpy()

    del adata_src

    adata_int = adata.copy()
    adata_int.obsm["X_emb"] = emb_full
    logger.info(f"    scANVI (existing) done: X_emb shape={emb_full.shape}")
    return adata_int


def run_scanvi_integration(
    adata: sc.AnnData,
    batch_key: str,
    label_key: str,
    max_epochs: int = None,
) -> sc.AnnData:
    """scANVI integration (semi-supervised scVI).

    Uses raw counts. First trains scVI, then scANVI.
    """
    logger.info("  Running scANVI integration...")

    adata_int = adata.copy()

    if "counts" not in adata_int.layers:
        raise ValueError("adata.layers['counts'] is required for scANVI")

    from scvi.model import SCVI, SCANVI

    # Calculate epochs
    if max_epochs is None:
        n_epochs_scVI = int(min([round((20000 / adata_int.n_obs) * 400), 400]))
    else:
        n_epochs_scVI = max_epochs
    n_epochs_scANVI = int(min([10, max([2, round(n_epochs_scVI / 3.0)])]))

    # Step 1: scVI
    SCVI.setup_anndata(adata_int, layer="counts", batch_key=batch_key)
    model = SCVI(
        adata_int,
        gene_likelihood="nb",
        n_layers=2,
        n_latent=30,
        n_hidden=128,
    )
    logger.info(f"    Training scVI (step 1) for {n_epochs_scVI} epochs...")
    model.train(
        max_epochs=n_epochs_scVI,
        train_size=1.0,
        accelerator="gpu",
        devices=1,
        plan_kwargs={"lr": 1e-3},
    )

    # Step 2: scANVI
    # Determine an unlabeled category not in the data
    existing_labels = set(adata_int.obs[label_key].cat.categories)
    unlabeled_cat = "UnknownUnknown"
    while unlabeled_cat in existing_labels:
        unlabeled_cat += "_"

    logger.info(f"    Training scANVI (step 2) for {n_epochs_scANVI} epochs...")
    scanvi_model = SCANVI.from_scvi_model(
        scvi_model=model,
        labels_key=label_key,
        unlabeled_category=unlabeled_cat,
    )
    scanvi_model.train(
        max_epochs=n_epochs_scANVI,
        train_size=1.0,
        accelerator="gpu",
        devices=1,
    )

    adata_int.obsm["X_emb"] = scanvi_model.get_latent_representation()
    logger.info(f"    scANVI done: X_emb shape={adata_int.obsm['X_emb'].shape}")
    return adata_int


# Method name -> function mapping
INTEGRATION_METHODS = {
    "pca": run_pca,
    "harmony_v1": run_harmony_v1,
    "harmony_v2": run_harmony_v2,
    "bbknn": run_bbknn,
    "scvi": run_scvi_from_existing,
    "scanvi": run_scanvi_from_existing,
}
