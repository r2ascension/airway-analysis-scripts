"""scIB metrics evaluation wrapper."""
import logging
import numpy as np
import pandas as pd
import scanpy as sc

from config import METRICS_KWARGS, METRICS_KWARGS_LARGE, LARGE_DATASETS, N_CORES

logger = logging.getLogger(__name__)


def compute_metrics(
    adata_unintegrated: sc.AnnData,
    adata_integrated: sc.AnnData,
    batch_key: str,
    label_key: str,
    dataset_id: str = "",
) -> pd.Series:
    """Compute scIB metrics on integrated data using metrics_fast.

    Uses metrics_fast which avoids heavy metrics (kBET, LISI, cell_cycle,
    hvg_overlap, trajectory) that have dependency/compatibility issues.

    metrics_fast includes:
      Bio: ASW_label, isolated_label_silhouette (+ hvg_overlap we may skip)
      Batch: ASW_batch, PCR_batch, graph_conn
    """
    kwargs = METRICS_KWARGS_LARGE.copy() if dataset_id in LARGE_DATASETS else METRICS_KWARGS.copy()

    # Ensure X_emb exists in both objects
    for name, obj in [("unintegrated", adata_unintegrated), ("integrated", adata_integrated)]:
        if "X_emb" not in obj.obsm:
            if "X_pca" in obj.obsm:
                obj.obsm["X_emb"] = obj.obsm["X_pca"]
                logger.warning(f"  Using X_pca as X_emb for {name}")
            else:
                raise KeyError(f"No 'X_emb' or 'X_pca' in obsm for {name}")

    # Ensure label and batch columns exist in both
    for col, col_name in [(label_key, "label"), (batch_key, "batch")]:
        for obj_name, obj in [("unintegrated", adata_unintegrated), ("integrated", adata_integrated)]:
            if col not in obj.obs.columns:
                raise KeyError(f"Column '{col}' ({col_name}) not found in {obj_name}")

    logger.info(f"  Computing scIB metrics...")

    # Ensure neighbors graph is computed (needed for graph_connectivity, NMI, ARI)
    if "neighbors" not in adata_integrated.uns:
        logger.info("    Computing neighbors graph...")
        sc.pp.neighbors(adata_integrated, use_rep="X_emb")

    all_results = {}

    # Try metrics() with explicit flags, skipping hvg_overlap (has pandas/scanpy bug)
    try:
        from scib.metrics import metrics as metrics_fn
        results = metrics_fn(
            adata_unintegrated,
            adata_integrated,
            batch_key=batch_key,
            label_key=label_key,
            silhouette_=True,
            pcr_=True,
            graph_conn_=True,
            isolated_labels_asw_=True,
            nmi_=True,
            ari_=True,
            hvg_score_=False,  # skip: pd.cut duplicate bins bug
            **{k: v for k, v in kwargs.items()
               if k not in ["kBET_", "ilisi_", "clisi_", "n_cores", "subsample", "type_"]},
        )
        if isinstance(results, pd.DataFrame):
            results = results.squeeze()
        for idx, val in results.items():
            all_results[idx] = val
        logger.info(f"  core metrics: {len(results)} values")
    except Exception as e:
        logger.warning(f"  core metrics failed: {e}")

    # Try adding kBET (needs rpy2)
    try:
        from scib.metrics import kBET
        kbet_val = kBET(
            adata_integrated,
            batch_key=batch_key,
            label_key=label_key,
            type_=kwargs.get("type_"),
            embed=kwargs.get("embed", "X_emb"),
            scaled=True,
            verbose=False,
        )
        all_results["kBET"] = kbet_val
        logger.info(f"  kBET={kbet_val:.4f}")
    except Exception as e:
        logger.warning(f"  kBET failed: {e}")
        all_results["kBET"] = np.nan

    # Try adding iLISI (needs lisi package)
    try:
        from scib.metrics import ilisi_graph
        ilisi_val = ilisi_graph(
            adata_integrated,
            batch_key=batch_key,
            type_=kwargs.get("type_"),
            subsample=kwargs.get("subsample", 0.5) * 100,
            scale=True,
            n_cores=N_CORES,
            verbose=False,
        )
        all_results["iLISI"] = ilisi_val
        logger.info(f"  iLISI={ilisi_val:.4f}")
    except Exception as e:
        logger.warning(f"  iLISI failed: {e}")
        all_results["iLISI"] = np.nan

    # Try adding cLISI
    try:
        from scib.metrics import clisi_graph
        clisi_val = clisi_graph(
            adata_integrated,
            batch_key=batch_key,
            label_key=label_key,
            type_=kwargs.get("type_"),
            subsample=kwargs.get("subsample", 0.5) * 100,
            scale=True,
            n_cores=N_CORES,
            verbose=False,
        )
        all_results["cLISI"] = clisi_val
        logger.info(f"  cLISI={clisi_val:.4f}")
    except Exception as e:
        logger.warning(f"  cLISI failed: {e}")
        all_results["cLISI"] = np.nan

    results_series = pd.Series(all_results)
    logger.info(f"  Total metrics collected: {len(results_series)}")
    return results_series


def compute_metrics_fast(
    adata_integrated: sc.AnnData,
    batch_key: str,
    label_key: str,
) -> pd.Series:
    """Compute only fast metrics (no NMI/ARI clustering optimization).

    For very large datasets (>100K cells), NMI/ARI clustering optimization is
    prohibitively slow. This function computes the same batch correction metrics
    and silhouette-based bio conservation metrics without Leiden clustering.

    Metrics:
      Bio: ASW_label, isolated_label_silhouette
      Batch: ASW_batch, PCR_batch, graph_conn
    """
    logger.info("  Computing fast metrics (no NMI/ARI)...")

    # Ensure X_emb exists
    if "X_emb" not in adata_integrated.obsm:
        if "X_pca" in adata_integrated.obsm:
            adata_integrated.obsm["X_emb"] = adata_integrated.obsm["X_pca"]
        else:
            raise KeyError("No 'X_emb' or 'X_pca' in obsm")

    # Ensure neighbors graph
    if "neighbors" not in adata_integrated.uns:
        logger.info("    Computing neighbors graph...")
        sc.pp.neighbors(adata_integrated, use_rep="X_emb")

    from scib.metrics import (
        silhouette, silhouette_batch, pcr_comparison, graph_connectivity,
        isolated_labels,
    )

    results = {}

    # ASW label
    asw_label = silhouette(adata_integrated, label_key=label_key, embed="X_emb", metric="euclidean")
    results["ASW_label"] = asw_label

    # ASW batch
    asw_batch = silhouette_batch(adata_integrated, batch_key=batch_key, label_key=label_key,
                                  embed="X_emb", metric="euclidean", return_all=False, verbose=False)
    results["ASW_label/batch"] = asw_batch

    # PCR
    logger.info("    PCR comparison...")
    try:
        pcr = pcr_comparison(adata_integrated, adata_integrated, embed="X_emb",
                             covariate=batch_key, verbose=False)
        results["PCR_batch"] = pcr
    except Exception:
        results["PCR_batch"] = 0.0

    # Graph connectivity
    logger.info("    Graph connectivity...")
    graph_conn = graph_connectivity(adata_integrated, label_key=label_key)
    results["graph_conn"] = graph_conn

    # Isolated labels ASW
    try:
        il_asw = isolated_labels(adata_integrated, label_key=label_key, batch_key=batch_key,
                                  embed="X_emb", cluster=False, iso_threshold=None, verbose=False)
        results["isolated_label_silhouette"] = il_asw
    except Exception:
        results["isolated_label_silhouette"] = np.nan

    results["NMI_cluster/label"] = np.nan
    results["ARI_cluster/label"] = np.nan

    return pd.Series(results)


def compute_overall_score(metrics_series: pd.Series) -> dict:
    """Compute an overall score from scIB metrics.

    Overall score = 0.4 * avg_batch_correction + 0.6 * avg_bio_conservation
    (following scIB convention from Luecken et al. 2022)
    """
    batch_metrics = [
        "ASW_label/batch",
        "PCR_batch",
        "graph_conn",
        "kBET",
        "iLISI",
    ]
    bio_metrics = [
        "NMI_cluster/label",
        "ARI_cluster/label",
        "ASW_label",
        "isolated_label_F1",
        "isolated_label_silhouette",
        "cLISI",
        "cell_cycle_conservation",
        "hvg_overlap",
    ]

    # Get available metrics
    available_batch = [m for m in batch_metrics if m in metrics_series.index and not np.isnan(metrics_series[m])]
    available_bio = [m for m in bio_metrics if m in metrics_series.index and not np.isnan(metrics_series[m])]

    batch_score = np.mean(metrics_series[available_batch].values) if available_batch else np.nan
    bio_score = np.mean(metrics_series[available_bio].values) if available_bio else np.nan
    overall = 0.4 * batch_score + 0.6 * bio_score if available_batch and available_bio else np.nan

    return {
        "overall_score": overall,
        "batch_correction_score": batch_score,
        "bio_conservation_score": bio_score,
        "n_batch_metrics": len(available_batch),
        "n_bio_metrics": len(available_bio),
    }
