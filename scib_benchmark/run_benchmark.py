#!/usr/bin/env python3
"""Main scIB integration benchmark runner.

Usage:
    python run_benchmark.py                          # run all datasets, all methods
    python run_benchmark.py --dataset stromal_smc    # single dataset
    python run_benchmark.py --dataset stromal_smc --method pca,harmony_v1
    python run_benchmark.py --dry-run                # print what would run
"""
import argparse
import logging
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

sys.path.insert(0, str(Path(__file__).parent))

from config import (
    DATASETS, METHODS, OUTPUT_ROOT, RESULTS_DIR, SUMMARY_DIR,
    RANDOM_SEED, N_CORES, PCA_N_COMPS,
)
from preprocess import load_and_preprocess
from integration_methods import INTEGRATION_METHODS
from evaluate import compute_metrics, compute_overall_score

# ── Logging setup ────────────────────────────────────────────
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    handlers=[
        logging.StreamHandler(),
        logging.FileHandler(OUTPUT_ROOT / "benchmark.log", mode="a"),
    ],
)
logger = logging.getLogger(__name__)

# Global seed
np.random.seed(RANDOM_SEED)
sc.settings.verbosity = 1


def run_benchmark_for_dataset(dataset_id: str, methods: list = None) -> dict:
    """Run all methods on a single dataset, return metrics dict."""
    if methods is None:
        methods = METHODS

    cfg = DATASETS[dataset_id]
    batch_key = cfg["batch_col"]

    logger.info(f"{'='*60}")
    logger.info(f"BENCHMARK: {dataset_id}")
    logger.info(f"{'='*60}")

    # ── Load / Preprocess ──────────────────────────────────
    if dataset_id in LARGE_DATASETS:
        from preprocess_large import load_and_preprocess_large
        adata = load_and_preprocess_large(dataset_id)
    else:
        adata = load_and_preprocess(dataset_id)
    label_key = adata.uns.get("scib_benchmark_label_col", cfg["label_col"])
    logger.info(f"  Using label column: {label_key}")
    logger.info(f"  Shape: {adata.shape}, batches: {adata.obs[batch_key].nunique()}")

    # ── Prepare unintegrated reference ─────────────────────
    # Run PCA on log-normalized data for reference
    adata_unintegrated = adata.copy()
    sc.tl.pca(adata_unintegrated, n_comps=PCA_N_COMPS, svd_solver="arpack", use_highly_variable=False)
    adata_unintegrated.obsm["X_emb"] = adata_unintegrated.obsm["X_pca"]

    # ── Run methods ────────────────────────────────────────
    all_metrics = {}
    all_scores = {}

    for method_name in methods:
        logger.info(f"\n  --- {method_name} ---")
        start_time = time.time()

        try:
            func = INTEGRATION_METHODS[method_name]

            # Determine kwargs based on method
            kwargs = {}
            if method_name in ("pca", "harmony_v1", "harmony_v2", "bbknn"):
                kwargs["n_comps"] = PCA_N_COMPS
            if method_name in ("harmony_v1", "harmony_v2"):
                kwargs["batch_key"] = batch_key
            if method_name == "bbknn":
                kwargs["batch_key"] = batch_key
            if method_name in ("scvi", "scanvi"):
                # Use pre-existing embeddings from original full-gene h5ad
                kwargs["original_path"] = cfg["path"]

            # Run integration
            adata_int = func(adata, **kwargs)

            # Compute scIB metrics
            metrics_series = compute_metrics(
                adata_unintegrated,
                adata_int,
                batch_key=batch_key,
                label_key=label_key,
                dataset_id=dataset_id,
            )

            # Compute overall scores
            scores = compute_overall_score(metrics_series)

            elapsed = time.time() - start_time
            logger.info(f"  Elapsed: {elapsed:.1f}s")
            logger.info(f"  Overall: {scores['overall_score']:.4f} | "
                        f"Batch correction: {scores['batch_correction_score']:.4f} | "
                        f"Bio conservation: {scores['bio_conservation_score']:.4f}")

            # Store
            all_metrics[method_name] = metrics_series
            all_scores[method_name] = scores

            # Save intermediate result
            result_path = RESULTS_DIR / f"{dataset_id}_{method_name}_metrics.csv"
            metrics_series.to_csv(result_path, header=True)
            logger.info(f"  Saved metrics to {result_path}")

        except Exception as e:
            elapsed = time.time() - start_time
            logger.error(f"  {method_name} FAILED after {elapsed:.1f}s: {e}", exc_info=True)
            all_metrics[method_name] = pd.Series({"error": str(e)})
            all_scores[method_name] = {
                "overall_score": np.nan,
                "batch_correction_score": np.nan,
                "bio_conservation_score": np.nan,
            }

    return all_metrics, all_scores


def build_summary_table(all_results: dict) -> pd.DataFrame:
    """Build a summary table from all results."""
    rows = []
    for dataset_id, (metrics_dict, scores_dict) in all_results.items():
        for method_name in METHODS:
            scores = scores_dict.get(method_name, {})
            row = {
                "dataset": dataset_id,
                "method": method_name,
                "overall_score": scores.get("overall_score", np.nan),
                "batch_correction_score": scores.get("batch_correction_score", np.nan),
                "bio_conservation_score": scores.get("bio_conservation_score", np.nan),
            }
            # Add individual metrics
            metrics = metrics_dict.get(method_name, pd.Series())
            if isinstance(metrics, pd.Series) and len(metrics) > 0:
                for metric_name, value in metrics.items():
                    row[metric_name] = value
            rows.append(row)

    df = pd.DataFrame(rows)
    return df


def main():
    parser = argparse.ArgumentParser(description="scIB Integration Benchmark")
    parser.add_argument("--dataset", type=str, nargs="*",
                        help="Specific dataset(s) to benchmark (comma-separated OK)")
    parser.add_argument("--method", type=str, nargs="*",
                        help="Specific method(s) to run (comma-separated OK)")
    parser.add_argument("--dry-run", action="store_true",
                        help="Print config without running")
    parser.add_argument("--skip-large", action="store_true",
                        help="Skip the epithelial dataset (very large)")
    args = parser.parse_args()

    # Determine datasets to run (support comma-separated values)
    if args.dataset:
        run_datasets = []
        for d in args.dataset:
            run_datasets.extend(d.split(","))
        run_datasets = [d.strip() for d in run_datasets if d.strip() in DATASETS]
        if not run_datasets:
            logger.error(f"No valid datasets specified. Available: {list(DATASETS.keys())}")
            sys.exit(1)
    else:
        run_datasets = list(DATASETS.keys())

    if args.skip_large:
        run_datasets = [d for d in run_datasets if d != "epithelial"]

    # Determine methods to run (support comma-separated values)
    if args.method:
        run_methods = []
        for m in args.method:
            run_methods.extend(m.split(","))
        run_methods = [m.strip() for m in run_methods if m.strip() in METHODS]
    else:
        run_methods = METHODS

    if args.dry_run:
        logger.info("DRY RUN — would benchmark:")
        for ds in run_datasets:
            cfg = DATASETS[ds]
            logger.info(f"  {ds}: {cfg['path']}")
            logger.info(f"    batch={cfg['batch_col']}, label={cfg['label_col']}")
            logger.info(f"    methods={run_methods}")
        return

    # ── Run benchmarks ────────────────────────────────────
    all_results = {}
    for dataset_id in run_datasets:
        metrics, scores = run_benchmark_for_dataset(dataset_id, run_methods)
        all_results[dataset_id] = (metrics, scores)

    # ── Build summary ─────────────────────────────────────
    summary_df = build_summary_table(all_results)
    summary_path = SUMMARY_DIR / "scib_benchmark_summary.csv"
    summary_df.to_csv(summary_path, index=False)
    logger.info(f"\nSummary saved to {summary_path}")

    # Print summary table
    logger.info("\n" + "=" * 80)
    logger.info("BENCHMARK SUMMARY")
    logger.info("=" * 80)
    score_cols = ["dataset", "method", "overall_score", "batch_correction_score", "bio_conservation_score"]
    available_cols = [c for c in score_cols if c in summary_df.columns]
    logger.info(f"\n{summary_df[available_cols].to_string(index=False)}")

    logger.info(f"\nAll results saved to {RESULTS_DIR}/")
    logger.info(f"Summary: {summary_path}")
    logger.info("Done!")


if __name__ == "__main__":
    main()
