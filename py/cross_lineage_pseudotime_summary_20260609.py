#!/usr/bin/env python3
"""
Cross-Lineage Pseudotime Summary Aggregator (2026-06-09)

Reads all cross_method_summary.tsv files across lineages/tissues and
generates a master summary table with quality metrics.
"""
import logging
import os
import sys
import glob
from pathlib import Path
import pandas as pd
import numpy as np

logger = logging.getLogger(__name__)
OUTPUT_BASE = "/home/h2048/data/R/0609/cross_lineage_pseudotime_20260609"

def collect_all_summaries(base_dir: str) -> pd.DataFrame:
    """Collect all cross_method_summary.tsv files."""
    pattern = os.path.join(base_dir, "*", "*", "cross_method_summary.tsv")
    files = sorted(glob.glob(pattern))

    if not files:
        logger.warning("No cross_method_summary.tsv files found under %s", base_dir)
        return pd.DataFrame()

    rows = []
    for f in files:
        try:
            df = pd.read_csv(f, sep="\t")
            parts = Path(f).parts
            # lineage/tissue/cross_method_summary.tsv
            lineage = parts[-3]
            tissue = parts[-2]
            df["lineage"] = lineage
            df["tissue"] = tissue
            rows.append(df)
        except Exception as e:
            logger.warning("Failed to read %s: %s", f, e)

    if not rows:
        return pd.DataFrame()
    return pd.concat(rows, ignore_index=True)

def collect_all_run_logs(base_dir: str) -> pd.DataFrame:
    """Collect per-lineage pipeline run logs."""
    pattern = os.path.join(base_dir, "*", "pipeline_run_log_*.tsv")
    files = sorted(glob.glob(pattern))

    rows = []
    for f in files:
        try:
            df = pd.read_csv(f, sep="\t")
            rows.append(df)
        except Exception as e:
            logger.warning("Failed to read %s: %s", f, e)

    if not rows:
        return pd.DataFrame()
    return pd.concat(rows, ignore_index=True)

def collect_tissue_cell_counts(base_dir: str) -> pd.DataFrame:
    """Collect cell counts from pipeline run logs."""
    logs = collect_all_run_logs(base_dir)
    if logs.empty:
        return pd.DataFrame()
    cell_counts = logs[["lineage", "tissue", "n_cells"]].dropna()
    return cell_counts

def main():
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
    base_dir = sys.argv[1] if len(sys.argv) > 1 else OUTPUT_BASE
    logger.info("Cross-Lineage Pseudotime Summary Aggregator")
    logger.info("Base directory: %s", base_dir)
    logger.info("=" * 60)

    # 1. Collect cross-method summaries
    summaries = collect_all_summaries(base_dir)
    if summaries.empty:
        logger.warning("No summaries found. Has the pipeline been run?")
        return

    # 2. Build master summary
    master = summaries.groupby(["lineage", "tissue", "method"]).agg(
        n_total_cells=("n_total_cells", "first"),
        n_l3_clusters=("n_l3_clusters", "first"),
        status=("status", "first"),
        cluster_median_rank_cor=("cluster_median_rank_cor_vs_slingshot", "first"),
    ).reset_index()

    # Pivot methods to columns
    master_pivot = master.pivot_table(
        index=["lineage", "tissue"],
        columns="method",
        values=["status", "cluster_median_rank_cor"],
        aggfunc="first"
    ).reset_index()

    # Flatten column names
    master_pivot.columns = ["_".join(c).strip("_") for c in master_pivot.columns.values]

    # Add cell counts
    cell_counts = collect_tissue_cell_counts(base_dir)
    if not cell_counts.empty:
        master_pivot = master_pivot.merge(cell_counts, on=["lineage", "tissue"], how="left")

    # 3. Quality flags
    if "cluster_median_rank_cor_Monocle3" in master_pivot.columns:
        def _get_concordance_flag(x):
            """Classify Monocle3 vs Slingshot concordance from rank correlation."""
            if pd.notna(x) and x >= 0.7:
                return "HIGH"
            elif pd.notna(x) and x >= 0.4:
                return "MODERATE"
            elif pd.notna(x):
                return "LOW"
            else:
                return "NA"
        master_pivot["concordance_flag"] = master_pivot["cluster_median_rank_cor_Monocle3"].apply(_get_concordance_flag)

    # Count methods that succeeded
    method_cols = [c for c in master_pivot.columns if c.startswith("status_")]
    if method_cols:
        master_pivot["n_methods_ok"] = master_pivot[method_cols].apply(
            lambda row: sum(row.astype(str).isin(["ok", "reused"])), axis=1
        )

    # 4. Sort
    sort_cols = ["lineage", "tissue"]
    master_pivot = master_pivot.sort_values(sort_cols, na_position="last")

    # 5. Write outputs
    output_path = os.path.join(base_dir, "cross_lineage_master_summary.tsv")
    master_pivot.to_csv(output_path, sep="\t", index=False, na_rep="NA")
    logger.info("\nMaster summary written: %s", output_path)
    logger.info("  Rows: %d", len(master_pivot))
    logger.info("  Columns: %d", len(master_pivot.columns))

    # 6. Print summary statistics
    logger.info("\n%s", "=" * 60)
    logger.info("SUMMARY STATISTICS")
    logger.info("=" * 60)

    # Per-lineage summary
    for lineage in sorted(master_pivot["lineage"].unique()):
        lin_df = master_pivot[master_pivot["lineage"] == lineage]
        n_tissues = len(lin_df)
        slingshot_col = [c for c in lin_df.columns if "status_Slingshot" in c]
        m3_col = [c for c in lin_df.columns if "status_Monocle3" in c]
        n_sling = sum(lin_df[slingshot_col[0]].astype(str).isin(["ok", "reused"])) if slingshot_col else 0
        n_m3 = sum(lin_df[m3_col[0]].astype(str).isin(["ok", "reused"])) if m3_col else 0
        logger.info("  %-15s: %2d tissues, Slingshot=%d, Monocle3=%d", lineage, n_tissues, n_sling, n_m3)

    # Global stats
    total_tissues = len(master_pivot)
    all_sling = sum(master_pivot[c].astype(str).isin(["ok", "reused"]).sum()
                    for c in master_pivot.columns if "status_Slingshot" in c)
    all_m3 = sum(master_pivot[c].astype(str).isin(["ok", "reused"]).sum()
                  for c in master_pivot.columns if "status_Monocle3" in c)
    logger.info("\n  Total combinations: %d", total_tissues)
    logger.info("  Slingshot success: %d", all_sling)
    logger.info("  Monocle3 success:  %d", all_m3)

    # Concordance summary
    cor_col = [c for c in master_pivot.columns if "cluster_median_rank_cor_Monocle3" in c]
    if cor_col:
        cors = master_pivot[cor_col[0]].dropna()
        if len(cors) > 0:
            logger.info("\n  Monocle3 vs Slingshot concordance:")
            logger.info("    N valid:     %d", len(cors))
            logger.info("    Mean rho:    %.3f", cors.mean())
            logger.info("    Median rho:  %.3f", cors.median())
            logger.info("    >= 0.7:      %d", sum(cors >= 0.7))
            logger.info("    >= 0.4:      %d", sum(cors >= 0.4))

    # 7. Write problem report
    problems = master_pivot[
        master_pivot.filter(like="status_").astype(str).apply(
            lambda row: all(v not in ["ok", "reused"] for v in row), axis=1
        )
    ]
    if len(problems) > 0:
        prob_path = os.path.join(base_dir, "cross_lineage_problem_report.tsv")
        problems.to_csv(prob_path, sep="\t", index=False, na_rep="NA")
        logger.info("\n  Problem report: %s (%d combinations with no successful methods)", prob_path, len(problems))

    logger.info("\nDone.")
    return master_pivot

if __name__ == "__main__":
    main()
