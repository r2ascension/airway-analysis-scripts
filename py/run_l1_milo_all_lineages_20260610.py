#!/usr/bin/env python3
"""
Run L1 Milo DA for all 7 lineages in batch mode.

For each lineage h5ad, Milo is run using `cell_type_L1` as the annotation column.
Since each lineage file contains only one L1 cell type (the lineage itself),
this effectively tests tissue-level transcriptomic differences across ALL cells
of that lineage — complementary to the L2/L3 sub-celltype Milo runs.

Invocation:
    conda activate scarches_stable_pertpy
    PYTHONNOUSERSITE=1 \
        LD_LIBRARY_PATH=$CONDA_PREFIX/lib:/usr/lib/R/lib:/usr/lib/x86_64-linux-gnu:/usr/lib/jvm/default-java/lib/server \
        python script/py/run_l1_milo_all_lineages_20260610.py
"""

from __future__ import annotations

import json
import logging
import os
import re
import subprocess
import sys
import tempfile
from datetime import datetime
from pathlib import Path
from typing import Optional

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc

LOGGER = logging.getLogger("l1_milo_batch")

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

OUTPUT_BASE = Path("/home/h2048/data/py/20260610/milo_L1_all_lineages")
MILOPY_SCRIPT = Path("/home/h2048/script/py/tissue_subcluster_milopy_20260418_v1.py")

# Per-lineage h5ad files (verified working from existing L2/L3 milopy runs)
LINEAGE_FILES: dict[str, str] = {
    "B_cell": "/home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/bcell_tissue_comparison_final.h5ad",
    "Endothelial": "/home/h2048/data/R/0414/stromal_endothelial_tissue_comparison_v1_1_1_rm_choir_20260414/stromal_endothelial_tissue_comparison_final.h5ad",
    "Epithelial": "/home/h2048/data/py/0417/epithelial_scanvi_v2_8_gpu_rerun/epithelial_scanvi_v2_8_gpu_SELF_for_R.h5ad",
    "Fibroblast": "/home/h2048/data/R/0414/stromal_fibroblast_tissue_comparison_v1_1_1_rm_choir_20260414/stromal_fibroblast_tissue_comparison_final.h5ad",
    "Myeloid": "/home/h2048/data/R/0416/myeloid_tissue_comparison_v1_2_3_20260416/myeloid_tissue_comparison_final.h5ad",
    "SMC_Pericyte": "/home/h2048/data/R/0414/stromal_smc_tissue_comparison_v1_1_1_neuronlike_20260414/stromal_smc_tissue_comparison_final.h5ad",
    "TNK": "/home/h2048/data/R/0414/tnk_tissue_comparison_v2_6_3_20260414_relabel_helper/tnk_tissue_comparison_final.h5ad",
}

# Existing L2/L3 milopy output directories (for synthesis)
EXISTING_MILOPY_DIRS: dict[str, str] = {
    "B_cell": "/home/h2048/data/R/0415/bcell_tissue_comparison_v2_6_6_c22drop_l3_20260415/pertpy_milo",
    "Endothelial": "/home/h2048/data/R/0414/stromal_endothelial_tissue_comparison_v1_1_1_rm_choir_20260414/pertpy_milo",
    "Epithelial": "/home/h2048/data/R/0415/epithelial_tissue_comparison_v1_3_2_20260415_full_rerun/pertpy_milo",
    "Fibroblast": "/home/h2048/data/R/0414/stromal_fibroblast_tissue_comparison_v1_1_1_rm_choir_20260414/pertpy_milo",
    "Myeloid": "/home/h2048/data/R/0416/myeloid_tissue_comparison_v1_2_3_20260416/pertpy_milo",
    "SMC_Pericyte": "/home/h2048/data/R/0414/stromal_smc_tissue_comparison_v1_1_1_neuronlike_20260414/pertpy_milo",
    "TNK": "/home/h2048/data/R/0414/tnk_tissue_comparison_v2_6_3_20260414_relabel_helper/pertpy_milo",
}

# For epithelial and TNK, we have 20260608 reruns with updated data
EXISTING_RERUN_DIRS: dict[str, str] = {
    "Epithelial": "/home/h2048/data/py/20260608/epithelial_milopy_rerun_20260608/pertpy_milo",
    "TNK": "/home/h2048/data/py/20260608/tnk_milopy_rerun_20260608/pertpy_milo",
}


def setup_logging() -> None:
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s | %(levelname)s | %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )


def slugify(value: str) -> str:
    value = re.sub(r"[^0-9a-zA-Z]+", "_", str(value).strip())
    value = re.sub(r"_+", "_", value).strip("_")
    if not value:
        value = "missing"
    if value[0].isdigit():
        value = f"x_{value}"
    return value.lower()


def ensure_cell_type_L1(h5ad_path: Path, lineage_name: str) -> Path:
    """
    Ensure the h5ad has a `cell_type_L1` column.
    Returns path to a (possibly temp) h5ad with the column.
    """
    LOGGER.info("Checking %s for cell_type_L1 column", h5ad_path)
    a = ad.read_h5ad(h5ad_path, backed='r')
    has_l1 = 'cell_type_L1' in a.obs.columns
    n_obs = a.n_obs
    a.file.close()

    if has_l1:
        # Verify it's not all NaN or empty
        a = ad.read_h5ad(h5ad_path, backed='r')
        l1_vals = a.obs['cell_type_L1']
        n_unique = l1_vals.nunique() if hasattr(l1_vals, 'nunique') else len(set(l1_vals))
        a.file.close()
        if n_unique >= 1:
            LOGGER.info("  cell_type_L1 exists with %d unique values, using as-is", n_unique)
            return h5ad_path

    # Need to add cell_type_L1 column
    LOGGER.info("  Adding cell_type_L1 = '%s' to %d cells", lineage_name, n_obs)
    a = ad.read_h5ad(h5ad_path)
    a.obs['cell_type_L1'] = lineage_name
    a.obs['cell_type_L1'] = a.obs['cell_type_L1'].astype(str)

    # Write to temp location
    fd, tmp_path = tempfile.mkstemp(suffix='.h5ad', prefix=f'{slugify(lineage_name)}_L1_')
    os.close(fd)
    tmp_path = Path(tmp_path)
    a.write_h5ad(tmp_path)
    LOGGER.info("  Wrote temp h5ad: %s", tmp_path)
    return tmp_path


def run_milopy(input_h5ad: Path, output_dir: Path, lineage_name: str) -> int:
    """Run the milopy engine for L1 level."""
    output_dir.mkdir(parents=True, exist_ok=True)

    cmd = [
        sys.executable,
        str(MILOPY_SCRIPT),
        "--input-h5ad", str(input_h5ad),
        "--output-dir", str(output_dir),
        "--celltype-col", "cell_type_L1",
        "--sample-col", "sample",
        "--tissue-col", "tissue",
        "--min-cells-per-celltype", "50",  # Low threshold since L1 has one "type"
        "--min-cells-per-sample", "10",
        "--min-samples-per-tissue", "3",
        "--n-neighbors", "30",
        "--nhood-prop", "0.1",
        "--alpha", "0.10",
        "--random-seed", "42",
        "--no-plots",  # Skip plots for speed
    ]

    LOGGER.info("Running milopy for %s: %s", lineage_name, " ".join(str(x) for x in cmd))
    env = os.environ.copy()
    env.setdefault("PYTHONNOUSERSITE", "1")

    result = subprocess.run(cmd, env=env, capture_output=False)
    return result.returncode


def collect_l1_results(lineage_name: str, output_dir: Path) -> pd.DataFrame:
    """Collect Milo L1 results from output directory."""
    results_file = output_dir / "L1" / "all_milo_results.csv"
    if not results_file.exists():
        LOGGER.warning("No L1 results found at %s", results_file)
        return pd.DataFrame()

    df = pd.read_csv(results_file)
    df['lineage'] = lineage_name
    df['level'] = 'L1'
    return df


def collect_existing_l2_l3(lineage_name: str) -> pd.DataFrame:
    """Collect existing L2/L3 Milo results for a lineage."""
    frames = []

    # Check rerun dirs first, then original
    rerun_dir = EXISTING_RERUN_DIRS.get(lineage_name)
    original_dir = EXISTING_MILOPY_DIRS.get(lineage_name)

    search_dirs = []
    if rerun_dir and Path(rerun_dir).exists():
        search_dirs.append(Path(rerun_dir))
    if original_dir and Path(original_dir).exists():
        search_dirs.append(Path(original_dir))

    for base_dir in search_dirs:
        for level in ['L2', 'L3']:
            level_dir = base_dir / level
            results_file = level_dir / 'all_milo_results.csv'
            if results_file.exists():
                df = pd.read_csv(results_file)
                df['lineage'] = lineage_name
                df['level'] = level
                frames.append(df)
                LOGGER.info("  Loaded %s/%s: %d rows from %s", lineage_name, level, df.shape[0], results_file)
            else:
                # Try combined results
                alt_file = base_dir / f'all_milo_results_{level}.csv'
                if alt_file.exists():
                    df = pd.read_csv(alt_file)
                    df['lineage'] = lineage_name
                    df['level'] = level
                    frames.append(df)

    if frames:
        return pd.concat(frames, ignore_index=True)
    return pd.DataFrame()


def synthesize_all_levels(all_l1: dict[str, pd.DataFrame]) -> pd.DataFrame:
    """Combine L1+L2+L3 results into unified table."""
    all_frames = []

    for lineage_name, l1_df in all_l1.items():
        if not l1_df.empty:
            all_frames.append(l1_df)

        l2l3_df = collect_existing_l2_l3(lineage_name)
        if not l2l3_df.empty:
            all_frames.append(l2l3_df)

    if not all_frames:
        return pd.DataFrame()

    combined = pd.concat(all_frames, ignore_index=True)

    # Compute global BH correction across all levels
    if 'PValue' in combined.columns:
        from statsmodels.stats.multitest import multipletests
        valid = combined['PValue'].notna()
        combined['PValue_BH_global'] = np.nan
        if valid.any():
            combined.loc[valid, 'PValue_BH_global'] = multipletests(
                combined.loc[valid, 'PValue'], method='fdr_bh'
            )[1]
        combined['significant_bh_global'] = combined['PValue_BH_global'].lt(0.10)

    return combined


def generate_summary_table(combined: pd.DataFrame) -> pd.DataFrame:
    """Generate per-lineage, per-level summary."""
    if combined.empty:
        return pd.DataFrame()

    summary_rows = []
    for (lineage, level), grp in combined.groupby(['lineage', 'level'], sort=False):
        n_celltypes = grp['cell_type'].nunique() if 'cell_type' in grp.columns else 0
        n_contrasts = grp.shape[0]
        n_sig_sfdr = grp['significant_spatialfdr'].sum() if 'significant_spatialfdr' in grp.columns else 0
        n_sig_bh = grp['significant_bh_global'].sum() if 'significant_bh_global' in grp.columns else 0
        tissues = sorted(grp['tissue_case'].unique().tolist() + grp['tissue_control'].unique().tolist()) if 'tissue_case' in grp.columns else []

        summary_rows.append({
            'lineage': lineage,
            'level': level,
            'n_cell_types': n_celltypes,
            'n_contrasts': n_contrasts,
            'n_sig_spatialfdr': int(n_sig_sfdr),
            'n_sig_bh_global': int(n_sig_bh),
            'frac_sig_spatialfdr': round(n_sig_sfdr / n_contrasts, 3) if n_contrasts > 0 else 0,
            'tissues_tested': sorted(set(tissues)),
        })

    return pd.DataFrame(summary_rows).sort_values(['lineage', 'level'])


def main():
    setup_logging()
    OUTPUT_BASE.mkdir(parents=True, exist_ok=True)

    LOGGER.info("=" * 70)
    LOGGER.info("L1 Milo — All 7 Lineages — Batch Run")
    LOGGER.info("=" * 70)

    all_l1_results: dict[str, pd.DataFrame] = {}
    temp_files: list[Path] = []

    for lineage_name, h5ad_path_str in LINEAGE_FILES.items():
        h5ad_path = Path(h5ad_path_str)
        if not h5ad_path.exists():
            LOGGER.error("MISSING h5ad for %s: %s", lineage_name, h5ad_path)
            continue

        LOGGER.info("-" * 60)
        LOGGER.info("LINEAGE: %s", lineage_name)

        # Step 1: Ensure cell_type_L1 column
        try:
            prepared_path = ensure_cell_type_L1(h5ad_path, lineage_name)
            if prepared_path != h5ad_path:
                temp_files.append(prepared_path)
        except Exception as e:
            LOGGER.exception("Failed to prepare %s: %s", lineage_name, e)
            continue

        # Step 2: Run milopy
        lineage_output_dir = OUTPUT_BASE / slugify(lineage_name)
        try:
            ret = run_milopy(prepared_path, lineage_output_dir, lineage_name)
            if ret != 0:
                LOGGER.error("Milopy failed for %s (exit code %d)", lineage_name, ret)
        except Exception as e:
            LOGGER.exception("Milopy crashed for %s: %s", lineage_name, e)
            continue

        # Step 3: Collect L1 results
        l1_df = collect_l1_results(lineage_name, lineage_output_dir)
        all_l1_results[lineage_name] = l1_df
        LOGGER.info("Collected %d L1 result rows for %s", l1_df.shape[0], lineage_name)

    # Step 4: Synthesize L1+L2+L3
    LOGGER.info("=" * 70)
    LOGGER.info("Synthesizing L1+L2+L3 across all lineages...")
    LOGGER.info("=" * 70)

    combined = synthesize_all_levels(all_l1_results)

    if not combined.empty:
        syn_dir = OUTPUT_BASE / "synthesis"
        syn_dir.mkdir(parents=True, exist_ok=True)

        combined.to_csv(syn_dir / "L1_L2_L3_all_contrasts.tsv", sep='\t', index=False)
        LOGGER.info("Wrote %d rows to L1_L2_L3_all_contrasts.tsv", combined.shape[0])

        summary = generate_summary_table(combined)
        summary.to_csv(syn_dir / "L1_L2_L3_summary.tsv", sep='\t', index=False)
        LOGGER.info("Summary:\n%s", summary.to_string())
    else:
        LOGGER.warning("No combined results generated")

    # Cleanup temp files
    for tf in temp_files:
        try:
            tf.unlink()
            LOGGER.info("Cleaned up temp file: %s", tf)
        except Exception:
            pass

    LOGGER.info("Done. Output base: %s", OUTPUT_BASE)


if __name__ == "__main__":
    main()
