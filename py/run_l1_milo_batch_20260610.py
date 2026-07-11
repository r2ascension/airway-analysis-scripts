#!/usr/bin/env python3
"""
Batch L1 Milo runner for all 7 lineages.

Detects available embeddings, ensures cell_type_L1 column, and runs
the milopy engine for each lineage at L1 granularity.

Usage:
    conda activate scarches_stable_pertpy
    PYTHONNOUSERSITE=1 \
    LD_LIBRARY_PATH=$CONDA_PREFIX/lib:/usr/lib/R/lib:/usr/lib/x86_64-linux-gnu:/usr/lib/jvm/default-java/lib/server \
    python script/py/run_l1_milo_batch_20260610.py

Or run specific lineages:
    python script/py/run_l1_milo_batch_20260610.py --lineages SMC_Pericyte Endothelial
"""
from __future__ import annotations

import argparse
import json
import logging
import os
import re
import subprocess
import sys
import tempfile
from datetime import datetime
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

LOGGER = logging.getLogger("l1_milo_batch")

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

OUTPUT_BASE = Path("/home/h2048/data/py/20260610/milo_L1_all_lineages")
MILOPY_SCRIPT = Path("/home/h2048/script/py/tissue_subcluster_milopy_20260418_v1.py")

# Per-lineage h5ad files
LINEAGE_FILES: dict[str, str] = {
    "B_cell": "/home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/bcell_tissue_comparison_final.h5ad",
    "Endothelial": "/home/h2048/data/R/0414/stromal_endothelial_tissue_comparison_v1_1_1_rm_choir_20260414/stromal_endothelial_tissue_comparison_final.h5ad",
    "Epithelial": "/home/h2048/data/py/0417/epithelial_scanvi_v2_8_gpu_rerun/epithelial_scanvi_v2_8_gpu_SELF_for_R.h5ad",
    "Fibroblast": "/home/h2048/data/R/0414/stromal_fibroblast_tissue_comparison_v1_1_1_rm_choir_20260414/stromal_fibroblast_tissue_comparison_final.h5ad",
    "Myeloid": "/home/h2048/data/R/0416/myeloid_tissue_comparison_v1_2_3_20260416/myeloid_tissue_comparison_final.h5ad",
    "SMC_Pericyte": "/home/h2048/data/R/0414/stromal_smc_tissue_comparison_v1_1_1_neuronlike_20260414/stromal_smc_tissue_comparison_final.h5ad",
    "TNK": "/home/h2048/data/R/0414/tnk_tissue_comparison_v2_6_3_20260414_relabel_helper/tnk_tissue_comparison_final.h5ad",
}

# Existing L2/L3 milopy directories for synthesis
EXISTING_L2L3_DIRS: dict[str, list[str]] = {
    "B_cell": ["/home/h2048/data/R/0415/bcell_tissue_comparison_v2_6_6_c22drop_l3_20260415/pertpy_milo"],
    "Endothelial": ["/home/h2048/data/R/0414/stromal_endothelial_tissue_comparison_v1_1_1_rm_choir_20260414/pertpy_milo"],
    "Epithelial": [
        "/home/h2048/data/py/20260608/epithelial_milopy_rerun_20260608/pertpy_milo",
        "/home/h2048/data/R/0415/epithelial_tissue_comparison_v1_3_2_20260415_full_rerun/pertpy_milo",
    ],
    "Fibroblast": ["/home/h2048/data/R/0414/stromal_fibroblast_tissue_comparison_v1_1_1_rm_choir_20260414/pertpy_milo"],
    "Myeloid": ["/home/h2048/data/R/0416/myeloid_tissue_comparison_v1_2_3_20260416/pertpy_milo"],
    "SMC_Pericyte": ["/home/h2048/data/R/0414/stromal_smc_tissue_comparison_v1_1_1_neuronlike_20260414/pertpy_milo"],
    "TNK": [
        "/home/h2048/data/py/20260608/tnk_milopy_rerun_20260608/pertpy_milo",
        "/home/h2048/data/R/0414/tnk_tissue_comparison_v2_6_3_20260414_relabel_helper/pertpy_milo",
    ],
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


def detect_embedding(h5ad_path: Path) -> str | None:
    """Auto-detect the best embedding to use for Milo."""
    candidates = [
        "X_scanvi",
        "X_scanvi_corrected",
        "X_scANVI_L3",
        "X_scANVI_L2",
        "X_scanvi_refined",
        "X_scanvi_fine",
        "X_scanvi_major",
        "X_scANVI",
        "X_scvi",
        "X_harmony",
        "X_pca",
    ]
    try:
        a = ad.read_h5ad(h5ad_path, backed='r')
        obsm_keys = set(a.obsm.keys())
        a.file.close()
        for key in candidates:
            if key in obsm_keys:
                return key
        return None
    except Exception as e:
        LOGGER.error("Failed to detect embedding: %s", e)
        return None


def detect_umap(h5ad_path: Path, embedding_key: str) -> str | None:
    """Auto-detect the matching UMAP embedding."""
    # Map from latent to likely UMAP keys
    candidates = [
        f"X_umap_{embedding_key.replace('X_', '')}",
        "X_umap_scanvi",
        "X_umap_scanvi_corrected",
        "X_umap_scvi",
        "X_umap",
    ]
    try:
        a = ad.read_h5ad(h5ad_path, backed='r')
        obsm_keys = set(a.obsm.keys())
        a.file.close()
        for key in candidates:
            if key in obsm_keys:
                return key
        return None
    except Exception:
        return None


def ensure_cell_type_L1(h5ad_path: Path, lineage_name: str) -> tuple[Path, bool]:
    """
    Ensure the h5ad has a cell_type_L1 column.
    Returns (path, is_temp).
    """
    LOGGER.info("Checking L1 column for %s", lineage_name)
    try:
        a = ad.read_h5ad(h5ad_path, backed='r')
    except Exception as e:
        LOGGER.error("Cannot read %s: %s", h5ad_path, e)
        return h5ad_path, False

    has_valid_l1 = False
    if 'cell_type_L1' in a.obs.columns:
        try:
            vals = a.obs['cell_type_L1']
            n_unique = vals.nunique() if hasattr(vals, 'nunique') else len(set(vals.dropna()))
            if n_unique >= 1:
                has_valid_l1 = True
                LOGGER.info("  cell_type_L1: %d unique values (using as-is)", n_unique)
        except Exception:
            pass
    a.file.close()

    if has_valid_l1:
        return h5ad_path, False

    # Add cell_type_L1 column
    LOGGER.info("  Adding cell_type_L1 = '%s'", lineage_name)
    a = ad.read_h5ad(h5ad_path)
    a.obs['cell_type_L1'] = lineage_name
    a.obs['cell_type_L1'] = a.obs['cell_type_L1'].astype(str)

    fd, tmp_path = tempfile.mkstemp(suffix='.h5ad', prefix=f'{slugify(lineage_name)}_L1_')
    os.close(fd)
    tmp_path = Path(tmp_path)
    a.write_h5ad(tmp_path)
    LOGGER.info("  Wrote temp h5ad: %s (%.1f MB)", tmp_path, tmp_path.stat().st_size / 1e6)
    return tmp_path, True


def run_milopy(
    input_h5ad: Path,
    output_dir: Path,
    lineage_name: str,
    embedding_key: str,
    umap_key: str | None = None,
) -> int:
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
        "--latent-key-candidate", embedding_key,
        "--min-cells-per-celltype", "50",
        "--min-cells-per-sample", "10",
        "--min-samples-per-tissue", "3",
        "--n-neighbors", "30",
        "--nhood-prop", "0.1",
        "--alpha", "0.10",
        "--random-seed", "42",
    ]

    if umap_key:
        cmd += ["--umap-key-candidate", umap_key]

    LOGGER.info("  Embedding: %s, UMAP: %s", embedding_key, umap_key or "auto-detect")
    LOGGER.info("  Command: %s", " ".join(str(x) for x in cmd))

    env = os.environ.copy()
    env.setdefault("PYTHONNOUSERSITE", "1")

    result = subprocess.run(cmd, env=env)
    return result.returncode


def collect_l1_results(lineage_name: str, output_dir: Path) -> pd.DataFrame:
    """Collect Milo L1 results from output directory."""
    results_file = output_dir / "L1" / "all_milo_results.csv"
    if not results_file.exists():
        # Check if L1 results are in root (single-level run)
        alt_file = output_dir / "all_milo_results.csv"
        if alt_file.exists():
            results_file = alt_file
        else:
            LOGGER.warning("No L1 results found in %s", output_dir)
            return pd.DataFrame()

    df = pd.read_csv(results_file)
    df['lineage'] = lineage_name
    df['level'] = 'L1'
    return df


def collect_existing_l2l3(lineage_name: str) -> pd.DataFrame:
    """Collect existing L2/L3 Milo results for a lineage."""
    frames = []
    search_dirs = EXISTING_L2L3_DIRS.get(lineage_name, [])

    for base_dir_str in search_dirs:
        base_dir = Path(base_dir_str)
        if not base_dir.exists():
            continue
        for level in ['L2', 'L3']:
            level_dir = base_dir / level
            results_file = level_dir / 'all_milo_results.csv'
            if results_file.exists():
                df = pd.read_csv(results_file)
                df['lineage'] = lineage_name
                df['level'] = level
                frames.append(df)
                LOGGER.info("  Loaded %s %s: %d rows", lineage_name, level, df.shape[0])

    if frames:
        return pd.concat(frames, ignore_index=True)
    return pd.DataFrame()


def synthesize(combined: pd.DataFrame, syn_dir: Path) -> None:
    """Generate synthesis tables."""
    syn_dir.mkdir(parents=True, exist_ok=True)

    # Write combined results
    combined.to_csv(syn_dir / "L1_L2_L3_all_contrasts.tsv", sep='\t', index=False)
    LOGGER.info("Wrote %d rows to L1_L2_L3_all_contrasts.tsv", combined.shape[0])

    # Per-lineage, per-level summary
    if combined.empty:
        return

    summary_rows = []
    for (lineage, level), grp in combined.groupby(['lineage', 'level'], sort=False):
        n_celltypes = grp['cell_type'].nunique() if 'cell_type' in grp.columns else 0
        n_contrasts = grp.shape[0]
        n_sig_sfdr = int(grp['significant_spatialfdr'].sum()) if 'significant_spatialfdr' in grp.columns else 0
        n_sig_bh = int(grp['significant_bh_global'].sum()) if 'significant_bh_global' in grp.columns else 0
        tissues = set()
        if 'tissue_case' in grp.columns:
            tissues.update(grp['tissue_case'].dropna().unique())
        if 'tissue_control' in grp.columns:
            tissues.update(grp['tissue_control'].dropna().unique())

        summary_rows.append({
            'lineage': lineage,
            'level': level,
            'n_cell_types': n_celltypes,
            'n_contrasts': n_contrasts,
            'n_sig_spatialfdr': n_sig_sfdr,
            'n_sig_bh_global': n_sig_bh,
            'frac_sig': round(n_sig_sfdr / n_contrasts, 3) if n_contrasts > 0 else 0,
            'tissues': ','.join(sorted(tissues)),
        })

    summary = pd.DataFrame(summary_rows).sort_values(['lineage', 'level'])
    summary.to_csv(syn_dir / "L1_L2_L3_summary.tsv", sep='\t', index=False)
    LOGGER.info("Summary:\n%s", summary.to_string())
    print("\n" + summary.to_string())


def main():
    parser = argparse.ArgumentParser(description="Batch L1 Milo for all/specific lineages")
    parser.add_argument("--lineages", nargs="*", default=None,
                        help="Specific lineages to run (default: all)")
    parser.add_argument("--skip-existing", action="store_true",
                        help="Skip lineages with existing L1 output")
    parser.add_argument("--synthesize-only", action="store_true",
                        help="Only synthesize existing results, no new runs")
    args = parser.parse_args()

    setup_logging()
    OUTPUT_BASE.mkdir(parents=True, exist_ok=True)

    # Determine which lineages to process
    lineages_to_run = args.lineages if args.lineages else list(LINEAGE_FILES.keys())
    lineages_to_run = [l for l in lineages_to_run if l in LINEAGE_FILES]

    LOGGER.info("=" * 70)
    LOGGER.info("L1 Milo — Batch Run — %d lineages", len(lineages_to_run))
    LOGGER.info("Output: %s", OUTPUT_BASE)
    LOGGER.info("=" * 70)

    all_l1_results: dict[str, pd.DataFrame] = {}
    temp_files: list[Path] = []

    for lineage_name in lineages_to_run:
        h5ad_path = Path(LINEAGE_FILES[lineage_name])
        if not h5ad_path.exists():
            LOGGER.error("MISSING h5ad for %s: %s", lineage_name, h5ad_path)
            continue

        lineage_output_dir = OUTPUT_BASE / slugify(lineage_name)

        # Skip if L1 results already exist
        if args.skip_existing or args.synthesize_only:
            l1_df = collect_l1_results(lineage_name, lineage_output_dir)
            if not l1_df.empty:
                LOGGER.info("SKIP %s: L1 results already exist (%d rows)", lineage_name, l1_df.shape[0])
                all_l1_results[lineage_name] = l1_df
                continue

        LOGGER.info("-" * 60)
        LOGGER.info("LINEAGE: %s (%s)", lineage_name, h5ad_path)

        if args.synthesize_only:
            continue

        # Detect embedding
        embedding_key = detect_embedding(h5ad_path)
        if not embedding_key:
            LOGGER.error("  No suitable embedding found for %s", lineage_name)
            continue
        umap_key = detect_umap(h5ad_path, embedding_key)
        LOGGER.info("  Embedding: %s, UMAP: %s", embedding_key, umap_key or "auto-detect")

        # Ensure cell_type_L1
        try:
            prepared_path, is_temp = ensure_cell_type_L1(h5ad_path, lineage_name)
            if is_temp:
                temp_files.append(prepared_path)
        except Exception as e:
            LOGGER.exception("Failed to prepare %s: %s", lineage_name, e)
            continue

        # Run milopy
        try:
            ret = run_milopy(prepared_path, lineage_output_dir, lineage_name, embedding_key, umap_key)
            if ret != 0:
                LOGGER.error("  Milopy FAILED (exit %d)", ret)
        except Exception as e:
            LOGGER.exception("  Milopy CRASHED: %s", e)
            continue

        # Collect results
        l1_df = collect_l1_results(lineage_name, lineage_output_dir)
        all_l1_results[lineage_name] = l1_df
        LOGGER.info("  Collected %d L1 result rows", l1_df.shape[0])

    # Synthesis
    LOGGER.info("=" * 70)
    LOGGER.info("Synthesizing L1+L2+L3 across all lineages...")
    LOGGER.info("=" * 70)

    all_frames: list[pd.DataFrame] = []
    for lineage_name in lineages_to_run:
        l1_df = all_l1_results.get(lineage_name, pd.DataFrame())
        if not l1_df.empty:
            all_frames.append(l1_df)
        l2l3_df = collect_existing_l2l3(lineage_name)
        if not l2l3_df.empty:
            all_frames.append(l2l3_df)

    if all_frames:
        combined = pd.concat(all_frames, ignore_index=True)
        # Global BH
        from statsmodels.stats.multitest import multipletests
        valid = combined['PValue'].notna() if 'PValue' in combined.columns else pd.Series(dtype=bool)
        combined['PValue_BH_global'] = np.nan
        if valid.any():
            combined.loc[valid, 'PValue_BH_global'] = multipletests(
                combined.loc[valid, 'PValue'], method='fdr_bh'
            )[1]
        combined['significant_bh_global'] = combined['PValue_BH_global'].lt(0.10)

        syn_dir = OUTPUT_BASE / "synthesis"
        synthesize(combined, syn_dir)
    else:
        LOGGER.warning("No results to synthesize")

    # Cleanup
    for tf in temp_files:
        try:
            tf.unlink()
        except Exception:
            pass

    LOGGER.info("Done.")


if __name__ == "__main__":
    main()
