#!/usr/bin/env python3
"""
scArches re-mapping of cleaned noCOVID query subsets.

Reads the noCOVID query subset h5ad files, removes contamination
clusters (identified from Leiden clustering), then runs scArches
Step 2 mapping onto pre-trained reference models.

Lineages: tnk, myeloid, endothelial, fibroblast, smc
(bcell and epithelial already have noCOVID merged outputs)

Usage:
    python scarches_remap_cleaned_20260607.py --lineage tnk
    python scarches_remap_cleaned_20260607.py --lineage myeloid
    ...
"""

import argparse, os, sys, json, gc
from pathlib import Path
import numpy as np, pandas as pd
import anndata as ad
import scanpy as sc
import scvi, torch

# ── config per lineage ──────────────────────────────────────────────────────

CONFIG = {
    "tnk": {
        "query_h5ad": "data/py/0523/full_nocovid_20260523/scarches_mapping_FIXED_v1_2_subsets_nocovid_20260523/t_cells.h5ad",
        "scvi_model_dir": "data/py/20260318/tcell_only_merged_pipeline_v2_3_filtered/tcell_merged_v2_3_scvi_model",
        "scanvi_model_dir": "data/py/20260318/tcell_only_merged_pipeline_v2_3_filtered/tcell_merged_v2_3_scanvi_model",
        "hvg_file": None,  # will be derived from scvi model
        "batch_key": "sample",
        "labels_key": "cell_type",
        "contamination_csv": None,  # will find from clustering output
        "remove_clusters": [],  # no contamination found in tnk
        "latent_key": "X_scANVI",
        "out_dir": "data/py/20260607/scarches_remap/tnk",
    },
    "myeloid": {
        "query_h5ad": "data/py/0523/full_nocovid_20260523/scarches_mapping_FIXED_v1_2_subsets_nocovid_20260523/myeloid_cells.h5ad",
        "scvi_model_dir": "data/py/20260308/myeloid_only_merged_pipeline_v2_1_filtered/myeloid_merged_v2_1_scvi_model",
        "scanvi_model_dir": "data/py/20260308/myeloid_only_merged_pipeline_v2_1_filtered/myeloid_merged_v2_1_scanvi_model",
        "hvg_file": None,
        "batch_key": "sample",
        "labels_key": "cell_type",
        "contamination_csv": None,
        "remove_clusters": [],
        "latent_key": "X_scANVI",
        "out_dir": "data/py/20260607/scarches_remap/myeloid",
    },
    "endothelial": {
        "query_h5ad": "data/py/0523/full_nocovid_20260523/scarches_mapping_FIXED_v1_2_subsets_nocovid_20260523/endothelial_cells.h5ad",
        "scvi_model_dir": "data/py/0407/stromal_reintegration_v1_5_branchwise/endothelial/models/scvi_endothelial_v1_5_branchwise",
        "scanvi_model_dir": "data/py/0407/stromal_reintegration_v1_5_branchwise/endothelial/models/scanvi_endothelial_v1_5_branchwise",
        "hvg_file": "data/py/0407/stromal_reintegration_v1_5_branchwise/endothelial/hvg_genes.csv",
        "batch_key": "sample",
        "labels_key": "cell_type_scarches_final",
        "contamination_csv": "data/py/20260604/endothelial_query_cleaned_20260604/py_pipeline/reports/choir/choir_clusters.csv",
        "remove_clusters": ["12", "13"],  # B-cell + T-cell contamination
        "latent_key": "X_scanvi",
        "out_dir": "data/py/20260607/scarches_remap/endothelial",
    },
    "fibroblast": {
        "query_h5ad": "data/py/0523/full_nocovid_20260523/scarches_mapping_FIXED_v1_2_subsets_nocovid_20260523/fibroblast_cells.h5ad",
        "scvi_model_dir": "data/py/0407/stromal_reintegration_v1_5_branchwise/fibroblast/models/scvi_fibroblast_v1_5_branchwise",
        "scanvi_model_dir": "data/py/0407/stromal_reintegration_v1_5_branchwise/fibroblast/models/scanvi_fibroblast_v1_5_branchwise",
        "hvg_file": "data/py/0407/stromal_reintegration_v1_5_branchwise/fibroblast/hvg_genes.csv",
        "batch_key": "sample",
        "labels_key": "cell_type_scarches_final",
        "contamination_csv": None,
        "remove_clusters": [],
        "latent_key": "X_scanvi",
        "out_dir": "data/py/20260607/scarches_remap/fibroblast",
    },
    "smc": {
        "query_h5ad": "data/py/0523/full_nocovid_20260523/scarches_mapping_FIXED_v1_2_subsets_nocovid_20260523/smc_cells.h5ad",
        "scvi_model_dir": "data/py/0407/stromal_reintegration_v1_5_branchwise/smc/models/scvi_smc_v1_5_branchwise",
        "scanvi_model_dir": "data/py/0407/stromal_reintegration_v1_5_branchwise/smc/models/scanvi_smc_v1_5_branchwise",
        "hvg_file": "data/py/0407/stromal_reintegration_v1_5_branchwise/smc/hvg_genes.csv",
        "batch_key": "sample",
        "labels_key": "cell_type_scarches_final",
        "contamination_csv": "data/py/20260604/smc_query_cleaned_20260604/py_pipeline_fine/reports/choir/choir_clusters.csv",
        "remove_clusters": ["17", "26", "27"],  # Epi + B-cell + T-cell
        "latent_key": "X_scanvi",
        "out_dir": "data/py/20260607/scarches_remap/smc",
    },
}


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--lineage", required=True, choices=list(CONFIG.keys()) + ["all"])
    p.add_argument("--dry-run", action="store_true")
    return p.parse_args()


def clean_query(adata, cfg):
    """Remove contamination clusters from query data."""
    csv_path = cfg.get("contamination_csv")
    remove_set = set(cfg.get("remove_clusters", []))

    if not csv_path or not remove_set:
        if csv_path:
            sys.stdout.write("  No remove_clusters configured, skipping contamination filter\n")
        return adata

    csv_path = Path(csv_path)
    if not csv_path.exists():
        sys.stdout.write(f"  WARNING: cluster CSV not found: {csv_path}\n")
        return adata

    cluster_df = pd.read_csv(csv_path)
    cell_col = cluster_df.columns[0]
    clust_col = cluster_df.columns[1]
    cell_to_cluster = dict(zip(cluster_df[cell_col].astype(str), cluster_df[clust_col].astype(str)))

    assigned = pd.Series(
        adata.obs_names.astype(str).map(cell_to_cluster),
        index=adata.obs_names,
    ).fillna("unknown")

    remove_mask = assigned.isin(remove_set)
    n_remove = int(remove_mask.sum())

    if n_remove > 0:
        sys.stdout.write(f"  Removing {n_remove} contamination cells\n")
        for cid in sorted(remove_set, key=int):
            sys.stdout.write(f"    cluster {cid}: {(assigned == cid).sum()} cells\n")
        return adata[~remove_mask.values].copy()
    else:
        sys.stdout.write("  No contamination cells found in query subset\n")
        return adata


def find_hvg_from_model(model_dir):
    """Find HVG file from scVI model directory."""
    model_dir = Path(model_dir)
    # Try common locations
    candidates = [
        model_dir / "var_names.csv",
        model_dir.parent / "hvg_genes.csv",
        model_dir.parent / "hvg_genes.txt",
        model_dir / "hvg_genes.csv",
    ]
    for c in candidates:
        if c.exists():
            return str(c)
    return None


def map_query(cfg, lineage_name):
    """Run scArches Step 2 mapping."""
    out_dir = Path(cfg["out_dir"])
    out_dir.mkdir(parents=True, exist_ok=True)
    mapped_path = out_dir / f"{lineage_name}_query_mapped.h5ad"

    if mapped_path.exists():
        sys.stdout.write(f"  Mapped file already exists: {mapped_path}\n")
        return str(mapped_path)

    # 1. Load query
    sys.stdout.write(f"  Loading query: {cfg['query_h5ad']}\n"); sys.stdout.flush()
    adata = ad.read_h5ad(cfg["query_h5ad"])
    sys.stdout.write(f"    {adata.n_obs} cells x {adata.n_vars} genes\n"); sys.stdout.flush()

    # 2. Clean contamination
    sys.stdout.write("  Cleaning contamination...\n"); sys.stdout.flush()
    adata = clean_query(adata, cfg)

    # 3. Find HVG file
    hvg_file = cfg.get("hvg_file") or find_hvg_from_model(cfg["scvi_model_dir"])
    if hvg_file:
        sys.stdout.write(f"  HVG file: {hvg_file}\n"); sys.stdout.flush()

    # 4. Ensure counts layer
    if "counts" not in adata.layers:
        if adata.raw is not None:
            adata.layers["counts"] = adata.raw.X.copy()
            sys.stdout.write("  Created counts layer from raw\n"); sys.stdout.flush()
        else:
            sys.stdout.write("  WARNING: no counts layer, using .X\n"); sys.stdout.flush()
            adata.layers["counts"] = adata.X.copy()

    # 5. Calculate covariates if needed
    for cov in ["pct_counts_mt", "stress_score", "S_score", "G2M_score"]:
        if cov not in adata.obs.columns:
            if cov == "pct_counts_mt":
                mt_genes = [g for g in adata.var_names if str(g).startswith("MT-")]
                if mt_genes:
                    adata.obs["pct_counts_mt"] = (
                        np.array(adata[:, mt_genes].X.sum(1)).flatten()
                        / np.array(adata.X.sum(1)).flatten() * 100
                    )
                else:
                    adata.obs["pct_counts_mt"] = 0.0

    # 6. scArches prepare + load + fine-tune
    sys.stdout.write("  Setting up scVI...\n"); sys.stdout.flush()
    scvi.model.SCVI.setup_anndata(
        adata,
        layer="counts",
        batch_key=cfg["batch_key"],
    )

    sys.stdout.write("  Preparing query anndata...\n"); sys.stdout.flush()
    scvi.model.SCVI.prepare_query_anndata(adata, cfg["scvi_model_dir"])

    sys.stdout.write("  Loading query into reference SCANVI...\n"); sys.stdout.flush()
    scanvi_model = scvi.model.SCANVI.load_query_data(
        adata,
        cfg["scanvi_model_dir"],
        freeze_classifier=True,
    )

    use_gpu = torch.cuda.is_available()
    sys.stdout.write(f"  Fine-tuning (max_epochs=50, GPU={use_gpu})...\n"); sys.stdout.flush()
    train_kwargs = dict(max_epochs=50, plan_kwargs={"weight_decay": 0.0})
    if use_gpu:
        train_kwargs["accelerator"] = "gpu"
        train_kwargs["devices"] = 1
    scanvi_model.train(**train_kwargs)

    # 7. Predict labels
    sys.stdout.write("  Predicting labels...\n"); sys.stdout.flush()
    adata.obs["scarches_pred"] = scanvi_model.predict()
    proba = scanvi_model.predict(soft=True)
    adata.obs["scarches_confidence"] = np.asarray(proba).max(axis=1)

    # 8. Extract latent
    adata.obsm[cfg["latent_key"]] = scanvi_model.get_latent_representation()

    # 9. UMAP
    sys.stdout.write("  Computing UMAP...\n"); sys.stdout.flush()
    sc.pp.neighbors(adata, use_rep=cfg["latent_key"], n_neighbors=30)
    sc.tl.umap(adata)
    adata.obsm["X_umap"] = adata.obsm["X_umap"].copy()

    # 10. Save
    sys.stdout.write(f"  Saving to {mapped_path}...\n"); sys.stdout.flush()
    adata.write_h5ad(mapped_path)

    # Save model
    model_out = out_dir / "query_scanvi_model"
    scanvi_model.save(model_out, overwrite=True)

    sys.stdout.write(f"  Done: {mapped_path}\n"); sys.stdout.flush()
    sys.stdout.write(f"    cells={adata.n_obs}, latent={cfg['latent_key']}\n"); sys.stdout.flush()
    sys.stdout.write(f"    prediction distribution:\n")
    for k, v in adata.obs["scarches_pred"].value_counts().head(10).items():
        sys.stdout.write(f"      {k}: {v}\n")
    sys.stdout.flush()

    return str(mapped_path)


def main():
    args = parse_args()
    lineages = list(CONFIG.keys()) if args.lineage == "all" else [args.lineage]

    for name in lineages:
        cfg = CONFIG[name]
        sys.stdout.write(f"\n{'='*60}\n  {name.upper()}\n{'='*60}\n")
        sys.stdout.flush()

        # Validate required files
        for key in ["query_h5ad", "scvi_model_dir", "scanvi_model_dir"]:
            if not os.path.exists(cfg[key]):
                sys.stdout.write(f"  ERROR: {key} not found: {cfg[key]}\n")
                sys.exit(1)

        if args.dry_run:
            sys.stdout.write(f"  [DRY RUN] Would map {cfg['query_h5ad']} -> {cfg['out_dir']}\n")
            continue

        result = map_query(cfg, name)
        sys.stdout.write(f"  Output: {result}\n")
        gc.collect()

    sys.stdout.write("\nAll lineages complete.\n")


if __name__ == "__main__":
    main()
