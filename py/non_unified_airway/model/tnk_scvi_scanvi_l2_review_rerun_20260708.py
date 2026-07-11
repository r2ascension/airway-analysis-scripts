#!/usr/bin/env python3
"""Rerun TNK scVI/scANVI with reviewed L2 supervision on the filtered 0508 object."""

from __future__ import annotations

import json
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scvi
import torch
from scipy import sparse

from nonstromal_l2_review_rerun_common_20260708 import (
    assert_match_audit_clean,
    ensure_output_dirs,
    load_lineage_override_table,
    load_resolved_input,
    render_review_qc,
)


LINEAGE = "tnk"
OUTPUT_DIR = Path("/home/h2048/data/py/0708/tnk_scvi_scanvi_l2_review_rerun_20260708")
FINAL_H5AD = OUTPUT_DIR / "adata_tnk_scanvi_l2_review_rerun_20260708.h5ad"
SCVI_MODEL_DIR = OUTPUT_DIR / "tnk_scvi_l2_review_model"
SCANVI_MODEL_DIR = OUTPUT_DIR / "tnk_scanvi_l2_review_model"
RUN_SUMMARY = OUTPUT_DIR / "run_summary.json"

REVIEWED_L3_COL = "cell_type_L3_reviewed_20260708"
REVIEWED_L3_HAT_COL = "cell_type_L3_reviewed_hat_20260708"
REVIEWED_L2_COL = "cell_type_L2_reviewed_20260708"
PRE_L3_COL = "pre_review_l3_20260708"
PRE_L2_COL = "pre_review_l2_20260708"
OVERRIDE_CLUSTER_COL = "review_override_cluster_20260708"
OVERRIDE_FLAG_COL = "review_override_flag_20260708"
REVIEW_SOURCE_COL = "review_decision_source_20260708"

BATCH_KEY = "sample"
CANDIDATE_CAT_COVARIATES = ["tissue", "disease_status", "sex"]
N_LATENT = 75
N_HIDDEN = 128
N_LAYERS = 2
DROPOUT = 0.1
SCVI_EPOCHS = 400
SCANVI_EPOCHS = 200
BATCH_SIZE = 256
UNLABELED_CATEGORY = "Unknown"
SEED = 42


def main() -> None:
    assert_match_audit_clean(LINEAGE)
    dirs = ensure_output_dirs(OUTPUT_DIR)
    input_h5ad = load_resolved_input(LINEAGE)
    override_df = load_lineage_override_table(LINEAGE).set_index("cell_id")

    np.random.seed(SEED)
    scvi.settings.seed = SEED
    adata = sc.read_h5ad(input_h5ad)
    adata.obs[PRE_L3_COL] = adata.obs["scanvi_label_refined"].astype(str)
    adata.obs[PRE_L2_COL] = adata.obs["cell_type_L2"].astype(str)
    adata.obs[REVIEWED_L3_COL] = adata.obs[PRE_L3_COL].astype(str)
    adata.obs[REVIEWED_L3_HAT_COL] = adata.obs[PRE_L3_COL].astype(str)
    adata.obs[REVIEWED_L2_COL] = adata.obs[PRE_L2_COL].astype(str)
    adata.obs[OVERRIDE_CLUSTER_COL] = ""
    adata.obs[OVERRIDE_FLAG_COL] = "no_override"
    adata.obs[REVIEW_SOURCE_COL] = ""

    obs_ids = pd.Index(adata.obs_names.astype(str))
    matched = obs_ids.intersection(override_df.index.astype(str))
    if len(matched) == 0:
        raise RuntimeError("TNK override table has zero overlap with training input")
    adata.obs.loc[matched, REVIEWED_L3_COL] = override_df.loc[matched, "reviewed_l3_hard_20260708"].astype(str).values
    adata.obs.loc[matched, REVIEWED_L3_HAT_COL] = override_df.loc[matched, "reviewed_l3_hat_20260708"].astype(str).values
    adata.obs.loc[matched, REVIEWED_L2_COL] = override_df.loc[matched, "reviewed_l2_20260708"].astype(str).values
    adata.obs.loc[matched, OVERRIDE_CLUSTER_COL] = override_df.loc[matched, "review_override_cluster_20260708"].astype(str).values
    adata.obs.loc[matched, OVERRIDE_FLAG_COL] = "override_20260708"
    adata.obs.loc[matched, REVIEW_SOURCE_COL] = override_df.loc[matched, "review_decision_source_20260708"].astype(str).values

    adata.layers["counts"] = sparse.csr_matrix(adata.layers["counts"], dtype=np.float32)
    if "log1p" in adata.layers:
        adata.layers["log1p"] = sparse.csr_matrix(adata.layers["log1p"], dtype=np.float32)
    adata.X = sparse.csr_matrix(adata.X, dtype=np.float32)

    adata.obs[REVIEWED_L2_COL] = pd.Categorical(adata.obs[REVIEWED_L2_COL].astype(str))
    if UNLABELED_CATEGORY not in adata.obs[REVIEWED_L2_COL].cat.categories:
        adata.obs[REVIEWED_L2_COL] = adata.obs[REVIEWED_L2_COL].cat.add_categories([UNLABELED_CATEGORY])

    cat_covariates = [col for col in CANDIDATE_CAT_COVARIATES if col in adata.obs.columns]
    scvi.model.SCVI.setup_anndata(
        adata,
        layer="counts",
        batch_key=BATCH_KEY,
        categorical_covariate_keys=cat_covariates or None,
        continuous_covariate_keys=None,
    )
    accelerator = "gpu" if torch.cuda.is_available() else "cpu"
    use_gpu = torch.cuda.is_available()

    vae = scvi.model.SCVI(
        adata,
        n_latent=N_LATENT,
        n_hidden=N_HIDDEN,
        n_layers=N_LAYERS,
        dropout_rate=DROPOUT,
        gene_likelihood="nb",
        encode_covariates=True,
        deeply_inject_covariates=False,
        use_layer_norm="both",
        use_batch_norm="none",
    )
    vae.train(
        max_epochs=SCVI_EPOCHS,
        batch_size=BATCH_SIZE,
        train_size=0.9,
        early_stopping=True,
        early_stopping_patience=30,
        plan_kwargs={"lr": 1e-3},
        use_gpu=use_gpu,
    )
    adata.obsm["X_scvi"] = vae.get_latent_representation()
    vae.save(str(SCVI_MODEL_DIR), overwrite=True)

    lvae = scvi.model.SCANVI.from_scvi_model(
        vae,
        unlabeled_category=UNLABELED_CATEGORY,
        labels_key=REVIEWED_L2_COL,
    )
    lvae.train(
        max_epochs=SCANVI_EPOCHS,
        batch_size=BATCH_SIZE,
        train_size=0.9,
        early_stopping=True,
        early_stopping_patience=20,
        n_samples_per_label=max(1, int(adata.obs[REVIEWED_L2_COL].astype(str).value_counts().min())),
        use_gpu=use_gpu,
    )
    adata.obsm["X_scanvi_refined"] = lvae.get_latent_representation()
    adata.obsm["X_scanvi"] = np.asarray(adata.obsm["X_scanvi_refined"]).copy()
    adata.obs["scanvi_pred_refined"] = pd.Categorical(lvae.predict().astype(str))
    prob = lvae.predict(soft=True)
    adata.obs["scanvi_pred_prob_refined"] = prob.max(axis=1).values.astype(np.float32)
    lvae.save(str(SCANVI_MODEL_DIR), overwrite=True)

    adata.write_h5ad(FINAL_H5AD, compression="gzip")
    with open(RUN_SUMMARY, "w", encoding="utf-8") as handle:
        json.dump(
            {
                "lineage": LINEAGE,
                "input_h5ad": str(input_h5ad),
                "final_h5ad": str(FINAL_H5AD),
                "train_accelerator": accelerator,
                "train_devices": 1,
                "n_obs": int(adata.n_obs),
                "n_vars": int(adata.n_vars),
                "n_override_cells": int(len(matched)),
            },
            handle,
            indent=2,
            ensure_ascii=False,
        )

    render_review_qc(
        lineage=LINEAGE,
        final_h5ad=FINAL_H5AD,
        output_dir=OUTPUT_DIR,
        scanvi_latent_key="X_scanvi_refined",
        reviewed_l2_col=REVIEWED_L2_COL,
        reviewed_l3_col=REVIEWED_L3_COL,
        pred_l2_col="scanvi_pred_refined",
        pred_prob_col="scanvi_pred_prob_refined",
        override_flag_col=OVERRIDE_FLAG_COL,
        pre_l2_col=PRE_L2_COL,
        pre_l3_col=PRE_L3_COL,
        base_script_path="/home/h2048/script/py/tnk_scvi_scanvi_refined_rerun_rm_choir23_28_31_41_ofa41_66_20260508.py",
        base_input_h5ad=str(input_h5ad),
        base_output_reference="/home/h2048/data/py/0508/tnk_scvi_scanvi_refined_rerun_rm_choir23_28_31_41_ofa41_66_20260508",
    )


if __name__ == "__main__":
    main()
