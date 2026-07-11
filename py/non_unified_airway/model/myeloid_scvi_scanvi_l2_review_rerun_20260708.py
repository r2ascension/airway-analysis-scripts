#!/usr/bin/env python3
"""Rerun myeloid scVI/scANVI with 2026-07-08 reviewed L2 supervision."""

from __future__ import annotations

import os
import re
from pathlib import Path

from nonstromal_l2_review_rerun_common_20260708 import (
    assert_match_audit_clean,
    load_resolved_input,
    render_review_qc,
)


LINEAGE = "myeloid"
BASE_SCRIPT = Path("/home/h2048/script/py/myeloid_scvi_scanvi_v2_4_20260322.py")
OUTPUT_DIR = Path("/home/h2048/data/py/0708/myeloid_scvi_scanvi_l2_review_rerun_20260708")
FINAL_H5AD = OUTPUT_DIR / "adata_myeloid_refined_FINAL.h5ad"
OVERRIDE_TABLE = Path(
    "/home/h2048/docs/experiments/EXP-20260708-airway-nonstromal-l2-rerun-after-review/tables/"
    "review_override_cells_20260708.tsv"
)

REVIEWED_L3_COL = "cell_type_L3_reviewed_20260708"
REVIEWED_L3_HAT_COL = "cell_type_L3_reviewed_hat_20260708"
REVIEWED_L2_COL = "cell_type_L2_reviewed_20260708"
PRE_L3_COL = "pre_review_l3_20260708"
PRE_L2_COL = "pre_review_l2_20260708"
OVERRIDE_CLUSTER_COL = "review_override_cluster_20260708"
OVERRIDE_FLAG_COL = "review_override_flag_20260708"
REVIEW_SOURCE_COL = "review_decision_source_20260708"


def build_wrapped_source(input_h5ad: Path) -> str:
    source = BASE_SCRIPT.read_text(encoding="utf-8")
    source = source.replace(
        'INPUT_H5AD = "/home/h2048/data/py/0128/myeloid_analysis_unified/results/subcluster_unified_v2_20260128/adata_myeloid_subclustered_FINAL_v2_20260128.h5ad"',
        f'INPUT_H5AD = "{input_h5ad}"',
        1,
    )
    source = source.replace(
        'OUTPUT_DIR = Path("/home/h2048/data/py/0322/myeloid_validation_optimized")',
        f'OUTPUT_DIR = Path("{OUTPUT_DIR}")',
        1,
    )
    source = source.replace(
        "CELLTYPE_L3_REFINED_COL = 'cell_type_L3_refined'\nBATCH_KEY = 'sample'\n",
        (
            "CELLTYPE_L3_REFINED_COL = 'cell_type_L3_refined'\n"
            f"REVIEWED_L3_COL = '{REVIEWED_L3_COL}'\n"
            f"REVIEWED_L3_HAT_COL = '{REVIEWED_L3_HAT_COL}'\n"
            f"REVIEWED_L2_COL = '{REVIEWED_L2_COL}'\n"
            f"PRE_L3_COL = '{PRE_L3_COL}'\n"
            f"PRE_L2_COL = '{PRE_L2_COL}'\n"
            f"OVERRIDE_CLUSTER_COL = '{OVERRIDE_CLUSTER_COL}'\n"
            f"OVERRIDE_FLAG_COL = '{OVERRIDE_FLAG_COL}'\n"
            f"REVIEW_SOURCE_COL = '{REVIEW_SOURCE_COL}'\n"
            f"OVERRIDE_TABLE = Path(r'{OVERRIDE_TABLE}')\n"
            "BATCH_KEY = 'sample'\n"
        ),
        1,
    )

    old_refine_block = """adata.obs[CELLTYPE_L3_REFINED_COL] = adata.obs[CELLTYPE_L3_COL].map(CELLTYPE_REANNOTATION).fillna(adata.obs[CELLTYPE_L3_COL])\n\n# ========================================================================\n# P0-4 FIX (v2.4): .map().fillna() strips categorical dtype.\n# Restore it immediately so downstream .cat.categories works.\n# ========================================================================\nadata.obs[CELLTYPE_L3_REFINED_COL] = pd.Categorical(adata.obs[CELLTYPE_L3_REFINED_COL])\n\nprint(f\"Labels: {adata.obs[CELLTYPE_L3_COL].nunique()} -> {adata.obs[CELLTYPE_L3_REFINED_COL].nunique()}\")\nprint(\"Refined annotation applied\")\n"""
    new_refine_block = f"""adata.obs[CELLTYPE_L3_REFINED_COL] = adata.obs[CELLTYPE_L3_COL].map(CELLTYPE_REANNOTATION).fillna(adata.obs[CELLTYPE_L3_COL])\nadata.obs[CELLTYPE_L3_REFINED_COL] = pd.Categorical(adata.obs[CELLTYPE_L3_REFINED_COL])\nadata.obs[PRE_L3_COL] = adata.obs[CELLTYPE_L3_REFINED_COL].astype(str)\nadata.obs[PRE_L2_COL] = adata.obs[CELLTYPE_L2_COL].astype(str)\nadata.obs[REVIEWED_L3_COL] = adata.obs[PRE_L3_COL].astype(str)\nadata.obs[REVIEWED_L3_HAT_COL] = adata.obs[PRE_L3_COL].astype(str)\nadata.obs[REVIEWED_L2_COL] = adata.obs[PRE_L2_COL].astype(str)\nadata.obs[OVERRIDE_CLUSTER_COL] = \"\"\nadata.obs[OVERRIDE_FLAG_COL] = \"no_override\"\nadata.obs[REVIEW_SOURCE_COL] = \"\"\noverride_df = pd.read_csv(OVERRIDE_TABLE, sep='\\t')\noverride_df = override_df[override_df['lineage'] == '{LINEAGE}'].copy()\noverride_df['cell_id'] = override_df['cell_id'].astype(str)\nif override_df.empty:\n    raise RuntimeError('No myeloid overrides found')\noverride_df = override_df.set_index('cell_id')\nobs_ids = pd.Index(adata.obs_names.astype(str))\nmatched = obs_ids.intersection(override_df.index)\nif len(matched) == 0:\n    raise RuntimeError('Myeloid override table has zero overlap with training input')\nadata.obs.loc[matched, REVIEWED_L3_COL] = override_df.loc[matched, 'reviewed_l3_hard_20260708'].astype(str).values\nadata.obs.loc[matched, REVIEWED_L3_HAT_COL] = override_df.loc[matched, 'reviewed_l3_hat_20260708'].astype(str).values\nadata.obs.loc[matched, REVIEWED_L2_COL] = override_df.loc[matched, 'reviewed_l2_20260708'].astype(str).values\nadata.obs.loc[matched, OVERRIDE_CLUSTER_COL] = override_df.loc[matched, 'review_override_cluster_20260708'].astype(str).values\nadata.obs.loc[matched, OVERRIDE_FLAG_COL] = 'override_20260708'\nadata.obs.loc[matched, REVIEW_SOURCE_COL] = override_df.loc[matched, 'review_decision_source_20260708'].astype(str).values\nfor col in [CELLTYPE_L3_REFINED_COL, PRE_L3_COL, PRE_L2_COL, REVIEWED_L3_COL, REVIEWED_L3_HAT_COL, REVIEWED_L2_COL, OVERRIDE_CLUSTER_COL, OVERRIDE_FLAG_COL, REVIEW_SOURCE_COL]:\n    adata.obs[col] = pd.Categorical(adata.obs[col].astype(str))\nprint(f\"Labels: {{adata.obs[CELLTYPE_L3_COL].nunique()}} -> {{adata.obs[CELLTYPE_L3_REFINED_COL].nunique()}}\")\nprint(f\"Reviewed overrides applied: {{len(matched)}}\")\nprint(\"Refined annotation applied\")\n"""
    if old_refine_block not in source:
        raise RuntimeError("Could not find myeloid refined annotation block to replace")
    source = source.replace(old_refine_block, new_refine_block, 1)

    old_label_block = """adata_scvi.obs[CELLTYPE_L3_REFINED_COL] = adata_scvi.obs[CELLTYPE_L3_REFINED_COL].astype(\"category\")\n\nif \"Unknown\" not in adata_scvi.obs[CELLTYPE_L3_REFINED_COL].cat.categories:\n    adata_scvi.obs[CELLTYPE_L3_REFINED_COL] = \\\n        adata_scvi.obs[CELLTYPE_L3_REFINED_COL].cat.add_categories([\"Unknown\"])\n    print(\"  Added 'Unknown' to categories\")\nelse:\n    print(\"  'Unknown' already in categories\")\n\nprint(f\"  Total: {len(adata_scvi.obs[CELLTYPE_L3_REFINED_COL].cat.categories)} categories\")\n"""
    new_label_block = """adata_scvi.obs[REVIEWED_L2_COL] = adata_scvi.obs[REVIEWED_L2_COL].astype(\"category\")\n\nif \"Unknown\" not in adata_scvi.obs[REVIEWED_L2_COL].cat.categories:\n    adata_scvi.obs[REVIEWED_L2_COL] = \\\n        adata_scvi.obs[REVIEWED_L2_COL].cat.add_categories([\"Unknown\"])\n    print(\"  Added 'Unknown' to reviewed L2 categories\")\nelse:\n    print(\"  'Unknown' already in reviewed L2 categories\")\n\nprint(f\"  Total reviewed L2 categories: {len(adata_scvi.obs[REVIEWED_L2_COL].cat.categories)}\")\n"""
    if old_label_block not in source:
        raise RuntimeError("Could not find myeloid scANVI label prep block")
    source = source.replace(old_label_block, new_label_block, 1)
    source = source.replace(
        '    vae, adata=adata_scvi, labels_key=CELLTYPE_L3_REFINED_COL, unlabeled_category="Unknown"\n',
        '    vae, adata=adata_scvi, labels_key=REVIEWED_L2_COL, unlabeled_category="Unknown"\n',
        1,
    )
    source = source.replace(
        "    label_order = list(adata_scvi.obs[CELLTYPE_L3_REFINED_COL].cat.categories)\n",
        "    label_order = list(adata_scvi.obs[REVIEWED_L2_COL].cat.categories)\n",
        1,
    )
    return source


def main() -> None:
    assert_match_audit_clean(LINEAGE)
    input_h5ad = load_resolved_input(LINEAGE)
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    os.environ.setdefault("JAX_PLATFORMS", "cpu")
    os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    source = build_wrapped_source(input_h5ad)
    exec_globals = {"__name__": "__main__", "__file__": str(BASE_SCRIPT)}
    exec(compile(source, str(BASE_SCRIPT), "exec"), exec_globals)
    render_review_qc(
        lineage=LINEAGE,
        final_h5ad=FINAL_H5AD,
        output_dir=OUTPUT_DIR,
        scanvi_latent_key="X_scanvi",
        reviewed_l2_col=REVIEWED_L2_COL,
        reviewed_l3_col=REVIEWED_L3_COL,
        pred_l2_col="scanvi_predictions",
        pred_prob_col="scanvi_confidence",
        override_flag_col=OVERRIDE_FLAG_COL,
        pre_l2_col=PRE_L2_COL,
        pre_l3_col=PRE_L3_COL,
        base_script_path=str(BASE_SCRIPT),
        base_input_h5ad=str(input_h5ad),
        base_output_reference="/home/h2048/data/py/0416/myeloid_validation_optimized_cpu_rerun",
    )


if __name__ == "__main__":
    main()
