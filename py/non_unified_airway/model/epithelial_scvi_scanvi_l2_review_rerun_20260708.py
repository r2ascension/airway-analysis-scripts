#!/usr/bin/env python3
"""Rerun epithelial scVI/scANVI with 2026-07-08 reviewed L2 supervision."""

from __future__ import annotations

import os
from pathlib import Path

from nonstromal_l2_review_rerun_common_20260708 import (
    assert_match_audit_clean,
    load_resolved_input,
    render_review_qc,
)


LINEAGE = "epithelial"
BASE_SCRIPT = Path("/home/h2048/script/py/epithelial_scvi_scanvi_20260417_v2_8_gpu_for_r.py")
OUTPUT_DIR = Path("/home/h2048/data/py/0708/epithelial_scvi_scanvi_l2_review_rerun_20260708")
FINAL_H5AD = OUTPUT_DIR / "epithelial_scanvi_l2_review_rerun_20260708_SELF_for_R.h5ad"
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


def build_wrapped_source() -> str:
    source = BASE_SCRIPT.read_text(encoding="utf-8")
    source = source.replace(
        'UNLABELED_CATEGORY = "Unknown"\nMIN_CELLS_PER_BATCH = 30\n',
        (
            'UNLABELED_CATEGORY = "Unknown"\n'
            f"REVIEWED_L3_COL = '{REVIEWED_L3_COL}'\n"
            f"REVIEWED_L3_HAT_COL = '{REVIEWED_L3_HAT_COL}'\n"
            f"REVIEWED_L2_COL = '{REVIEWED_L2_COL}'\n"
            f"PRE_L3_COL = '{PRE_L3_COL}'\n"
            f"PRE_L2_COL = '{PRE_L2_COL}'\n"
            f"OVERRIDE_CLUSTER_COL = '{OVERRIDE_CLUSTER_COL}'\n"
            f"OVERRIDE_FLAG_COL = '{OVERRIDE_FLAG_COL}'\n"
            f"REVIEW_SOURCE_COL = '{REVIEW_SOURCE_COL}'\n"
            f"OVERRIDE_TABLE = Path(r'{OVERRIDE_TABLE}')\n"
            "MIN_CELLS_PER_BATCH = 30\n"
        ),
        1,
    )
    source = source.replace(
        '    "Ionocyte_Brush": "Rare_Specialized",\n}\n',
        (
            '    "Ionocyte_Brush": "Rare_Specialized",\n'
            '    "Ionocyte": "Rare_Specialized",\n}\n'
            'MANDATORY_MARKERS = [\n'
            '    "EPCAM", "KRT5", "KRT14", "KRT15", "KRT17",\n'
            '    "SCGB1A1", "SCGB3A1", "SCGB3A2", "MUC1", "MUC5AC", "MUC5B",\n'
            '    "FOXJ1", "PIFO", "CETN2", "CDC20B", "CCNO", "MCIDAS", "DEUP1",\n'
            '    "FOXI1", "CFTR", "ATP6V1B1", "ATP6V0D2", "BSND",\n'
            '    "POU2F3", "TRPM5", "AVIL", "ASCL2", "GFI1B", "GNAT3",\n'
            '    "CHGA", "CHGB", "CALCA", "ASCL1", "INSM1", "SCG5",\n'
            '    "BPIFA1", "BPIFB1", "LYZ", "LTF", "AZGP1", "KRT19",\n'
            '    "SFTPA1", "SFTPA2", "SFTPB", "SFTPC",\n'
            ']\n'
        ),
        1,
    )
    old_label_block = """adata.obs["scanvi_labels_fine"] = adata.obs["cell_type_L3_curated"].astype("category")\nif UNLABELED_CATEGORY not in adata.obs["scanvi_labels_fine"].cat.categories:\n    adata.obs["scanvi_labels_fine"] = adata.obs["scanvi_labels_fine"].cat.add_categories([UNLABELED_CATEGORY])\n\nunknown_mask = build_unknown_mask(adata, stress_threshold)\nadata.obs.loc[unknown_mask, "scanvi_labels_fine"] = UNLABELED_CATEGORY\nlog(\n    "Unknown labels after purity/QC gate = "\n    f"{int((adata.obs['scanvi_labels_fine'] == UNLABELED_CATEGORY).sum()):,} / {adata.n_obs:,}"\n)\n"""
    new_label_block = f"""adata.obs["scanvi_labels_fine"] = adata.obs["cell_type_L3_curated"].astype("category")\nif UNLABELED_CATEGORY not in adata.obs["scanvi_labels_fine"].cat.categories:\n    adata.obs["scanvi_labels_fine"] = adata.obs["scanvi_labels_fine"].cat.add_categories([UNLABELED_CATEGORY])\n\nunknown_mask = build_unknown_mask(adata, stress_threshold)\nadata.obs.loc[unknown_mask, "scanvi_labels_fine"] = UNLABELED_CATEGORY\nlog(\n    "Unknown labels after purity/QC gate = "\n    f"{{int((adata.obs['scanvi_labels_fine'] == UNLABELED_CATEGORY).sum()):,}} / {{adata.n_obs:,}}"\n)\nadata.obs[PRE_L3_COL] = adata.obs["cell_type_L3_curated"].astype(str)\nadata.obs[PRE_L2_COL] = pd.Series(adata.obs["cell_type_L3_curated"].astype(str), index=adata.obs_names).map(L3_TO_L2_REMAP).fillna(UNLABELED_CATEGORY)\nadata.obs[REVIEWED_L3_COL] = adata.obs[PRE_L3_COL].astype(str)\nadata.obs[REVIEWED_L3_HAT_COL] = adata.obs[PRE_L3_COL].astype(str)\nadata.obs[REVIEWED_L2_COL] = adata.obs[PRE_L2_COL].astype(str)\nadata.obs[OVERRIDE_CLUSTER_COL] = ""\nadata.obs[OVERRIDE_FLAG_COL] = "no_override"\nadata.obs[REVIEW_SOURCE_COL] = ""\noverride_df = pd.read_csv(OVERRIDE_TABLE, sep='\\t')\noverride_df = override_df[override_df['lineage'] == '{LINEAGE}'].copy()\noverride_df['cell_id'] = override_df['cell_id'].astype(str)\noverride_df = override_df.set_index('cell_id')\nobs_ids = pd.Index(adata.obs_names.astype(str))\nmatched = obs_ids.intersection(override_df.index)\nif len(matched) == 0:\n    raise RuntimeError('Epithelial override table has zero overlap with training input')\nadata.obs.loc[matched, REVIEWED_L3_COL] = override_df.loc[matched, 'reviewed_l3_hard_20260708'].astype(str).values\nadata.obs.loc[matched, REVIEWED_L3_HAT_COL] = override_df.loc[matched, 'reviewed_l3_hat_20260708'].astype(str).values\nadata.obs.loc[matched, REVIEWED_L2_COL] = override_df.loc[matched, 'reviewed_l2_20260708'].astype(str).values\nadata.obs.loc[matched, OVERRIDE_CLUSTER_COL] = override_df.loc[matched, 'review_override_cluster_20260708'].astype(str).values\nadata.obs.loc[matched, OVERRIDE_FLAG_COL] = 'override_20260708'\nadata.obs.loc[matched, REVIEW_SOURCE_COL] = override_df.loc[matched, 'review_decision_source_20260708'].astype(str).values\nadata.obs.loc[unknown_mask, REVIEWED_L2_COL] = UNLABELED_CATEGORY\nfor col in [PRE_L3_COL, PRE_L2_COL, REVIEWED_L3_COL, REVIEWED_L3_HAT_COL, REVIEWED_L2_COL, OVERRIDE_CLUSTER_COL, OVERRIDE_FLAG_COL, REVIEW_SOURCE_COL]:\n    adata.obs[col] = pd.Categorical(adata.obs[col].astype(str))\n"""
    if old_label_block not in source:
        raise RuntimeError("Could not find epithelial label block")
    source = source.replace(old_label_block, new_label_block, 1)
    old_hvg_block = """hvg_method = select_hvgs(adata)\nlog(f"HVG method = {hvg_method}; selected = {int(adata.var['highly_variable'].sum())}")\n\nadata.raw = ad.AnnData(X=adata.layers["log1p"], obs=adata.obs.copy(), var=adata.var.copy())\nadata = adata[:, adata.var["highly_variable"]].copy()\n"""
    new_hvg_block = """hvg_method = select_hvgs(adata)\nadata.var["highly_variable"] = adata.var["highly_variable"].astype(bool)\nmandatory_markers_present = [g for g in MANDATORY_MARKERS if g in adata.var_names]\nforced_new = sorted(set(mandatory_markers_present) - set(adata.var_names[adata.var["highly_variable"]]))\nif mandatory_markers_present:\n    adata.var.loc[mandatory_markers_present, "highly_variable"] = True\nlog(\n    f"HVG method = {hvg_method}; selected = {int(adata.var['highly_variable'].sum())}; "\n    f"forced_markers_present = {len(mandatory_markers_present)}; forced_markers_new = {len(forced_new)}"\n)\n\nadata.raw = ad.AnnData(X=adata.layers["log1p"], obs=adata.obs.copy(), var=adata.var.copy())\nadata = adata[:, adata.var["highly_variable"]].copy()\n"""
    if old_hvg_block not in source:
        raise RuntimeError("Could not find epithelial HVG block")
    source = source.replace(old_hvg_block, new_hvg_block, 1)
    source = source.replace('    labels_key="scanvi_labels_fine",\n', f'    labels_key="{REVIEWED_L2_COL}",\n', 1)
    old_pred_block = """pred = scanvi_model.predict()\nsoft = scanvi_model.predict(soft=True)\nconf = soft.values.max(axis=1) if isinstance(soft, pd.DataFrame) else np.asarray(soft).max(axis=1)\n\nadata.obs["cell_type_scanvi_pred"] = pd.Categorical(pred)\nadata.obs["scanvi_fine_pred"] = pd.Categorical(pred)\nadata.obs["scanvi_fine_conf"] = conf\nadata.obs["cell_type_scanvi_conf"] = conf\nadata.obs["cell_type_L3"] = pd.Categorical(pred)\nadata.obs["cell_type_L2"] = pd.Categorical(pd.Series(pred, index=adata.obs_names).map(L3_TO_L2_REMAP))\nadata.obs["scanvi_major_pred"] = adata.obs["cell_type_L2"].astype(str)\n\nmissing_l2 = adata.obs["cell_type_L2"].isna()\nif missing_l2.any():\n    bad = sorted(pd.unique(adata.obs.loc[missing_l2, "cell_type_scanvi_pred"].astype(str)))\n    raise ValueError(f"Unmapped predicted L3 labels for L2 remap: {bad}")\n"""
    new_pred_block = """pred = scanvi_model.predict()\nsoft = scanvi_model.predict(soft=True)\nconf = soft.values.max(axis=1) if isinstance(soft, pd.DataFrame) else np.asarray(soft).max(axis=1)\n\nadata.obs["cell_type_scanvi_pred"] = pd.Categorical(pred)\nadata.obs["scanvi_fine_pred"] = pd.Categorical(pred)\nadata.obs["scanvi_fine_conf"] = conf\nadata.obs["cell_type_scanvi_conf"] = conf\nadata.obs["cell_type_L3"] = pd.Categorical(adata.obs[REVIEWED_L3_COL].astype(str))\nadata.obs["cell_type_L2"] = pd.Categorical(pd.Series(pred, index=adata.obs_names).astype(str))\nadata.obs["scanvi_major_pred"] = adata.obs["cell_type_L2"].astype(str)\n"""
    if old_pred_block not in source:
        raise RuntimeError("Could not find epithelial prediction block")
    source = source.replace(old_pred_block, new_pred_block, 1)
    source = source.replace(
        'summary_df["cell_type_L2"] = summary_df["cell_type_scanvi_pred"].map(L3_TO_L2_REMAP)\n',
        'summary_df["cell_type_L2"] = summary_df["cell_type_scanvi_pred"].astype(str)\n',
        1,
    )
    source = source.replace(
        '    accelerator=TRAIN_ACCELERATOR,\n    devices=TRAIN_DEVICES,\n',
        '    use_gpu=(TRAIN_ACCELERATOR == "gpu"),\n',
        1,
    )
    source = source.replace(
        '    accelerator=TRAIN_ACCELERATOR,\n    devices=TRAIN_DEVICES,\n',
        '    use_gpu=(TRAIN_ACCELERATOR == "gpu"),\n',
        1,
    )
    source = source.replace('    n_latent=64,\n', '    n_latent=150,\n', 1)
    return source


def main() -> None:
    assert_match_audit_clean(LINEAGE)
    input_h5ad = load_resolved_input(LINEAGE)
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    os.environ["EPI_SCANVI_INPUT_H5AD"] = str(input_h5ad)
    os.environ["EPI_SCANVI_OUTPUT_DIR"] = str(OUTPUT_DIR)
    os.environ["EPI_SCANVI_FINAL_H5AD"] = str(FINAL_H5AD)
    source = build_wrapped_source()
    exec_globals = {"__name__": "__main__", "__file__": str(BASE_SCRIPT)}
    exec(compile(source, str(BASE_SCRIPT), "exec"), exec_globals)
    render_review_qc(
        lineage=LINEAGE,
        final_h5ad=FINAL_H5AD,
        output_dir=OUTPUT_DIR,
        scanvi_latent_key="X_scanvi",
        reviewed_l2_col=REVIEWED_L2_COL,
        reviewed_l3_col=REVIEWED_L3_COL,
        pred_l2_col="cell_type_scanvi_pred",
        pred_prob_col="cell_type_scanvi_conf",
        override_flag_col=OVERRIDE_FLAG_COL,
        pre_l2_col=PRE_L2_COL,
        pre_l3_col=PRE_L3_COL,
        base_script_path=str(BASE_SCRIPT),
        base_input_h5ad=str(input_h5ad),
        base_output_reference="/home/h2048/data/py/0508/epithelial_scanvi_rm_leiden14_17_20260508",
    )


if __name__ == "__main__":
    main()
