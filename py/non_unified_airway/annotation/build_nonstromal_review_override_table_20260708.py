#!/usr/bin/env python3
"""Build cell-level non-stromal review override tables for 2026-07-08 reruns."""

from __future__ import annotations

import json
from pathlib import Path

import anndata as ad
import pandas as pd


EXP_ROOT = Path(
    "/home/h2048/docs/experiments/EXP-20260708-airway-nonstromal-l2-rerun-after-review"
)
TABLE_DIR = EXP_ROOT / "tables"
TABLE_DIR.mkdir(parents=True, exist_ok=True)

HARD_CANONICAL_CELLS = Path(
    "/home/h2048/docs/experiments/EXP-20260707-airway-fig2-5-full-panel-review/runtime/"
    "non_stromal_review_findallmarker_20260708/review_cells_hard_canonical_labels_20260708.tsv"
)
HARD_CANONICAL_CLUSTERS = Path(
    "/home/h2048/docs/experiments/EXP-20260707-airway-fig2-5-full-panel-review/runtime/"
    "non_stromal_review_findallmarker_20260708/review_cluster_hard_canonical_calls_20260708.tsv"
)

SOURCE_OBJECTS = {
    "myeloid": {
        "path": Path("/home/h2048/data/py/0416/adata_myeloid_L3refined_tissueaware_patched_v1.h5ad"),
        "old_l3_col": "cell_type_L3_refined",
        "old_l2_col": "cell_type_L2",
    },
    "tnk": {
        "path": Path(
            "/home/h2048/data/py/0508/tnk_scvi_scanvi_refined_rerun_rm_choir23_28_31_41_ofa41_66_20260508/"
            "adata_tnk_scanvi_refined_rerun_rm_choir23_28_31_41_ofa41_66_20260508.h5ad"
        ),
        "old_l3_col": "scanvi_label_refined",
        "old_l2_col": "cell_type_L2",
    },
    "epithelial": {
        "path": Path(
            "/home/h2048/data/py/0508/epithelial_scanvi_rm_leiden14_17_20260508/"
            "epithelial_scanvi_rm_leiden14_17_SELF_for_R.h5ad"
        ),
        "old_l3_col": "cell_type_L3_curated",
        "old_l2_col": "cell_type_L2",
    },
}

TRAINING_INPUTS = {
    "myeloid": {
        "requested_path": Path(
            "/home/h2048/data/py/0128/myeloid_analysis_unified/results/subcluster_unified_v2_20260128/"
            "adata_myeloid_subclustered_FINAL_v2_20260128.h5ad"
        ),
        "fallback_paths": [],
    },
    "tnk": {
        "requested_path": Path(
            "/home/h2048/data/py/0414/tnk_scanvi_relabel_rerun_20260414/"
            "adata_tnk_scanvi_refined_relabel_rerun_20260414.h5ad"
        ),
        "fallback_paths": [
            Path(
                "/home/h2048/data/py/0508/tnk_scvi_scanvi_refined_rerun_rm_choir23_28_31_41_ofa41_66_20260508/"
                "adata_tnk_scanvi_refined_rerun_rm_choir23_28_31_41_ofa41_66_20260508.h5ad"
            ),
        ],
    },
    "epithelial": {
        "requested_path": Path(
            "/home/h2048/data/py/0508/epithelial_input_rm_leiden14_17_20260508/"
            "epithelial_with_subclusters_rm_leiden14_17_20260508.h5ad"
        ),
        "fallback_paths": [],
    },
}

REVIEW_SPECS = {
    ("myeloid", "13"): {
        "reviewed_label_l3": "Neutrophils",
        "reviewed_label_l3_hat": "Classical monocytes_Neutrophilic",
        "reviewed_label_l2": "Neutrophils",
        "decision_source": "hard_canonical_calls_20260708",
    },
    ("myeloid", "14"): {
        "reviewed_label_l3": "Typical Classical monocytes",
        "reviewed_label_l3_hat": "Classical monocytes_Inflammatory",
        "reviewed_label_l2": "Classical monocytes",
        "decision_source": "hard_canonical_calls_20260708",
    },
    ("myeloid", "3"): {
        "reviewed_label_l3": "Inflammatory Classical monocytes",
        "reviewed_label_l3_hat": "Classical monocytes_Inflammatory_neutrophil_bridge",
        "reviewed_label_l2": "Classical monocytes",
        "decision_source": "hard_canonical_calls_20260708",
    },
    ("myeloid", "11"): {
        "reviewed_label_l3": "Inflammatory Interstitial macrophages",
        "reviewed_label_l3_hat": "Macrophages_Inflammatory_monocytic",
        "reviewed_label_l2": "Macrophages",
        "decision_source": "hard_canonical_calls_20260708",
    },
    ("tnk", "0"): {
        "reviewed_label_l3": "gdT",
        "reviewed_label_l3_hat": "NK Cytotoxic_cycling",
        "reviewed_label_l2": "gdT",
        "decision_source": "hard_canonical_calls_20260708",
    },
    ("tnk", "1"): {
        "reviewed_label_l3": "CD8 Trm",
        "reviewed_label_l3_hat": "CD8 TRM",
        "reviewed_label_l2": "CD8 T cells",
        "decision_source": "hard_canonical_calls_20260708",
    },
    ("tnk", "6"): {
        "reviewed_label_l3": "gdT",
        "reviewed_label_l3_hat": "CD8 TEMRA_gdT",
        "reviewed_label_l2": "gdT",
        "decision_source": "hard_canonical_calls_20260708",
    },
    ("tnk", "12"): {
        "reviewed_label_l3": "CD8 Temra",
        "reviewed_label_l3_hat": "CD8 TEMRA_stress_response",
        "reviewed_label_l2": "CD8 T cells",
        "decision_source": "hard_canonical_calls_20260708",
    },
    ("epithelial", "15"): {
        "reviewed_label_l3": "Ionocyte",
        "reviewed_label_l3_hat": "Ionocyte_Neurosecretory",
        "reviewed_label_l2": "Rare_Specialized",
        "decision_source": "hard_canonical_calls_20260708",
    },
    ("epithelial", "13"): {
        "reviewed_label_l3": "SMG_Serous",
        "reviewed_label_l3_hat": "SMG_Serous_Contaminated",
        "reviewed_label_l2": "SMG",
        "decision_source": "hard_canonical_calls_20260708",
    },
    ("epithelial", "17"): {
        "reviewed_label_l3": "Ciliogenesis_Deuterosomal",
        "reviewed_label_l3_hat": "Ciliogenesis_Deuterosomal",
        "reviewed_label_l2": "Ciliated_Lineage",
        "decision_source": "hard_canonical_calls_20260708",
    },
}


def resolve_training_input(lineage: str) -> tuple[Path, str]:
    cfg = TRAINING_INPUTS[lineage]
    requested = cfg["requested_path"]
    if requested.exists():
        return requested, "requested_path_exists"
    for path in cfg["fallback_paths"]:
        if path.exists():
            return path, f"fallback_from_missing_requested:{requested}"
    raise FileNotFoundError(f"No usable training input for {lineage}: {requested}")


def load_obs_subset(source_cfg: dict, cell_ids: list[str]) -> pd.DataFrame:
    adata = ad.read_h5ad(source_cfg["path"], backed="r")
    available = pd.Index(adata.obs_names.astype(str))
    matched = available.intersection(pd.Index(cell_ids))
    obs = adata.obs.loc[matched, [source_cfg["old_l3_col"], source_cfg["old_l2_col"], "tissue"]].copy()
    obs.index = obs.index.astype(str)
    obs = obs.rename(
        columns={
            source_cfg["old_l3_col"]: "old_label_l3",
            source_cfg["old_l2_col"]: "old_label_l2",
        }
    )
    return obs


def main() -> None:
    cells_df = pd.read_csv(HARD_CANONICAL_CELLS, sep="\t")
    cluster_df = pd.read_csv(HARD_CANONICAL_CLUSTERS, sep="\t")
    cells_df["cell_id"] = cells_df["cell_id"].astype(str)
    cells_df["lineage"] = cells_df["lineage"].astype(str)
    cells_df["codex_leiden_r1.0"] = cells_df["codex_leiden_r1.0"].astype(str)
    cluster_df["lineage"] = cluster_df["lineage"].astype(str)
    cluster_df["cluster"] = cluster_df["cluster"].astype(str)

    spec_rows = []
    for (lineage, cluster), payload in REVIEW_SPECS.items():
        spec_rows.append(
            {
                "lineage": lineage,
                "review_cluster": str(cluster),
                **payload,
            }
        )
    spec_df = pd.DataFrame(spec_rows)
    cluster_crosswalk = (
        cluster_df.rename(columns={"cluster": "review_cluster", "final_canonical_label": "hard_canonical_label_l3"})
        .merge(spec_df, on=["lineage", "review_cluster"], how="inner")
        .sort_values(["lineage", "review_cluster"])
        .reset_index(drop=True)
    )
    cluster_crosswalk.to_csv(TABLE_DIR / "review_override_cluster_crosswalk_20260708.tsv", sep="\t", index=False)

    source_parts = []
    for lineage, sub_df in cells_df.groupby("lineage", sort=False):
        obs = load_obs_subset(SOURCE_OBJECTS[lineage], sub_df["cell_id"].tolist())
        merged = sub_df.rename(columns={"codex_leiden_r1.0": "review_cluster"}).set_index("cell_id").join(obs, how="left")
        merged["lineage"] = lineage
        source_parts.append(merged.reset_index())
    merged_df = pd.concat(source_parts, ignore_index=True)
    merged_df = merged_df.merge(spec_df, on=["lineage", "review_cluster"], how="left")
    merged_df["override_applied"] = True
    merged_df["reviewed_l2_20260708"] = merged_df["reviewed_label_l2"]
    merged_df["reviewed_l3_hard_20260708"] = merged_df["reviewed_label_l3"]
    merged_df["reviewed_l3_hat_20260708"] = merged_df["reviewed_label_l3_hat"]
    merged_df["pre_review_l3_20260708"] = merged_df["old_label_l3"]
    merged_df["pre_review_l2_20260708"] = merged_df["old_label_l2"]
    merged_df["review_override_cluster_20260708"] = merged_df["review_cluster"]
    merged_df["review_override_flag_20260708"] = "override_20260708"
    merged_df["review_decision_source_20260708"] = merged_df["decision_source"]
    merged_df = merged_df.rename(columns={"basis_zh": "review_basis_zh_20260708"})
    merged_df = merged_df[
        [
            "cell_id",
            "lineage",
            "review_cluster",
            "pre_review_l3_20260708",
            "pre_review_l2_20260708",
            "reviewed_l3_hard_20260708",
            "reviewed_l3_hat_20260708",
            "reviewed_l2_20260708",
            "override_applied",
            "review_override_cluster_20260708",
            "review_override_flag_20260708",
            "review_decision_source_20260708",
            "review_basis_zh_20260708",
            "top_markers",
            "tissue",
        ]
    ].sort_values(["lineage", "review_cluster", "cell_id"])
    merged_df.to_csv(TABLE_DIR / "review_override_cells_20260708.tsv", sep="\t", index=False)

    resolved_rows = []
    audit_rows = []
    missing_parts = []
    for lineage, sub_df in merged_df.groupby("lineage", sort=False):
        requested = TRAINING_INPUTS[lineage]["requested_path"]
        used_path, resolution = resolve_training_input(lineage)
        resolved_rows.append(
            {
                "lineage": lineage,
                "requested_input_path": str(requested),
                "used_input_path": str(used_path),
                "resolution": resolution,
            }
        )
        adata = ad.read_h5ad(used_path, backed="r")
        obs_names = pd.Index(adata.obs_names.astype(str))
        matched = obs_names.intersection(pd.Index(sub_df["cell_id"].astype(str)))
        missing = pd.Index(sub_df["cell_id"].astype(str)).difference(obs_names)
        audit_rows.append(
            {
                "lineage": lineage,
                "requested_input_path": str(requested),
                "used_input_path": str(used_path),
                "resolution": resolution,
                "n_override_cells": int(sub_df.shape[0]),
                "n_matched_cells": int(len(matched)),
                "n_missing_cells": int(len(missing)),
                "matched_fraction": float(len(matched) / max(1, sub_df.shape[0])),
                "block_rerun": bool(len(missing) > 0),
            }
        )
        if len(missing) > 0:
            missing_parts.append(
                pd.DataFrame(
                    {
                        "lineage": lineage,
                        "used_input_path": str(used_path),
                        "cell_id": missing.astype(str),
                    }
                )
            )

    pd.DataFrame(resolved_rows).to_csv(TABLE_DIR / "resolved_training_inputs_20260708.tsv", sep="\t", index=False)
    pd.DataFrame(audit_rows).to_csv(TABLE_DIR / "review_override_match_audit.tsv", sep="\t", index=False)
    if missing_parts:
        missing_df = pd.concat(missing_parts, ignore_index=True)
    else:
        missing_df = pd.DataFrame(columns=["lineage", "used_input_path", "cell_id"])
    missing_df.to_csv(TABLE_DIR / "review_override_missing_cells.tsv", sep="\t", index=False)

    summary_payload = {
        "override_table": str(TABLE_DIR / "review_override_cells_20260708.tsv"),
        "cluster_crosswalk": str(TABLE_DIR / "review_override_cluster_crosswalk_20260708.tsv"),
        "resolved_inputs": str(TABLE_DIR / "resolved_training_inputs_20260708.tsv"),
        "match_audit": str(TABLE_DIR / "review_override_match_audit.tsv"),
        "missing_cells": str(TABLE_DIR / "review_override_missing_cells.tsv"),
    }
    with open(TABLE_DIR / "review_override_manifest_20260708.json", "w", encoding="utf-8") as handle:
        json.dump(summary_payload, handle, indent=2, ensure_ascii=False)

    print("Saved override tables:")
    for value in summary_payload.values():
        print(f"- {value}")


if __name__ == "__main__":
    main()
