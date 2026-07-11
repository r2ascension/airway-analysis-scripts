#!/usr/bin/env python3
"""Export detailed lineage mismatch tables between source h5ad and coredata0524."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import scanpy as sc


COREDATA_DIR = Path("/home/h2048/data/coredata0524")
MANIFEST_JSON = COREDATA_DIR / "reference_manifest.json"
EXP_ROOT = Path("/home/h2048/docs/experiments/EXP-20260707-airway-fig2-5-full-panel-review")
OUT_DIR = EXP_ROOT / "runtime" / "coredata_mismatch_details_20260707"

LINEAGE_TO_COREDATA = {
    "bcell": "bcell_tissue_comparison_final_fullgene.h5ad",
    "stromal_fibroblast": "stromal_fibroblast_tissue_comparison_final_fullgene.h5ad",
    "stromal_smc": "stromal_smc_tissue_comparison_final_fullgene.h5ad",
    "stromal_endothelial": "stromal_endothelial_tissue_comparison_final_fullgene.h5ad",
    "tnk": "tnk_tissue_comparison_final_fullgene.h5ad",
    "myeloid": "myeloid_tissue_comparison_final_fullgene.h5ad",
    "epithelial": "epithelial_tissue_comparison_final_fullgene_cleaned_l3refined_20260531.h5ad",
}


def resolve_core_cols(obs_cols: list[str], source_l2: str, source_l3: str) -> tuple[str | None, str | None]:
    cd_l2 = None
    cd_l3 = None
    for col in obs_cols:
        if "L2" in col and ("cell_type" in col.lower() or "Cell_Type" in col):
            cd_l2 = cd_l2 or col
        if "L3" in col and ("cell_type" in col.lower() or "Cell_Type" in col):
            cd_l3 = cd_l3 or col

    if cd_l2 is None and "cell_type_L2" in obs_cols:
        cd_l2 = "cell_type_L2"
    if cd_l3 is None and "cell_type_L3" in obs_cols:
        cd_l3 = "cell_type_L3"

    if source_l2 in obs_cols:
        cd_l2 = source_l2
    if source_l3 in obs_cols:
        cd_l3 = source_l3
    return cd_l2, cd_l3


def pull_optional(obs: pd.DataFrame, columns: list[str]) -> pd.DataFrame:
    keep = [c for c in columns if c in obs.columns]
    if not keep:
        return pd.DataFrame(index=obs.index)
    return obs[keep].copy()


def export_one(lineage: str, source_h5ad: Path, source_l2: str, source_l3: str, core_h5ad: Path) -> dict:
    print(f"[{lineage}] loading source/coredata")
    src = sc.read_h5ad(str(source_h5ad), backed="r")
    cd = sc.read_h5ad(str(core_h5ad), backed="r")

    common = src.obs.index.intersection(cd.obs.index)
    src_obs = src.obs.loc[common].copy()
    cd_obs = cd.obs.loc[common].copy()

    cd_l2, cd_l3 = resolve_core_cols(list(cd_obs.columns), source_l2, source_l3)

    out_lineage_dir = OUT_DIR / lineage
    out_lineage_dir.mkdir(parents=True, exist_ok=True)

    summary = {
        "lineage": lineage,
        "source_h5ad": str(source_h5ad),
        "coredata_h5ad": str(core_h5ad),
        "n_source": int(src.n_obs),
        "n_coredata": int(cd.n_obs),
        "n_common": int(len(common)),
        "source_l2_col": source_l2,
        "source_l3_col": source_l3,
        "core_l2_compare_col": cd_l2 or "",
        "core_l3_compare_col": cd_l3 or "",
    }

    details = pd.DataFrame(index=common)
    details.index.name = "barcode"
    details["lineage"] = lineage
    details["source_l2"] = src_obs[source_l2].astype(str) if source_l2 in src_obs.columns else ""
    details["source_l3"] = src_obs[source_l3].astype(str) if source_l3 in src_obs.columns else ""
    details["core_l2_compare"] = cd_obs[cd_l2].astype(str) if cd_l2 and cd_l2 in cd_obs.columns else ""
    details["core_l3_compare"] = cd_obs[cd_l3].astype(str) if cd_l3 and cd_l3 in cd_obs.columns else ""

    # Keep both epithelial L3 variants visible when present.
    for extra in ["cell_type_L3", "cell_type_L3_curated", "cell_type_scanvi_corrected", "ann_level_3", "Cell_Type_L2"]:
        if extra in cd_obs.columns and extra not in details.columns:
            details[f"core_{extra}"] = cd_obs[extra].astype(str)

    src_meta = pull_optional(
        src_obs,
        ["tissue", "sample", "dataset", "donor_id", "orig.ident", "lung_condition", "disease_level_2"],
    ).add_prefix("source_")
    cd_meta = pull_optional(
        cd_obs,
        ["tissue", "sample", "dataset", "donor_id", "orig.ident", "lineage_source", "lung_condition", "disease_level_2"],
    ).add_prefix("core_")
    details = details.join(src_meta).join(cd_meta)

    if source_l2 in src_obs.columns and cd_l2 and cd_l2 in cd_obs.columns:
        details["is_l2_mismatch"] = src_obs[source_l2].astype(str).ne(cd_obs[cd_l2].astype(str))
    else:
        details["is_l2_mismatch"] = False
    if source_l3 in src_obs.columns and cd_l3 and cd_l3 in cd_obs.columns:
        details["is_l3_mismatch"] = src_obs[source_l3].astype(str).ne(cd_obs[cd_l3].astype(str))
    else:
        details["is_l3_mismatch"] = False

    details["mismatch_type"] = "match"
    both = details["is_l2_mismatch"] & details["is_l3_mismatch"]
    details.loc[details["is_l2_mismatch"] & ~details["is_l3_mismatch"], "mismatch_type"] = "L2_only"
    details.loc[~details["is_l2_mismatch"] & details["is_l3_mismatch"], "mismatch_type"] = "L3_only"
    details.loc[both, "mismatch_type"] = "L2_and_L3"

    mismatches = details.query("is_l2_mismatch or is_l3_mismatch").copy()
    mismatch_path = out_lineage_dir / f"{lineage}_mismatch_details.tsv"
    mismatches.to_csv(mismatch_path, sep="\t")

    l2_patterns = (
        mismatches.loc[mismatches["is_l2_mismatch"], ["source_l2", "core_l2_compare"]]
        .value_counts()
        .rename("n_cells")
        .reset_index()
    )
    l2_patterns.insert(0, "lineage", lineage)
    l2_patterns.insert(1, "level", "L2")

    l3_patterns = (
        mismatches.loc[mismatches["is_l3_mismatch"], ["source_l3", "core_l3_compare"]]
        .value_counts()
        .rename("n_cells")
        .reset_index()
    )
    l3_patterns.insert(0, "lineage", lineage)
    l3_patterns.insert(1, "level", "L3")
    patterns = pd.concat([l2_patterns, l3_patterns], ignore_index=True, sort=False)
    patterns.to_csv(out_lineage_dir / f"{lineage}_mismatch_patterns.tsv", sep="\t", index=False)

    preview_cols = [
        "lineage",
        "mismatch_type",
        "source_l2",
        "core_l2_compare",
        "source_l3",
        "core_l3_compare",
        "source_tissue",
        "core_tissue",
        "source_sample",
        "core_sample",
    ]
    preview_cols = [c for c in preview_cols if c in mismatches.columns]
    mismatches.head(200).to_csv(out_lineage_dir / f"{lineage}_mismatch_preview_top200.tsv", sep="\t")

    summary.update(
        {
            "n_l2_mismatch": int(details["is_l2_mismatch"].sum()),
            "n_l3_mismatch": int(details["is_l3_mismatch"].sum()),
            "n_any_mismatch": int((details["is_l2_mismatch"] | details["is_l3_mismatch"]).sum()),
            "detail_tsv": str(mismatch_path),
            "pattern_tsv": str(out_lineage_dir / f"{lineage}_mismatch_patterns.tsv"),
        }
    )
    return summary


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    manifest = json.loads(MANIFEST_JSON.read_text(encoding="utf-8"))
    lineage_summaries = []
    all_patterns = []

    for item in manifest["inputs"]:
        lineage = item["lineage_branch"]
        core_name = LINEAGE_TO_COREDATA[lineage]
        summary = export_one(
            lineage=lineage,
            source_h5ad=Path(item["h5ad"]),
            source_l2=item["l2_source"],
            source_l3=item["l3_source"],
            core_h5ad=COREDATA_DIR / core_name,
        )
        lineage_summaries.append(summary)
        pat = pd.read_csv(summary["pattern_tsv"], sep="\t")
        all_patterns.append(pat)

    summary_df = pd.DataFrame(lineage_summaries)
    summary_df.to_csv(OUT_DIR / "coredata_mismatch_summary_by_lineage_20260707.tsv", sep="\t", index=False)
    pd.concat(all_patterns, ignore_index=True).to_csv(
        OUT_DIR / "coredata_mismatch_patterns_all_lineages_20260707.tsv",
        sep="\t",
        index=False,
    )

    md_lines = [
        "# coredata0524 mismatch detail export",
        "",
        "| lineage | common cells | L2 mismatch | L3 mismatch | any mismatch | detail_tsv |",
        "|---|---:|---:|---:|---:|---|",
    ]
    for row in summary_df.to_dict("records"):
        md_lines.append(
            f"| {row['lineage']} | {row['n_common']} | {row['n_l2_mismatch']} | {row['n_l3_mismatch']} | {row['n_any_mismatch']} | {Path(row['detail_tsv']).name} |"
        )
    (OUT_DIR / "README_mismatch_details_20260707.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
