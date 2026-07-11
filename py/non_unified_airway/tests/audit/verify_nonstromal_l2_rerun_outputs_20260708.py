#!/usr/bin/env python3
"""Audit non-stromal L2 rerun outputs."""

from __future__ import annotations

import json
from pathlib import Path

import anndata as ad
import pandas as pd


ROOTS = {
    "myeloid": Path("/home/h2048/data/py/0708/myeloid_scvi_scanvi_l2_review_rerun_20260708"),
    "tnk": Path("/home/h2048/data/py/0708/tnk_scvi_scanvi_l2_review_rerun_20260708"),
    "epithelial": Path("/home/h2048/data/py/0708/epithelial_scvi_scanvi_l2_review_rerun_20260708"),
}

FINALS = {
    "myeloid": ROOTS["myeloid"] / "adata_myeloid_refined_FINAL.h5ad",
    "tnk": ROOTS["tnk"] / "adata_tnk_scanvi_l2_review_rerun_20260708.h5ad",
    "epithelial": ROOTS["epithelial"] / "epithelial_scanvi_l2_review_rerun_20260708_SELF_for_R.h5ad",
}

REQUIRED_COLS = [
    "cell_type_L3_reviewed_20260708",
    "cell_type_L2_reviewed_20260708",
    "review_override_flag_20260708",
    "scanvi_pred_L2_reviewed",
    "scanvi_pred_prob_L2_reviewed",
    "leiden_r1_0_review_20260708",
]

OUT_PATH = Path(
    "/home/h2048/docs/experiments/EXP-20260708-airway-nonstromal-l2-rerun-after-review/tables/"
    "nonstromal_l2_rerun_audit_20260708.tsv"
)


def main() -> None:
    rows = []
    for lineage, root in ROOTS.items():
        final_h5ad = FINALS[lineage]
        run_summary = root / "run_summary.json"
        status_md = root / "status_zh.md"
        ok = final_h5ad.exists() and run_summary.exists() and status_md.exists()
        missing_cols = []
        n_obs = 0
        if final_h5ad.exists():
            adata = ad.read_h5ad(final_h5ad, backed="r")
            n_obs = int(adata.n_obs)
            missing_cols = [col for col in REQUIRED_COLS if col not in adata.obs.columns]
        rows.append(
            {
                "lineage": lineage,
                "root": str(root),
                "final_h5ad_exists": final_h5ad.exists(),
                "run_summary_exists": run_summary.exists(),
                "status_exists": status_md.exists(),
                "n_obs": n_obs,
                "missing_required_cols": ",".join(missing_cols),
                "pass": bool(ok and not missing_cols),
            }
        )
    df = pd.DataFrame(rows)
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT_PATH, sep="\t", index=False)
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
