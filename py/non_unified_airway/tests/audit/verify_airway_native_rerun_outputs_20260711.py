#!/usr/bin/env python3
"""Verify 20260711 airway native rerun outputs."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import scanpy as sc


OUTPUT_ROOT = Path("/home/h2048/data/py/0711/airway_7lineage_native_rerun_20260711")
LINEAGES = ["bcell", "tnk", "myeloid", "endothelial", "fibroblast", "smc", "epithelial"]


def verify_root(root: Path) -> dict[str, object]:
    summary_path = root / "run_summary.json"
    final_h5ad = None
    if summary_path.exists():
        payload = json.loads(summary_path.read_text(encoding="utf-8"))
        final_h5ad = Path(payload["final_h5ad"])
    else:
        payload = {}
    status = {
        "root": str(root),
        "exists": root.exists(),
        "run_summary_exists": summary_path.exists(),
        "status_exists": (root / "status_zh.md").exists(),
        "scvi_model_exists": (root / "scvi_model").exists(),
        "scanvi_model_exists": (root / "scanvi_model").exists(),
        "final_h5ad_exists": bool(final_h5ad and final_h5ad.exists()),
    }
    if final_h5ad and final_h5ad.exists():
        adata = sc.read_h5ad(final_h5ad, backed="r")
        status["n_obs"] = int(adata.n_obs)
        status["n_vars"] = int(adata.n_vars)
        status["has_counts"] = "counts" in adata.layers.keys()
        status["has_log1p2_full"] = "log1p2_full" in adata.layers.keys()
        status["has_cell_type_L2"] = "cell_type_L2" in adata.obs.columns
        status["has_cell_type_L3"] = "cell_type_L3" in adata.obs.columns
        status["has_leiden_r1_0_review_20260711"] = "leiden_r1_0_review_20260711" in adata.obs.columns
        status["labels_key_used"] = adata.uns.get("labels_key_used")
        adata.file.close()
    return status


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--smoke-only", action="store_true")
    args = parser.parse_args()
    rows = []
    for lineage in LINEAGES:
        roots = [OUTPUT_ROOT / f"{lineage}_smoke_test"] if args.smoke_only else [OUTPUT_ROOT / lineage, OUTPUT_ROOT / f"{lineage}_smoke_test"]
        for root in roots:
            if root.exists():
                rows.append(verify_root(root))
    out_path = Path("/home/h2048/docs/experiments/EXP-20260711-airway-7lineage-native-rerun/tables/verify_airway_native_rerun_outputs_20260711.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(rows, indent=2, ensure_ascii=False), encoding="utf-8")
    print(out_path)


if __name__ == "__main__":
    main()
