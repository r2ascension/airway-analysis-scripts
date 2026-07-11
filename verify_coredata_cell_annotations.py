#!/usr/bin/env python3
"""
校验 coredata0524 各谱系 h5ad 的细胞注释是否与上游 source h5ad 一致。

对每个谱系：
1. 加载 source h5ad，提取细胞注释（L2 / L3）
2. 加载 coredata h5ad（tissue_comparison 版本）
3. 按 barcode 匹配细胞，逐列对比注释
4. 报告不一致的细胞数和比例
"""

import scanpy as sc
import pandas as pd
import json
import sys
import os
from pathlib import Path

# ---- config ----
MANIFEST = "/home/h2048/data/coredata0524/reference_manifest.json"
COREDATA_DIR = "/home/h2048/data/coredata0524"

# coredata h5ad 文件名与 lineage_branch 的对应关系
LINEAGE_TO_COREDATA = {
    "bcell":                "bcell_tissue_comparison_final_fullgene.h5ad",
    "stromal_fibroblast":   "stromal_fibroblast_tissue_comparison_final_fullgene.h5ad",
    "stromal_smc":          "stromal_smc_tissue_comparison_final_fullgene.h5ad",
    "stromal_endothelial":  "stromal_endothelial_tissue_comparison_final_fullgene.h5ad",
    "tnk":                  "tnk_tissue_comparison_final_fullgene.h5ad",
    "myeloid":              "myeloid_tissue_comparison_final_fullgene.h5ad",
    "epithelial":           "epithelial_tissue_comparison_final_fullgene_cleaned_l3refined_20260531.h5ad",
}


def load_obs_dict(h5ad_path: str, label: str) -> dict:
    """加载 h5ad 的 .obs 并检查文件存在。"""
    if not os.path.exists(h5ad_path):
        print(f"  [ERROR] {label}: 文件不存在: {h5ad_path}", file=sys.stderr)
        return None
    print(f"  loading {label}: {os.path.basename(h5ad_path)} ...")
    adata = sc.read_h5ad(h5ad_path, backed="r")
    return adata


def compare_lineage(lineage_branch, source_path, l2_col, l3_col):
    """对比单个谱系的 cell annotation。"""
    coredata_fname = LINEAGE_TO_COREDATA.get(lineage_branch)
    if coredata_fname is None:
        print(f"  [SKIP] {lineage_branch}: 没有对应的 coredata 文件")
        return {"lineage": lineage_branch, "status": "skip",
                "n_source": 0, "n_coredata": 0, "n_matched": 0,
                "l2_mismatch": 0, "l3_mismatch": 0}

    coredata_path = os.path.join(COREDATA_DIR, coredata_fname)

    # load source
    adata_src = load_obs_dict(source_path, f"{lineage_branch} source")
    if adata_src is None:
        return {"lineage": lineage_branch, "status": "source_missing"}

    # load coredata
    adata_cd = load_obs_dict(coredata_path, f"{lineage_branch} coredata")
    if adata_cd is None:
        return {"lineage": lineage_branch, "status": "coredata_missing"}

    src_obs = adata_src.obs
    cd_obs  = adata_cd.obs

    # check source columns
    missing_src_cols = []
    for col, tag in [(l2_col, "L2"), (l3_col, "L3")]:
        if col not in src_obs.columns:
            missing_src_cols.append(f"{tag}({col})")
    if missing_src_cols:
        print(f"  [WARN] source 缺少列: {', '.join(missing_src_cols)}")

    # find L2/L3 columns in coredata
    cd_l2_col = None
    cd_l3_col = None
    for col in cd_obs.columns:
        if "L2" in col and ("cell_type" in col.lower() or "Cell_Type" in col):
            if cd_l2_col is None:
                cd_l2_col = col
        if "L3" in col and ("cell_type" in col.lower() or "Cell_Type" in col):
            if cd_l3_col is None:
                cd_l3_col = col

    if cd_l2_col is None and "cell_type_L2" in cd_obs.columns:
        cd_l2_col = "cell_type_L2"
    if cd_l3_col is None and "cell_type_L3" in cd_obs.columns:
        cd_l3_col = "cell_type_L3"

    # fallback: check raw column names
    for col in cd_obs.columns:
        if col == l2_col:
            cd_l2_col = col
        if col == l3_col:
            cd_l3_col = col

    print(f"  source 列: L2={l2_col}, L3={l3_col}")
    print(f"  coredata 列: L2={cd_l2_col}, L3={cd_l3_col}")

    # match cells by barcode
    src_barcodes = set(src_obs.index)
    cd_barcodes  = set(cd_obs.index)
    common_barcodes = src_barcodes & cd_barcodes

    if len(common_barcodes) == 0:
        print(f"  [ERROR] 没有共同的 barcode！src={len(src_barcodes)}, cd={len(cd_barcodes)}")
        print(f"  src barcode 示例: {list(src_barcodes)[:3]}")
        print(f"  cd  barcode 示例: {list(cd_barcodes)[:3]}")
        return {"lineage": lineage_branch, "status": "no_common_barcodes",
                "n_source": len(src_barcodes), "n_coredata": len(cd_barcodes),
                "n_matched": 0}

    print(f"  source cells={len(src_barcodes)}, coredata cells={len(cd_barcodes)}, "
          f"common={len(common_barcodes)} "
          f"({len(common_barcodes)/max(len(src_barcodes), len(cd_barcodes))*100:.1f}%)")

    # compare L2
    l2_mismatch = 0
    if cd_l2_col and l2_col in src_obs.columns:
        src_vals = src_obs.loc[list(common_barcodes), l2_col].astype(str)
        cd_vals  = cd_obs.loc[list(common_barcodes), cd_l2_col].astype(str)
        mismatches = (src_vals != cd_vals)
        l2_mismatch = mismatches.sum()
        if l2_mismatch > 0:
            print(f"  [MISMATCH] L2: {l2_mismatch} / {len(common_barcodes)} 不一致")
            mismatch_cells = src_vals[mismatches]
            mismatch_df = pd.DataFrame({"src": src_vals[mismatches], "cd": cd_vals[mismatches]})
            show_n = min(10, l2_mismatch)
            for i, (idx, row) in enumerate(mismatch_df.head(show_n).iterrows()):
                print(f"    {idx}: src={row['src']}  !=  cd={row['cd']}")
    else:
        print(f"  [WARN] 无法对比 L2: cd_col={cd_l2_col}, src_col_in={l2_col in src_obs.columns}")

    # compare L3
    l3_mismatch = 0
    if cd_l3_col and l3_col in src_obs.columns:
        src_vals = src_obs.loc[list(common_barcodes), l3_col].astype(str)
        cd_vals  = cd_obs.loc[list(common_barcodes), cd_l3_col].astype(str)
        mismatches = (src_vals != cd_vals)
        l3_mismatch = mismatches.sum()
        if l3_mismatch > 0:
            print(f"  [MISMATCH] L3: {l3_mismatch} / {len(common_barcodes)} 不一致")
            mismatch_cells = src_vals[mismatches]
            mismatch_df = pd.DataFrame({"src": src_vals[mismatches], "cd": cd_vals[mismatches]})
            show_n = min(10, l3_mismatch)
            for i, (idx, row) in enumerate(mismatch_df.head(show_n).iterrows()):
                print(f"    {idx}: src={row['src']}  !=  cd={row['cd']}")
    else:
        print(f"  [WARN] 无法对比 L3: cd_col={cd_l3_col}, src_col_in={l3_col in src_obs.columns}")

    # compare scanvi label (L1)
    l1_mismatch = 0
    scanvi_cols = [c for c in cd_obs.columns if "scanvi_pred" in c.lower() or "scanvi" in c.lower()]
    l1_cols = [c for c in cd_obs.columns if "cell_type_final_l1" in c.lower() or "cell_type_l1" in c.lower()]
    src_scanvi_cols = [c for c in src_obs.columns if "scanvi_pred" in c.lower() or "scanvi" in c.lower()]

    # also check lineage_source
    if "lineage_source" in cd_obs.columns:
        print(f"  coredata lineage_source 分布: {cd_obs['lineage_source'].value_counts().to_dict()}")

    # report
    n_source = len(src_barcodes)
    n_coredata = len(cd_barcodes)
    return {
        "lineage": lineage_branch,
        "status": "ok",
        "n_source": n_source,
        "n_coredata": n_coredata,
        "n_matched": len(common_barcodes),
        "pct_matched": len(common_barcodes) / max(n_source, n_coredata) * 100,
        "l2_mismatch": l2_mismatch,
        "l3_mismatch": l3_mismatch,
        "cd_l2_col": cd_l2_col,
        "cd_l3_col": cd_l3_col,
    }


def main():
    with open(MANIFEST) as f:
        manifest = json.load(f)

    inputs = manifest["inputs"]
    print(f"共有 {len(inputs)} 个谱系分支\n")

    results = []
    all_pass = True

    for inp in inputs:
        lineage = inp["lineage_branch"]
        source  = inp["h5ad"]
        l2_col  = inp["l2_source"]
        l3_col  = inp["l3_source"]
        print(f"--- {lineage} ---")

        res = compare_lineage(lineage, source, l2_col, l3_col)
        results.append(res)

        if res.get("l2_mismatch", 0) > 0 or res.get("l3_mismatch", 0) > 0:
            all_pass = False
        if res.get("status") not in ("ok",):
            all_pass = False
        print()

    # ---- summary ----
    print("=" * 70)
    print("SUMMARY")
    print("=" * 70)
    total_matched = 0
    total_l2_mm = 0
    total_l3_mm = 0
    for r in results:
        s = r["status"]
        if s == "ok":
            flag = "✓" if (r["l2_mismatch"] == 0 and r["l3_mismatch"] == 0) else "✗"
            print(f"  {flag} {r['lineage']}: matched={r['n_matched']}/{r['n_source']} "
                  f"({r.get('pct_matched', 0):.1f}%), L2_mm={r['l2_mismatch']}, L3_mm={r['l3_mismatch']}")
            total_matched += r["n_matched"]
            total_l2_mm += r["l2_mismatch"]
            total_l3_mm += r["l3_mismatch"]
        else:
            print(f"  ✗ {r['lineage']}: status={s}")

    print(f"\nTotal: {total_l2_mm} L2 mismatches, {total_l3_mm} L3 mismatches across {total_matched} matched cells")

    if all_pass:
        print("\n✓ 所有谱系细胞注释与上游 source 一致。")
    else:
        print("\n✗ 存在不一致，请检查上方详情。")

    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main())
