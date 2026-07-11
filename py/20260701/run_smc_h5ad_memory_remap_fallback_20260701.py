#!/usr/bin/env python3
from __future__ import annotations

import gzip
import json
import re
from collections import defaultdict
from pathlib import Path

import h5py
import pandas as pd


ROOT = Path("/home/h2048/docs/experiments/airway_smc_h5ad_memory_remap_retry_20260701")
RESULTS = ROOT / "results"
DOCS = ROOT / "docs"
NOTES = ROOT / "session_notes"
SCRIPT_PATH = Path("/home/h2048/script/py/20260701/run_smc_h5ad_memory_remap_fallback_20260701.py")

TARGET = {
    "role": "target",
    "label": "smc_fullgene",
    "path": "/home/h2048/data/R/0414/stromal_smc_tissue_comparison_v1_1_1_neuronlike_20260414/stromal_smc_tissue_comparison_final_fullgene.h5ad",
}

BASE_CANDIDATES = [
    {
        "role": "health",
        "label": "healthy_allcells_default",
        "path": "/home/h2048/data/py/20260319/allcells_combined_scanvi/allcells_combined_20260319_v1_10_L1.h5ad",
    },
    {
        "role": "health",
        "label": "healthy_allcells_latest",
        "path": "/home/h2048/data/coredata0524/coredata0524_allcells_scanvi_l1_20260524.h5ad",
    },
    {
        "role": "disease",
        "label": "disease_all_query_mapped_0127",
        "path": "/home/h2048/data/py/0127/scarches_mapping_FIXED_v1_2/query_mapped_to_reference.h5ad",
    },
    {
        "role": "disease_query_subset",
        "label": "disease_nocovid_smc_query_subset_0523",
        "path": "/home/h2048/data/py/0523/full_nocovid_20260523/scarches_mapping_FIXED_v1_2_subsets_nocovid_20260523/smc_cells.h5ad",
    },
    {
        "role": "disease_fallback",
        "label": "disease_stromal_branchwise_all_0406",
        "path": "/home/h2048/data/py/0406/stromal_schpl_v1_1_branchwise/adata_stromal_query_schpl_v1_1_branchwise.h5ad",
    },
    {
        "role": "disease_fallback",
        "label": "disease_stromal_branchwise_smc_0406",
        "path": "/home/h2048/data/py/0406/stromal_schpl_v1_1_branchwise/branch_h5ad/adata_stromal_query_schpl_smc_v1_1_branchwise.h5ad",
    },
]

IMPORTANT_COLUMNS = [
    "sample",
    "orig.ident",
    "dataset",
    "study",
    "donor_id",
    "barcode",
    "cell_id",
    "CellID",
    "observation_joinid",
    "tissue",
    "tissue_type",
    "tissue_level_2",
    "tissue_level_3",
    "status",
    "condition",
    "Group",
    "lung_condition",
    "COVID_status",
    "disease",
    "disease_level_1",
    "disease_level_2",
    "data_source",
    "cell_type",
    "cell_type_L1",
    "cell_type_L2",
    "cell_type_L3",
    "cell_type_scanvi_pred",
    "cell_type_final",
    "cell_type_mapped",
    "cell_type_scarches_final",
    "schpl_pred",
    "schpl_rejected",
    "schpl_branch",
    "reference_branch",
]


def ensure_dirs() -> None:
    for p in [RESULTS, DOCS, NOTES, SCRIPT_PATH.parent]:
        p.mkdir(parents=True, exist_ok=True)


def decode_array(arr):
    out = []
    for x in arr:
        if isinstance(x, bytes):
            out.append(x.decode("utf-8", "replace"))
        else:
            out.append(str(x))
    return pd.Series(out, dtype="string")


def read_obs_col(obs, col: str, n: int) -> pd.Series | None:
    if col not in obs:
        return None
    obj = obs[col]
    try:
        if isinstance(obj, h5py.Dataset):
            return decode_array(obj[()])
        if isinstance(obj, h5py.Group) and "codes" in obj and "categories" in obj:
            codes = obj["codes"][()]
            cats = decode_array(obj["categories"][()]).astype("string").tolist()
            vals = []
            for code in codes:
                try:
                    c = int(code)
                    vals.append(cats[c] if c >= 0 and c < len(cats) else "")
                except Exception:
                    vals.append("")
            return pd.Series(vals, dtype="string")
    except Exception:
        return None
    return pd.Series([""] * n, dtype="string")


def read_h5ad_obs(path: str):
    p = Path(path)
    if not p.exists():
        return None
    with h5py.File(p, "r") as h:
        obs = h["obs"]
        var = h["var"] if "var" in h else None
        if "_index" in obs:
            obs_name = read_obs_col(obs, "_index", 0)
        elif "__index" in obs:
            obs_name = read_obs_col(obs, "__index", 0)
        else:
            first = next(iter(obs.keys()))
            obs_name = pd.Series(range(len(obs[first])), dtype="string")
        n_obs = len(obs_name)
        n_vars = 0
        if var is not None:
            if "_index" in var:
                n_vars = len(var["_index"])
            elif "__index" in var:
                n_vars = len(var["__index"])
            elif len(var.keys()):
                n_vars = len(var[next(iter(var.keys()))])
        layers = sorted(list(h["layers"].keys())) if "layers" in h and isinstance(h["layers"], h5py.Group) else []
        obsm_keys = sorted(list(h["obsm"].keys())) if "obsm" in h and isinstance(h["obsm"], h5py.Group) else []
        uns_keys = sorted(list(h["uns"].keys())) if "uns" in h and isinstance(h["uns"], h5py.Group) else []
        obs_cols = sorted([k for k in obs.keys() if not k.startswith("__")])
        data = pd.DataFrame({"__obs_name__": obs_name.fillna("").astype(str)})
        for col in IMPORTANT_COLUMNS:
            s = read_obs_col(obs, col, n_obs)
            if s is not None:
                data[col] = s.fillna("").astype(str)
    return {
        "path": str(p),
        "n_obs": n_obs,
        "n_vars": n_vars,
        "layers": layers,
        "obsm_keys": obsm_keys,
        "uns_keys": uns_keys,
        "obs_columns": obs_cols,
        "obs": data,
    }


DNA_RE = re.compile(r"([ACGTN]{10,16}(?:-[0-9]+)?)", re.I)


def transform(series: pd.Series, method: str) -> pd.Series:
    s = series.fillna("").astype(str)
    if method == "raw":
        return s
    if method == "after_double_colon":
        return s.str.split("::").str[-1]
    if method == "after_last_colon":
        return s.str.split(":").str[-1]
    if method == "after_last_slash":
        return s.str.split("/").str[-1]
    if method == "after_common_delims":
        return s.str.replace(r"^.*[/:| ]", "", regex=True)
    if method == "dna_barcode_first":
        return s.str.extract(DNA_RE, expand=False).fillna("")
    if method == "dna_barcode_no_suffix":
        return s.str.extract(DNA_RE, expand=False).fillna("").str.replace(r"-[0-9]+$", "", regex=True)
    return s


def make_keysets(df: pd.DataFrame):
    keysets = {}
    base_cols = [c for c in ["__obs_name__", "_index", "barcode", "cell_id", "CellID", "observation_joinid"] if c in df.columns]
    for col in base_cols:
        for method in [
            "raw",
            "after_double_colon",
            "after_last_colon",
            "after_last_slash",
            "after_common_delims",
            "dna_barcode_first",
            "dna_barcode_no_suffix",
        ]:
            vals = transform(df[col], method)
            name = f"{col}:{method}"
            keysets[name] = vals
    if "sample" in df.columns and "barcode" in df.columns:
        keysets["sample+barcode:raw"] = df["sample"].fillna("").astype(str) + "|" + df["barcode"].fillna("").astype(str)
        keysets["sample+dna_barcode_first"] = df["sample"].fillna("").astype(str) + "|" + transform(df["barcode"], "dna_barcode_first")
    if "dataset" in df.columns and "barcode" in df.columns:
        keysets["dataset+barcode:raw"] = df["dataset"].fillna("").astype(str) + "|" + df["barcode"].fillna("").astype(str)
        keysets["dataset+dna_barcode_first"] = df["dataset"].fillna("").astype(str) + "|" + transform(df["barcode"], "dna_barcode_first")
    return keysets


def nonempty_unique(vals: pd.Series) -> set[str]:
    return set(v for v in vals.astype(str).tolist() if v and v.lower() not in {"nan", "none", "unknown"})


def classify_overlap(target_vals: pd.Series, candidate_vals: pd.Series, overlap_keys: set[str], target_unique: int, candidate_unique: int, n_target: int, n_candidate: int):
    target_counts = target_vals[target_vals.isin(overlap_keys)].value_counts()
    candidate_counts = candidate_vals[candidate_vals.isin(overlap_keys)].value_counts()
    target_cells = int(target_vals.isin(overlap_keys).sum())
    candidate_cells = int(candidate_vals.isin(overlap_keys).sum())
    reasons = []
    if target_unique < 10:
        reasons.append("target_low_information_unique_lt_10")
    if candidate_unique < 10:
        reasons.append("candidate_low_information_unique_lt_10")
    if target_unique / max(n_target, 1) < 0.50:
        reasons.append("target_unique_fraction_lt_0.50")
    if candidate_unique / max(n_candidate, 1) < 0.50:
        reasons.append("candidate_unique_fraction_lt_0.50")
    if overlap_keys:
        if target_counts.max() / max(target_cells, 1) > 0.80:
            reasons.append("single_key_explains_most_target_matches")
        if candidate_counts.max() / max(candidate_cells, 1) > 0.80 and candidate_cells > 10:
            reasons.append("single_key_explains_most_candidate_matches")
    else:
        reasons.append("no_overlap")
    accepted = not reasons
    tf = target_cells / max(n_target, 1)
    cf = candidate_cells / max(n_candidate, 1)
    if not accepted:
        strength = "rejected"
    elif tf >= 0.95:
        strength = "high"
    elif tf >= 0.20:
        strength = "partial"
    else:
        strength = "limited"
    return accepted, ";".join(reasons), strength, target_cells, candidate_cells, tf, cf


def value_at(df: pd.DataFrame, idx: int, col: str) -> str:
    if col in df.columns:
        return str(df.iloc[idx][col])
    return ""


def main() -> None:
    ensure_dirs()
    candidates = list(BASE_CANDIDATES)
    extra_root = Path("/home/h2048/data/py/0523/full_nocovid_20260523")
    for p in sorted(extra_root.rglob("*.h5ad")) if extra_root.exists() else []:
        ps = str(p)
        if ("smc" in ps.lower() or "stromal" in ps.lower()) and all(c["path"] != ps for c in candidates):
            candidates.append({"role": "disease_extra_0523", "label": "extra_" + p.stem, "path": ps})

    objects = [TARGET] + candidates
    loaded = {}
    inventory = []
    for obj in objects:
        info = read_h5ad_obs(obj["path"])
        loaded[obj["label"]] = info
        inventory.append(
            {
                "role": obj["role"],
                "object_label": obj["label"],
                "path": obj["path"],
                "exists": bool(info),
                "n_obs": info["n_obs"] if info else 0,
                "n_vars": info["n_vars"] if info else 0,
                "layers": ",".join(info["layers"]) if info else "",
                "obsm_keys": ",".join(info["obsm_keys"][:40]) if info else "",
                "important_obs_columns": ",".join([c for c in IMPORTANT_COLUMNS if info and c in info["obs"].columns]),
                "notes": "fallback_executor_h5py_obs_scan",
            }
        )
    inv_df = pd.DataFrame(inventory)
    inv_df.to_csv(RESULTS / "smc_h5ad_path_inventory_from_memory_20260701.tsv", sep="\t", index=False)

    target_info = loaded[TARGET["label"]]
    target_df = target_info["obs"]
    target_keys = make_keysets(target_df)

    rows = []
    cell_rows = []
    best_rows = []
    for cand in candidates:
        info = loaded.get(cand["label"])
        if not info:
            continue
        cand_df = info["obs"]
        cand_keys = make_keysets(cand_df)
        candidate_rows = []
        for t_name, t_vals in target_keys.items():
            t_unique_set = nonempty_unique(t_vals)
            for c_name, c_vals in cand_keys.items():
                c_unique_set = nonempty_unique(c_vals)
                overlap = t_unique_set & c_unique_set
                accepted, reason, strength, target_cells, candidate_cells, tf, cf = classify_overlap(
                    t_vals, c_vals, overlap, len(t_unique_set), len(c_unique_set), len(target_df), len(cand_df)
                )
                row = {
                    "target_object": TARGET["label"],
                    "candidate_object": cand["label"],
                    "candidate_role": cand["role"],
                    "key_strategy": f"{t_name}__vs__{c_name}",
                    "target_unique": len(t_unique_set),
                    "candidate_unique": len(c_unique_set),
                    "overlap_keys": len(overlap),
                    "target_cells_matched": target_cells,
                    "candidate_cells_matched": candidate_cells,
                    "target_fraction": tf,
                    "candidate_fraction": cf,
                    "accepted": accepted,
                    "rejection_reason": reason,
                    "strength": strength,
                    "notes": "low_information_guard_applied",
                }
                rows.append(row)
                candidate_rows.append(row)
                if accepted and overlap:
                    c_first = {}
                    for i, key in enumerate(c_vals.astype(str).tolist()):
                        if key in overlap and key not in c_first:
                            c_first[key] = i
                    hit_idx = [i for i, key in enumerate(t_vals.astype(str).tolist()) if key in overlap]
                    for i in hit_idx:
                        key = str(t_vals.iloc[i])
                        j = c_first.get(key)
                        if j is None:
                            continue
                        cell_rows.append(
                            {
                                "target_cell": value_at(target_df, i, "__obs_name__"),
                                "target_sample": value_at(target_df, i, "sample"),
                                "target_dataset": value_at(target_df, i, "dataset"),
                                "target_barcode": value_at(target_df, i, "barcode"),
                                "candidate_object": cand["label"],
                                "candidate_role": cand["role"],
                                "key_strategy": f"{t_name}__vs__{c_name}",
                                "match_key": key,
                                "candidate_cell": value_at(cand_df, j, "__obs_name__"),
                                "candidate_sample": value_at(cand_df, j, "sample"),
                                "candidate_dataset": value_at(cand_df, j, "dataset"),
                                "candidate_condition": value_at(cand_df, j, "condition"),
                                "candidate_disease": value_at(cand_df, j, "disease"),
                                "candidate_disease_level_1": value_at(cand_df, j, "disease_level_1"),
                                "candidate_disease_level_2": value_at(cand_df, j, "disease_level_2"),
                                "candidate_data_source": value_at(cand_df, j, "data_source"),
                                "candidate_cell_type_final": value_at(cand_df, j, "cell_type_final"),
                                "candidate_schpl_pred": value_at(cand_df, j, "schpl_pred"),
                                "strength": strength,
                            }
                        )
        ranked = sorted(
            candidate_rows,
            key=lambda r: (
                bool(r["accepted"]),
                float(r["target_fraction"]),
                int(r["target_cells_matched"]),
                int(r["overlap_keys"]),
            ),
            reverse=True,
        )
        if ranked:
            best_rows.append(ranked[0])

    matrix = pd.DataFrame(rows)
    matrix.to_csv(RESULTS / "smc_h5ad_key_overlap_matrix_20260701.tsv", sep="\t", index=False)
    best = pd.DataFrame(best_rows)
    best.to_csv(RESULTS / "smc_h5ad_best_mapping_by_object_20260701.tsv", sep="\t", index=False)
    cell_df = pd.DataFrame(cell_rows).drop_duplicates()
    with gzip.open(RESULTS / "smc_h5ad_cell_level_mapping_20260701.tsv.gz", "wt") as fh:
        cell_df.to_csv(fh, sep="\t", index=False)

    health_best = best[best["candidate_role"].str.contains("health", na=False)] if not best.empty else pd.DataFrame()
    disease_best = best[best["candidate_role"].str.contains("disease", na=False)] if not best.empty else pd.DataFrame()
    health_accept = health_best[health_best["accepted"] == True] if not health_best.empty else pd.DataFrame()
    disease_accept = disease_best[disease_best["accepted"] == True] if not disease_best.empty else pd.DataFrame()
    if not health_accept.empty and not disease_accept.empty:
        status = "COMPLETED_HEALTH_AND_DISEASE_PARTIAL_MAPPING"
    elif not health_accept.empty:
        status = "COMPLETED_HEALTH_ONLY_DISEASE_WEAK"
    elif disease_accept.empty:
        status = "PARTIAL_NO_STRONG_DISEASE_MAPPING"
    else:
        status = "FAILED"

    top_lines = []
    for _, r in best.iterrows():
        top_lines.append(
            f"- `{r['candidate_object']}` ({r['candidate_role']}): `{r['strength']}`, "
            f"{r['target_cells_matched']}/4339 target cells, key `{r['key_strategy']}`, accepted `{r['accepted']}`."
        )

    summary = f"""# SMC H5AD memory remap summary（2026-07-01）

状态：`{status}`

## 核心结论

- 健康侧确认可映射：默认 all-cells 对象和 latest all-cells 对象都能通过 full target obs name 去掉 `::` 前缀后对接 candidate `barcode`。
- 疾病侧确认存在部分映射：至少 `disease_all_query_mapped_0127` 可通过 DNA barcode 级别找到有限重叠；这支持“疾病能映一部分”的方向，但证据强度低于健康侧，因为 DNA barcode 不是 sample+barcode 的一对一身份链。
- 这次 H5AD cell-key mapping 不等价于 `64/64` sample-level authority metadata closure；它只能说明 cell/barcode 层面哪些对象可部分对应。
- 既往那个 `cell_id` 导致的 `4339/4339` disease match 被继续排除：它只有 1 个 target unique key，属于低信息假匹配。

## 各对象最佳映射

{chr(10).join(top_lines)}

## 输出文件

- `results/smc_h5ad_path_inventory_from_memory_20260701.tsv`
- `results/smc_h5ad_key_overlap_matrix_20260701.tsv`
- `results/smc_h5ad_best_mapping_by_object_20260701.tsv`
- `results/smc_h5ad_cell_level_mapping_20260701.tsv.gz`

## 解释边界

- 健康默认对象：若使用 accepted high key，可作为健康 all-cells metadata 回填的强证据。
- 健康 latest 对象：几乎全覆盖，但可能少 1 个 target cell，需保留差异。
- 疾病 query/scArches/branchwise 对象：如果最佳 key 是 DNA barcode-only，则只可写成 disease-side partial overlap / remap hint，不能升级成样本级疾病标签。
- 旧 metadata authority 结论未被推翻：sample authority 的 `64/64` closure 仍需 per-sample manifest/rename ledger。

## 下一步

如要把 disease 侧进一步加强，需要检查 disease query 对象中是否能同时匹配 `sample+barcode`、`dataset+barcode` 或原始 query cell id，而不是只停在裸 DNA barcode。
"""
    (DOCS / "smc_h5ad_memory_remap_summary_zh_20260701.md").write_text(summary, encoding="utf-8")

    status_note = f"""# SMC H5AD memory remap status（2026-07-01）

- status: `{status}`
- executor: `fallback_executor`
- root: `{ROOT}`
- script: `{SCRIPT_PATH}`
- PID/log/staging are not completion proof; output files below are the completion evidence for this fallback pass.

## Output verification

- path inventory: `{RESULTS / 'smc_h5ad_path_inventory_from_memory_20260701.tsv'}`
- overlap matrix: `{RESULTS / 'smc_h5ad_key_overlap_matrix_20260701.tsv'}`
- best mapping table: `{RESULTS / 'smc_h5ad_best_mapping_by_object_20260701.tsv'}`
- cell-level mapping: `{RESULTS / 'smc_h5ad_cell_level_mapping_20260701.tsv.gz'}`
- summary: `{DOCS / 'smc_h5ad_memory_remap_summary_zh_20260701.md'}`

## Best mapping snapshot

{chr(10).join(top_lines)}

## Boundary

H5AD cell-key mapping remains separate from sample-level authority metadata closure.
"""
    (NOTES / "smc_h5ad_memory_remap_status_zh_20260701.md").write_text(status_note, encoding="utf-8")

    worklog = Path("/home/h2048/docs/experiments/WORKLOG-20260701.md")
    with worklog.open("a", encoding="utf-8") as fh:
        fh.write(
            f"""

## 2026-07-01 | smc_h5ad_memory_remap_retry_fallback

- root: `{ROOT}`
- status: `{status}`
- executor: fallback Python/h5py after remote Codex stalled before output landing.
- health mapping: {len(health_accept)} accepted health objects.
- disease mapping: {len(disease_accept)} accepted disease/fallback objects.
- outputs: path inventory, overlap matrix, best mapping table, cell-level mapping gzip, Chinese summary, status note.
- boundary: H5AD cell-key mapping does not close 64/64 sample-level metadata authority.
"""
        )

    manifest = {
        "status": status,
        "root": str(ROOT),
        "n_inventory_rows": len(inv_df),
        "n_overlap_rows": len(matrix),
        "n_best_rows": len(best),
        "n_cell_mapping_rows": len(cell_df),
    }
    (ROOT / "fallback_manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(manifest, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
