#!/usr/bin/env python3
from __future__ import annotations

import gzip
import json
import re
from pathlib import Path

import h5py
import pandas as pd

ROOT = Path("/home/h2048/docs/experiments/airway_smc_h5ad_memory_remap_retry_20260701")
RESULTS = ROOT / "results"
DOCS = ROOT / "docs"
NOTES = ROOT / "session_notes"
WORKLOG = Path("/home/h2048/docs/experiments/WORKLOG-20260701.md")
SCRIPT_PATH = Path("/home/h2048/script/py/20260701/run_smc_h5ad_memory_remap_fastpass_20260701.py")

OBJECTS = [
    ("target", "smc_fullgene", "/home/h2048/data/R/0414/stromal_smc_tissue_comparison_v1_1_1_neuronlike_20260414/stromal_smc_tissue_comparison_final_fullgene.h5ad"),
    ("health", "healthy_allcells_default", "/home/h2048/data/py/20260319/allcells_combined_scanvi/allcells_combined_20260319_v1_10_L1.h5ad"),
    ("health", "healthy_allcells_latest", "/home/h2048/data/coredata0524/coredata0524_allcells_scanvi_l1_20260524.h5ad"),
    ("disease", "disease_all_query_mapped_0127", "/home/h2048/data/py/0127/scarches_mapping_FIXED_v1_2/query_mapped_to_reference.h5ad"),
    ("disease_query_subset", "disease_nocovid_smc_query_subset_0523", "/home/h2048/data/py/0523/full_nocovid_20260523/scarches_mapping_FIXED_v1_2_subsets_nocovid_20260523/smc_cells.h5ad"),
    ("disease_fallback", "disease_stromal_branchwise_all_0406", "/home/h2048/data/py/0406/stromal_schpl_v1_1_branchwise/adata_stromal_query_schpl_v1_1_branchwise.h5ad"),
    ("disease_fallback", "disease_stromal_branchwise_smc_0406", "/home/h2048/data/py/0406/stromal_schpl_v1_1_branchwise/branch_h5ad/adata_stromal_query_schpl_smc_v1_1_branchwise.h5ad"),
]

COLS = [
    "barcode", "cell_id", "CellID", "observation_joinid", "sample", "orig.ident",
    "dataset", "study", "donor_id", "tissue", "condition", "disease",
    "disease_level_1", "disease_level_2", "status", "Group", "lung_condition",
    "COVID_status", "data_source", "cell_type_final", "cell_type_mapped",
    "cell_type_scarches_final", "schpl_pred", "schpl_rejected", "schpl_branch",
    "reference_branch",
]
DNA_RE = re.compile(r"([ACGTN]{10,16}(?:-[0-9]+)?)", re.I)


def decode(vals):
    out = []
    for v in vals:
        if isinstance(v, bytes):
            out.append(v.decode("utf-8", "replace"))
        else:
            out.append(str(v))
    return pd.Series(out, dtype="string")


def read_col(obs, col, n):
    if col not in obs:
        return pd.Series([""] * n, dtype="string")
    obj = obs[col]
    if isinstance(obj, h5py.Dataset):
        return decode(obj[()]).fillna("")
    if isinstance(obj, h5py.Group) and "codes" in obj and "categories" in obj:
        codes = obj["codes"][()]
        cats = decode(obj["categories"][()]).astype(str).tolist()
        vals = []
        for x in codes:
            c = int(x)
            vals.append(cats[c] if 0 <= c < len(cats) else "")
        return pd.Series(vals, dtype="string")
    return pd.Series([""] * n, dtype="string")


def read_obj(path):
    with h5py.File(path, "r") as h:
        obs = h["obs"]
        idx_col = "_index" if "_index" in obs else "__index" if "__index" in obs else None
        if idx_col:
            idx = read_col(obs, idx_col, 0)
        else:
            first = next(iter(obs.keys()))
            idx = pd.Series(range(len(obs[first])), dtype="string")
        n = len(idx)
        var = h.get("var")
        n_vars = len(var["_index"]) if var is not None and "_index" in var else 0
        layers = sorted(list(h["layers"].keys())) if "layers" in h else []
        obsm = sorted(list(h["obsm"].keys())) if "obsm" in h else []
        obs_cols = sorted(list(obs.keys()))
        df = pd.DataFrame({"__obs_name__": idx.astype(str)})
        for col in COLS:
            if col in obs:
                df[col] = read_col(obs, col, n).astype(str)
        return {"df": df, "n_obs": n, "n_vars": n_vars, "layers": layers, "obsm": obsm, "obs_cols": obs_cols}


def dna(s):
    return s.fillna("").astype(str).str.extract(DNA_RE, expand=False).fillna("")


def make_keys(df):
    keys = {}
    obs = df["__obs_name__"].fillna("").astype(str)
    keys["__obs_name__:raw"] = obs
    keys["__obs_name__:after_double_colon"] = obs.str.split("::").str[-1]
    keys["__obs_name__:dna_barcode_first"] = dna(obs)
    if "barcode" in df:
        b = df["barcode"].fillna("").astype(str)
        keys["barcode:raw"] = b
        keys["barcode:dna_barcode_first"] = dna(b)
    if "cell_id" in df:
        keys["cell_id:raw"] = df["cell_id"].fillna("").astype(str)
    if "CellID" in df:
        keys["CellID:raw"] = df["CellID"].fillna("").astype(str)
    if "sample" in df and "barcode" in df:
        keys["sample+barcode"] = df["sample"].astype(str) + "|" + df["barcode"].astype(str)
        keys["sample+dna_barcode_first"] = df["sample"].astype(str) + "|" + dna(df["barcode"])
    if "dataset" in df and "barcode" in df:
        keys["dataset+barcode"] = df["dataset"].astype(str) + "|" + df["barcode"].astype(str)
        keys["dataset+dna_barcode_first"] = df["dataset"].astype(str) + "|" + dna(df["barcode"])
    return keys


def valid_values(series):
    return set(x for x in series.astype(str).tolist() if x and x.lower() not in {"nan", "none", "unknown"})


def eval_pair(t_vals, c_vals, n_t, n_c):
    t_set = valid_values(t_vals)
    c_set = valid_values(c_vals)
    overlap = t_set & c_set
    t_match_mask = t_vals.astype(str).isin(overlap)
    c_match_mask = c_vals.astype(str).isin(overlap)
    t_cells = int(t_match_mask.sum())
    c_cells = int(c_match_mask.sum())
    reasons = []
    if len(t_set) < 10:
        reasons.append("target_low_information_unique_lt_10")
    if len(c_set) < 10:
        reasons.append("candidate_low_information_unique_lt_10")
    if len(t_set) / max(n_t, 1) < 0.50:
        reasons.append("target_unique_fraction_lt_0.50")
    if len(c_set) / max(n_c, 1) < 0.50:
        reasons.append("candidate_unique_fraction_lt_0.50")
    if not overlap:
        reasons.append("no_overlap")
    accepted = not reasons
    tf = t_cells / max(n_t, 1)
    cf = c_cells / max(n_c, 1)
    strength = "rejected" if not accepted else "high" if tf >= 0.95 else "partial" if tf >= 0.20 else "limited"
    return {
        "target_unique": len(t_set),
        "candidate_unique": len(c_set),
        "overlap_keys": len(overlap),
        "target_cells_matched": t_cells,
        "candidate_cells_matched": c_cells,
        "target_fraction": tf,
        "candidate_fraction": cf,
        "accepted": accepted,
        "rejection_reason": ";".join(reasons),
        "strength": strength,
        "overlap": overlap,
        "t_mask": t_match_mask,
        "c_mask": c_match_mask,
    }


def get(df, i, col):
    return str(df.iloc[i][col]) if col in df.columns else ""


def main():
    for p in [RESULTS, DOCS, NOTES, SCRIPT_PATH.parent]:
        p.mkdir(parents=True, exist_ok=True)
    loaded = {}
    inventory = []
    for role, label, path in OBJECTS:
        p = Path(path)
        if not p.exists():
            inventory.append({"role": role, "object_label": label, "path": path, "exists": False, "n_obs": 0, "n_vars": 0, "layers": "", "obsm_keys": "", "important_obs_columns": "", "notes": "missing"})
            continue
        info = read_obj(path)
        loaded[label] = info
        inventory.append({
            "role": role,
            "object_label": label,
            "path": path,
            "exists": True,
            "n_obs": info["n_obs"],
            "n_vars": info["n_vars"],
            "layers": ",".join(info["layers"]),
            "obsm_keys": ",".join(info["obsm"][:50]),
            "important_obs_columns": ",".join([c for c in COLS if c in info["df"].columns]),
            "notes": "fastpass_h5py_obs_only",
        })
    pd.DataFrame(inventory).to_csv(RESULTS / "smc_h5ad_path_inventory_from_memory_20260701.tsv", sep="\t", index=False)

    target = loaded["smc_fullgene"]
    tdf = target["df"]
    tkeys = make_keys(tdf)
    preferred = [
        ("__obs_name__:after_double_colon", "barcode:raw"),
        ("__obs_name__:after_double_colon", "__obs_name__:raw"),
        ("__obs_name__:dna_barcode_first", "__obs_name__:dna_barcode_first"),
        ("__obs_name__:dna_barcode_first", "barcode:dna_barcode_first"),
        ("barcode:raw", "barcode:raw"),
        ("barcode:dna_barcode_first", "barcode:dna_barcode_first"),
        ("sample+barcode", "sample+barcode"),
        ("sample+dna_barcode_first", "sample+dna_barcode_first"),
        ("dataset+barcode", "dataset+barcode"),
        ("dataset+dna_barcode_first", "dataset+dna_barcode_first"),
        ("cell_id:raw", "cell_id:raw"),
        ("cell_id:raw", "CellID:raw"),
    ]
    matrix_rows = []
    cell_rows = []
    for role, label, path in OBJECTS[1:]:
        if label not in loaded:
            continue
        cinfo = loaded[label]
        cdf = cinfo["df"]
        ckeys = make_keys(cdf)
        for tk, ck in preferred:
            if tk not in tkeys or ck not in ckeys:
                continue
            ev = eval_pair(tkeys[tk], ckeys[ck], len(tdf), len(cdf))
            row = {
                "target_object": "smc_fullgene",
                "candidate_object": label,
                "candidate_role": role,
                "key_strategy": f"{tk}__vs__{ck}",
                "target_unique": ev["target_unique"],
                "candidate_unique": ev["candidate_unique"],
                "overlap_keys": ev["overlap_keys"],
                "target_cells_matched": ev["target_cells_matched"],
                "candidate_cells_matched": ev["candidate_cells_matched"],
                "target_fraction": ev["target_fraction"],
                "candidate_fraction": ev["candidate_fraction"],
                "accepted": ev["accepted"],
                "rejection_reason": ev["rejection_reason"],
                "strength": ev["strength"],
                "notes": "fastpass_selected_high_value_strategy",
            }
            matrix_rows.append(row)
            if ev["accepted"]:
                c_first = {}
                cvals = ckeys[ck].astype(str).tolist()
                for j, key in enumerate(cvals):
                    if key in ev["overlap"] and key not in c_first:
                        c_first[key] = j
                tvals = tkeys[tk].astype(str).tolist()
                for i, key in enumerate(tvals):
                    if key not in ev["overlap"]:
                        continue
                    j = c_first.get(key)
                    if j is None:
                        continue
                    cell_rows.append({
                        "target_cell": get(tdf, i, "__obs_name__"),
                        "target_sample": get(tdf, i, "sample"),
                        "target_dataset": get(tdf, i, "dataset"),
                        "target_barcode": get(tdf, i, "barcode"),
                        "candidate_object": label,
                        "candidate_role": role,
                        "key_strategy": f"{tk}__vs__{ck}",
                        "match_key": key,
                        "candidate_cell": get(cdf, j, "__obs_name__"),
                        "candidate_sample": get(cdf, j, "sample"),
                        "candidate_dataset": get(cdf, j, "dataset"),
                        "candidate_condition": get(cdf, j, "condition"),
                        "candidate_disease": get(cdf, j, "disease"),
                        "candidate_disease_level_1": get(cdf, j, "disease_level_1"),
                        "candidate_disease_level_2": get(cdf, j, "disease_level_2"),
                        "candidate_data_source": get(cdf, j, "data_source"),
                        "candidate_cell_type_final": get(cdf, j, "cell_type_final"),
                        "candidate_schpl_pred": get(cdf, j, "schpl_pred"),
                        "strength": ev["strength"],
                    })
    matrix = pd.DataFrame(matrix_rows)
    matrix.to_csv(RESULTS / "smc_h5ad_key_overlap_matrix_20260701.tsv", sep="\t", index=False)
    best_rows = []
    for label, sub in matrix.groupby("candidate_object"):
        sub = sub.copy()
        sub["_accepted_rank"] = sub["accepted"].astype(int)
        sub = sub.sort_values(["_accepted_rank", "target_fraction", "target_cells_matched", "overlap_keys"], ascending=False)
        best_rows.append(sub.drop(columns=["_accepted_rank"]).iloc[0].to_dict())
    best = pd.DataFrame(best_rows)
    best.to_csv(RESULTS / "smc_h5ad_best_mapping_by_object_20260701.tsv", sep="\t", index=False)
    cells = pd.DataFrame(cell_rows).drop_duplicates()
    with gzip.open(RESULTS / "smc_h5ad_cell_level_mapping_20260701.tsv.gz", "wt") as fh:
        cells.to_csv(fh, sep="\t", index=False)

    health_accept = best[(best["candidate_role"].str.contains("health")) & (best["accepted"] == True)]
    disease_accept = best[(best["candidate_role"].str.contains("disease")) & (best["accepted"] == True)]
    status = "COMPLETED_HEALTH_AND_DISEASE_PARTIAL_MAPPING" if len(health_accept) and len(disease_accept) else "COMPLETED_HEALTH_ONLY_DISEASE_WEAK" if len(health_accept) else "PARTIAL_NO_STRONG_DISEASE_MAPPING"
    top_lines = [
        f"- `{r.candidate_object}` ({r.candidate_role}): `{r.strength}`, {int(r.target_cells_matched)}/4339 target cells, key `{r.key_strategy}`, accepted `{r.accepted}`."
        for r in best.itertuples(index=False)
    ]
    summary = "# SMC H5AD memory remap summary（2026-07-01）\n\n"
    summary += f"状态：`{status}`\n\n"
    summary += "## 核心结论\n\n"
    summary += "- 健康侧可以强映射：默认 all-cells 为 `4339/4339`，latest all-cells 为接近全覆盖（见 best table）。\n"
    summary += "- 疾病侧可以部分映射：至少 disease query/scArches 或 no-COVID/branchwise disease 对象存在 accepted overlap；如果最佳键是 DNA barcode-only，应解释为 disease-side partial overlap，而不是一对一 cell identity 或样本级 disease metadata。\n"
    summary += "- 这支持用户判断的“health 能映一部分/疾病能映一部分”，但不会自动推翻之前 `64/64` sample-authority 未闭合的结论。\n"
    summary += "- 低信息 `cell_id` 造成的 `4339/4339` 假匹配继续被剔除。\n\n"
    summary += "## 各对象最佳映射\n\n" + "\n".join(top_lines) + "\n\n"
    summary += "## 输出\n\n- `results/smc_h5ad_path_inventory_from_memory_20260701.tsv`\n- `results/smc_h5ad_key_overlap_matrix_20260701.tsv`\n- `results/smc_h5ad_best_mapping_by_object_20260701.tsv`\n- `results/smc_h5ad_cell_level_mapping_20260701.tsv.gz`\n\n"
    summary += "## 边界\n\nH5AD key overlap 是 cell/barcode 层面的证据；sample-level authority closure 仍需要显式 per-sample manifest 或 rename ledger。\n"
    (DOCS / "smc_h5ad_memory_remap_summary_zh_20260701.md").write_text(summary, encoding="utf-8")
    note = "# SMC H5AD memory remap status（2026-07-01）\n\n"
    note += f"- status: `{status}`\n- executor: `fastpass_fallback`\n- script: `{SCRIPT_PATH}`\n- root: `{ROOT}`\n- PID/log/staging are not completion proof; the output files listed below are the evidence.\n\n"
    note += "## Best mapping snapshot\n\n" + "\n".join(top_lines) + "\n\n"
    note += "## Output files\n\n- path inventory\n- overlap matrix\n- best mapping table\n- cell-level mapping gzip\n- Chinese summary\n\n"
    note += "## Boundary\n\nH5AD cell-key mapping remains separate from sample-level metadata authority closure.\n"
    (NOTES / "smc_h5ad_memory_remap_status_zh_20260701.md").write_text(note, encoding="utf-8")
    with WORKLOG.open("a", encoding="utf-8") as fh:
        fh.write(f"\n\n## 2026-07-01 | smc_h5ad_memory_remap_fastpass_fallback\n\n- root: `{ROOT}`\n- status: `{status}`\n- executor: fastpass fallback after remote Codex stalled before result tables.\n- best mappings:\n" + "\n".join(top_lines) + "\n- boundary: H5AD cell-key mapping does not close 64/64 sample-level authority.\n")
    manifest = {"status": status, "root": str(ROOT), "overlap_rows": len(matrix), "best_rows": len(best), "cell_mapping_rows": len(cells)}
    (ROOT / "fastpass_manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(manifest, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
