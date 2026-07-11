#!/usr/bin/env python3
from __future__ import annotations

import gzip
import json
import re
from pathlib import Path

import h5py
import pandas as pd

ROOT = Path("/home/h2048/docs/experiments/airway_smc_scfair_standardized_remap_20260704")
RESULTS = ROOT / "results"
SIDECARS = ROOT / "sidecars"
DOCS = ROOT / "docs"
NOTES = ROOT / "session_notes"
PRE = ROOT / "preflight"
LOGS = ROOT / "logs"
SCRIPT_PATH = Path("/home/h2048/script/py/20260704/run_smc_scfair_standardized_remap_20260704.py")
WORKLOG = Path("/home/h2048/docs/experiments/WORKLOG-20260704.md")

OBJECTS = [
    {
        "role": "target",
        "label": "smc_fullgene",
        "path": "/home/h2048/data/R/0414/stromal_smc_tissue_comparison_v1_1_1_neuronlike_20260414/stromal_smc_tissue_comparison_final_fullgene.h5ad",
        "authority_class": "healthy_mainline_target",
    },
    {
        "role": "health",
        "label": "healthy_allcells_default",
        "path": "/home/h2048/data/py/20260319/allcells_combined_scanvi/allcells_combined_20260319_v1_10_L1.h5ad",
        "authority_class": "healthy_allcells",
    },
    {
        "role": "health",
        "label": "healthy_allcells_latest",
        "path": "/home/h2048/data/coredata0524/coredata0524_allcells_scanvi_l1_20260524.h5ad",
        "authority_class": "healthy_allcells_latest_coredata",
    },
    {
        "role": "disease",
        "label": "disease_all_query_mapped_0127",
        "path": "/home/h2048/data/py/0127/scarches_mapping_FIXED_v1_2/query_mapped_to_reference.h5ad",
        "authority_class": "disease_query_scarches",
    },
    {
        "role": "disease_query_subset",
        "label": "disease_nocovid_smc_query_subset_0523",
        "path": "/home/h2048/data/py/0523/full_nocovid_20260523/scarches_mapping_FIXED_v1_2_subsets_nocovid_20260523/smc_cells.h5ad",
        "authority_class": "disease_query_subset_not_final_atlas",
    },
    {
        "role": "disease_fallback",
        "label": "disease_stromal_branchwise_all_0406",
        "path": "/home/h2048/data/py/0406/stromal_schpl_v1_1_branchwise/adata_stromal_query_schpl_v1_1_branchwise.h5ad",
        "authority_class": "older_branchwise_fallback",
    },
    {
        "role": "disease_fallback",
        "label": "disease_stromal_branchwise_smc_0406",
        "path": "/home/h2048/data/py/0406/stromal_schpl_v1_1_branchwise/branch_h5ad/adata_stromal_query_schpl_smc_v1_1_branchwise.h5ad",
        "authority_class": "older_branchwise_smc_fallback",
    },
]

RAW_COLS = [
    "barcode", "cell_id", "CellID", "observation_joinid", "sample", "orig.ident",
    "dataset", "study", "donor_id", "tissue", "tissue_type", "tissue_level_2",
    "tissue_level_3", "condition", "disease", "disease_level_1", "disease_leve_1",
    "disease_level_2", "status", "Group", "lung_condition", "COVID_status",
    "data_source", "cell_type", "cell_type_L1", "cell_type_L2", "cell_type_L3",
    "cell_type_final_l1", "cell_type_scanvi_pred", "cell_type_final",
    "cell_type_mapped", "cell_type_scarches_final", "Cell_type_annotation_level1",
    "Cell_type_annotation_level2", "Cell_type_annotation_level3", "schpl_pred",
    "schpl_rejected", "schpl_branch", "reference_branch",
]

DNA_RE = re.compile(r"([ACGTN]{10,16}(?:-[0-9]+)?)", re.I)
MISSING = {"", "na", "nan", "none", "null", "unknown", "not available", "n/a"}


def ensure_dirs() -> None:
    for p in [ROOT, RESULTS, SIDECARS, DOCS, NOTES, PRE, LOGS, SCRIPT_PATH.parent]:
        p.mkdir(parents=True, exist_ok=True)


def decode(vals) -> pd.Series:
    out = []
    for v in vals:
        if isinstance(v, bytes):
            out.append(v.decode("utf-8", "replace"))
        else:
            out.append(str(v))
    return pd.Series(out, dtype="string")


def read_col(obs, col: str, n: int) -> pd.Series:
    if col not in obs:
        return pd.Series([""] * n, dtype="string")
    obj = obs[col]
    try:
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
    except Exception:
        pass
    return pd.Series([""] * n, dtype="string")


def read_obj(path: str) -> dict:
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
        df = pd.DataFrame({"raw_obs_name": idx.astype(str)})
        for col in RAW_COLS:
            if col in obs:
                df[col] = read_col(obs, col, n).astype(str)
        return {"df": df, "n_obs": n, "n_vars": n_vars, "layers": layers, "obsm": obsm, "obs_cols": obs_cols}


def first_nonmissing(df: pd.DataFrame, cols: list[str], default: str = "") -> pd.Series:
    out = pd.Series([default] * len(df), dtype="string")
    used = pd.Series([""] * len(df), dtype="string")
    for col in cols:
        if col not in df:
            continue
        s = df[col].fillna("").astype(str)
        mask = out.astype(str).str.lower().isin(MISSING) | (out.astype(str) == "")
        good = ~s.str.lower().isin(MISSING)
        take = mask & good
        out.loc[take] = s.loc[take]
        used.loc[take] = col
    return out.fillna(default).astype(str), used.fillna("").astype(str)


def dna(series: pd.Series) -> pd.Series:
    return series.fillna("").astype(str).str.extract(DNA_RE, expand=False).fillna("").astype(str)


def strip_double_colon(series: pd.Series) -> pd.Series:
    return series.fillna("").astype(str).str.split("::").str[-1].astype(str)


def canonical_disease(series: pd.Series, object_role: str) -> pd.Series:
    s = series.fillna("").astype(str).str.strip()
    missing = s.str.lower().isin(MISSING)
    out = s.copy()
    if "disease" in object_role:
        out.loc[missing] = "healthy"
    else:
        out.loc[missing] = "Healthy-source"
    return out


def standardize_object(meta: dict, info: dict) -> pd.DataFrame:
    df = info["df"].copy()
    out = pd.DataFrame()
    out["object_label"] = meta["label"]
    out["object_role"] = meta["role"]
    out["authority_class"] = meta["authority_class"]
    out["source_path"] = meta["path"]
    out["raw_obs_name"] = df["raw_obs_name"].astype(str)
    out["scfair_obs_suffix"] = strip_double_colon(df["raw_obs_name"])
    raw_barcode, barcode_source = first_nonmissing(df, ["barcode", "cell_id", "CellID", "raw_obs_name"])
    out["scfair_barcode_raw"] = raw_barcode
    out["scfair_dna_barcode"] = dna(raw_barcode.where(raw_barcode != "", df["raw_obs_name"]))
    out["scfair_barcode_source_column"] = barcode_source
    sample, sample_source = first_nonmissing(df, ["sample", "orig.ident", "donor_id", "gsm_id", "GEO"])
    dataset, dataset_source = first_nonmissing(df, ["dataset", "study", "data_source"])
    out["scfair_sample_id"] = sample
    out["scfair_dataset_id"] = dataset
    out["scfair_sample_source_column"] = sample_source
    out["scfair_dataset_source_column"] = dataset_source
    tissue, tissue_source = first_nonmissing(df, ["tissue", "tissue_type", "tissue_level_2", "tissue_level_3"])
    out["scfair_tissue"] = tissue
    out["scfair_tissue_source_column"] = tissue_source
    dis, dis_source = first_nonmissing(
        df,
        ["disease_level_1", "disease_leve_1", "disease", "condition", "lung_condition", "status", "Group", "COVID_status"],
    )
    out["scfair_disease_raw"] = dis
    out["scfair_disease_source_column"] = dis_source
    out["scfair_disease_level_1_standard"] = canonical_disease(dis, meta["role"])
    dis2, dis2_source = first_nonmissing(df, ["disease_level_2", "condition", "disease"])
    out["scfair_disease_level_2_standard"] = canonical_disease(dis2, meta["role"])
    out["scfair_disease_level_2_source_column"] = dis2_source
    l1, l1_src = first_nonmissing(df, ["cell_type_L1", "cell_type_final_l1", "Cell_type_annotation_level1", "data_source"])
    l2, l2_src = first_nonmissing(df, ["cell_type_L2", "Cell_type_annotation_level2", "cell_type_mapped", "cell_type_final", "cell_type_scarches_final", "schpl_pred"])
    l3, l3_src = first_nonmissing(df, ["cell_type_L3", "cell_type_scanvi_pred", "Cell_type_annotation_level3", "cell_type_final", "cell_type_mapped", "cell_type_scarches_final", "schpl_pred"])
    out["scfair_L1"] = l1
    out["scfair_L2"] = l2
    out["scfair_L3"] = l3
    out["scfair_L1_source_column"] = l1_src
    out["scfair_L2_source_column"] = l2_src
    out["scfair_L3_source_column"] = l3_src
    out["scfair_cell_key_suffix"] = out["scfair_obs_suffix"]
    out["scfair_cell_key_dataset_dna"] = out["scfair_dataset_id"].astype(str) + "|" + out["scfair_dna_barcode"].astype(str)
    out["scfair_cell_key_sample_dna"] = out["scfair_sample_id"].astype(str) + "|" + out["scfair_dna_barcode"].astype(str)
    return out


def valset(s: pd.Series) -> set[str]:
    return set(x for x in s.astype(str).tolist() if x and x.lower() not in MISSING and not x.endswith("|"))


def eval_keys(target: pd.DataFrame, cand: pd.DataFrame, tkey: str, ckey: str) -> dict:
    tv = target[tkey].astype(str)
    cv = cand[ckey].astype(str)
    ts = valset(tv)
    cs = valset(cv)
    ov = ts & cs
    tmask = tv.isin(ov)
    cmask = cv.isin(ov)
    reasons = []
    if len(ts) < 10:
        reasons.append("target_low_information_unique_lt_10")
    if len(cs) < 10:
        reasons.append("candidate_low_information_unique_lt_10")
    if len(ts) / max(len(target), 1) < 0.50:
        reasons.append("target_unique_fraction_lt_0.50")
    if len(cs) / max(len(cand), 1) < 0.50:
        reasons.append("candidate_unique_fraction_lt_0.50")
    if not ov:
        reasons.append("no_overlap")
    accepted = not reasons
    tf = int(tmask.sum()) / max(len(target), 1)
    cf = int(cmask.sum()) / max(len(cand), 1)
    strength = "rejected" if not accepted else "high" if tf >= 0.95 else "partial" if tf >= 0.20 else "limited"
    return {
        "target_unique": len(ts),
        "candidate_unique": len(cs),
        "overlap_keys": len(ov),
        "target_cells_matched": int(tmask.sum()),
        "candidate_cells_matched": int(cmask.sum()),
        "target_fraction": tf,
        "candidate_fraction": cf,
        "accepted": accepted,
        "rejection_reason": ";".join(reasons),
        "strength": strength,
        "overlap": ov,
    }


def write_gzip_tsv(df: pd.DataFrame, path: Path) -> None:
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        df.to_csv(fh, sep="\t", index=False)


def main() -> None:
    ensure_dirs()
    inventory = []
    sidecar_profiles = []
    loaded = {}
    preflight_lines = []
    for obj in OBJECTS:
        p = Path(obj["path"])
        exists = p.exists()
        preflight_lines.append(f"{'OK' if exists else 'MISSING'}\t{p.stat().st_size if exists else 0}\t{obj['label']}\t{obj['path']}")
        if not exists:
            inventory.append({**obj, "exists": False, "n_obs": 0, "n_vars": 0, "layers": "", "obsm_keys": "", "obs_columns": ""})
            continue
        info = read_obj(obj["path"])
        std = standardize_object(obj, info)
        loaded[obj["label"]] = std
        write_gzip_tsv(std, SIDECARS / f"{obj['label']}.scfair_standardized_obs_20260704.tsv.gz")
        inventory.append({
            "role": obj["role"],
            "object_label": obj["label"],
            "path": obj["path"],
            "authority_class": obj["authority_class"],
            "exists": True,
            "n_obs": info["n_obs"],
            "n_vars": info["n_vars"],
            "layers": ",".join(info["layers"]),
            "obsm_keys": ",".join(info["obsm"][:50]),
            "obs_columns": ",".join(info["obs_cols"][:200]),
        })
        for field in [
            "scfair_sample_id", "scfair_dataset_id", "scfair_dna_barcode",
            "scfair_disease_level_1_standard", "scfair_L1", "scfair_L2", "scfair_L3",
        ]:
            sidecar_profiles.append({
                "object_label": obj["label"],
                "field": field,
                "n_rows": len(std),
                "n_nonmissing": int(~std[field].astype(str).str.lower().isin(MISSING).sum()) if False else int((~std[field].astype(str).str.lower().isin(MISSING)).sum()),
                "n_unique": int(std[field].astype(str).nunique(dropna=False)),
                "top_values": ";".join([f"{k}:{v}" for k, v in std[field].astype(str).value_counts(dropna=False).head(8).items()]),
            })
    (PRE / "scfair_standardized_h5ad_preflight_20260704.txt").write_text("\n".join(preflight_lines) + "\n", encoding="utf-8")
    inv_df = pd.DataFrame(inventory)
    inv_df.to_csv(RESULTS / "scfair_h5ad_standardization_inventory_20260704.tsv", sep="\t", index=False)
    prof_df = pd.DataFrame(sidecar_profiles)
    prof_df.to_csv(RESULTS / "scfair_field_coverage_profiles_20260704.tsv", sep="\t", index=False)

    target = loaded["smc_fullgene"]
    strategies = [
        ("scfair_cell_key_suffix", "scfair_barcode_raw", "suffix_to_raw_barcode"),
        ("scfair_cell_key_suffix", "scfair_cell_key_suffix", "suffix_to_suffix"),
        ("scfair_dna_barcode", "scfair_dna_barcode", "dna_barcode"),
        ("scfair_cell_key_dataset_dna", "scfair_cell_key_dataset_dna", "dataset_dna"),
        ("scfair_cell_key_sample_dna", "scfair_cell_key_sample_dna", "sample_dna"),
    ]
    matrix_rows = []
    cell_rows = []
    for obj in OBJECTS[1:]:
        label = obj["label"]
        cand = loaded[label]
        for tkey, ckey, strategy in strategies:
            ev = eval_keys(target, cand, tkey, ckey)
            matrix_rows.append({
                "target_object": "smc_fullgene",
                "candidate_object": label,
                "candidate_role": obj["role"],
                "strategy": strategy,
                "target_key": tkey,
                "candidate_key": ckey,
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
                "notes": "scfair_standardized_key_strategy",
            })
            if ev["accepted"]:
                cv = cand[ckey].astype(str).tolist()
                first = {}
                for j, key in enumerate(cv):
                    if key in ev["overlap"] and key not in first:
                        first[key] = j
                tv = target[tkey].astype(str).tolist()
                for i, key in enumerate(tv):
                    if key not in ev["overlap"]:
                        continue
                    j = first.get(key)
                    if j is None:
                        continue
                    cell_rows.append({
                        "target_cell": target.iloc[i]["raw_obs_name"],
                        "target_sample": target.iloc[i]["scfair_sample_id"],
                        "target_dataset": target.iloc[i]["scfair_dataset_id"],
                        "target_dna_barcode": target.iloc[i]["scfair_dna_barcode"],
                        "candidate_object": label,
                        "candidate_role": obj["role"],
                        "strategy": strategy,
                        "match_key": key,
                        "candidate_cell": cand.iloc[j]["raw_obs_name"],
                        "candidate_sample": cand.iloc[j]["scfair_sample_id"],
                        "candidate_dataset": cand.iloc[j]["scfair_dataset_id"],
                        "candidate_disease_level_1_standard": cand.iloc[j]["scfair_disease_level_1_standard"],
                        "candidate_disease_raw": cand.iloc[j]["scfair_disease_raw"],
                        "candidate_L1": cand.iloc[j]["scfair_L1"],
                        "candidate_L2": cand.iloc[j]["scfair_L2"],
                        "candidate_L3": cand.iloc[j]["scfair_L3"],
                        "strength": ev["strength"],
                    })
    matrix = pd.DataFrame(matrix_rows)
    matrix.to_csv(RESULTS / "scfair_standardized_overlap_matrix_20260704.tsv", sep="\t", index=False)
    best_rows = []
    for label, sub in matrix.groupby("candidate_object"):
        sub = sub.copy()
        sub["_rank_accept"] = sub["accepted"].astype(int)
        sub = sub.sort_values(["_rank_accept", "target_fraction", "target_cells_matched", "overlap_keys"], ascending=False)
        best_rows.append(sub.drop(columns=["_rank_accept"]).iloc[0].to_dict())
    best = pd.DataFrame(best_rows)
    best.to_csv(RESULTS / "scfair_standardized_best_mapping_by_object_20260704.tsv", sep="\t", index=False)
    cell_df = pd.DataFrame(cell_rows).drop_duplicates()
    write_gzip_tsv(cell_df, RESULTS / "scfair_standardized_cell_level_mapping_20260704.tsv.gz")

    sample_profiles = []
    for label, std in loaded.items():
        group = std.groupby(["scfair_dataset_id", "scfair_sample_id", "scfair_disease_level_1_standard"], dropna=False).size().reset_index(name="n_cells")
        group.insert(0, "object_label", label)
        sample_profiles.append(group)
    pd.concat(sample_profiles, ignore_index=True).to_csv(RESULTS / "scfair_standardized_sample_profiles_20260704.tsv", sep="\t", index=False)

    health_accept = best[(best["candidate_role"].str.contains("health")) & (best["accepted"] == True)]
    disease_accept = best[(best["candidate_role"].str.contains("disease")) & (best["accepted"] == True)]
    status = "COMPLETED_SCFAIR_STANDARDIZED_HEALTH_AND_DISEASE_PARTIAL_MAPPING" if len(health_accept) and len(disease_accept) else "COMPLETED_SCFAIR_STANDARDIZED_HEALTH_ONLY" if len(health_accept) else "PARTIAL_SCFAIR_STANDARDIZED_NO_STRONG_MAPPING"
    top_lines = [
        f"- `{r.candidate_object}` ({r.candidate_role}): `{r.strength}`, {int(r.target_cells_matched)}/4339 target cells, strategy `{r.strategy}`, accepted `{r.accepted}`."
        for r in best.itertuples(index=False)
    ]
    summary = "# SMC scFAIR standardized remap summary（2026-07-04）\n\n"
    summary += f"状态：`{status}`\n\n"
    summary += "## scFAIR 标准化口径\n\n"
    summary += "- 每个对象均生成 sidecar，而不是改写原始 H5AD。\n"
    summary += "- 标准字段包括 `scfair_sample_id`, `scfair_dataset_id`, `scfair_dna_barcode`, `scfair_disease_level_1_standard`, `scfair_L1/L2/L3` 及来源列。\n"
    summary += "- disease authority 对象中空白/Unknown disease 统一为 `healthy`；非 disease authority 的缺失 disease 仅标为 `Healthy-source`。\n"
    summary += "- 映射优先使用 scFAIR 标准键，并继续排除低信息假匹配。\n\n"
    summary += "## 标准化后最佳映射\n\n" + "\n".join(top_lines) + "\n\n"
    summary += "## 解释\n\n"
    summary += "- 若健康对象仍为 high，说明 scFAIR 标准化没有破坏原来的强健康映射。\n"
    summary += "- 若 disease 对象为 limited/partial accepted，说明 disease 侧仍只能作为部分 overlap 证据，而不能升级为 sample-level authority closure。\n"
    summary += "- 若 no-COVID SMC 或 branchwise fallback 被拒绝，通常是 candidate unique fraction 低或 key space 不足，不能硬解释成强映射。\n\n"
    summary += "## 输出文件\n\n"
    summary += "- `results/scfair_h5ad_standardization_inventory_20260704.tsv`\n"
    summary += "- `results/scfair_field_coverage_profiles_20260704.tsv`\n"
    summary += "- `sidecars/*.scfair_standardized_obs_20260704.tsv.gz`\n"
    summary += "- `results/scfair_standardized_overlap_matrix_20260704.tsv`\n"
    summary += "- `results/scfair_standardized_best_mapping_by_object_20260704.tsv`\n"
    summary += "- `results/scfair_standardized_cell_level_mapping_20260704.tsv.gz`\n"
    summary += "- `results/scfair_standardized_sample_profiles_20260704.tsv`\n"
    (DOCS / "smc_scfair_standardized_remap_summary_zh_20260704.md").write_text(summary, encoding="utf-8")

    status_note = "# SMC scFAIR standardized remap status（2026-07-04）\n\n"
    status_note += f"- status: `{status}`\n"
    status_note += f"- executor: `python3_h5py_scfair_fastpass`\n- root: `{ROOT}`\n- script: `{SCRIPT_PATH}`\n"
    status_note += "- PID/log/staging are not completion proof; output files and manifest are the evidence.\n\n"
    status_note += "## Best mapping snapshot\n\n" + "\n".join(top_lines) + "\n\n"
    status_note += "## Evidence boundary\n\nH5AD/scFAIR standardized key mapping remains separate from 64/64 sample-level authority metadata closure.\n"
    (NOTES / "smc_scfair_standardized_remap_status_zh_20260704.md").write_text(status_note, encoding="utf-8")

    manifest = {
        "status": status,
        "root": str(ROOT),
        "n_objects": len(inv_df),
        "n_overlap_rows": len(matrix),
        "n_best_rows": len(best),
        "n_cell_mapping_rows": len(cell_df),
        "outputs": {
            "inventory": str(RESULTS / "scfair_h5ad_standardization_inventory_20260704.tsv"),
            "field_coverage": str(RESULTS / "scfair_field_coverage_profiles_20260704.tsv"),
            "best_mapping": str(RESULTS / "scfair_standardized_best_mapping_by_object_20260704.tsv"),
            "summary": str(DOCS / "smc_scfair_standardized_remap_summary_zh_20260704.md"),
            "status_note": str(NOTES / "smc_scfair_standardized_remap_status_zh_20260704.md"),
        },
    }
    (ROOT / "scfair_standardized_remap_manifest_20260704.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    with WORKLOG.open("a", encoding="utf-8") as fh:
        fh.write("\n\n## 2026-07-04 | smc_scfair_standardized_remap\n\n")
        fh.write(f"- root: `{ROOT}`\n- status: `{status}`\n- executor: python3/h5py scFAIR fastpass, read-only over H5AD obs.\n")
        fh.write("- best mappings:\n" + "\n".join(top_lines) + "\n")
        fh.write("- boundary: scFAIR-standardized H5AD mapping does not close 64/64 sample-level authority metadata.\n")
    print(json.dumps(manifest, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
