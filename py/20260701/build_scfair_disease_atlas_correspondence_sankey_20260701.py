#!/usr/bin/env python3
from __future__ import annotations

import gzip
import importlib.util
import json
import re
from pathlib import Path
from typing import Any

import h5py
import pandas as pd


LANE_ROOT = Path("/home/h2048/docs/experiments/scfair_disease_atlas_correspondence_sankey_20260701")
CORE_ROOT = Path("/home/h2048/docs/experiments/scfair_core_h5ad_maintenance_20260701")
RESULTS_DIR = LANE_ROOT / "results"
DOCS_DIR = LANE_ROOT / "docs"
VIZ_DIR = LANE_ROOT / "visualization_inputs"

SOURCE_INDEX = RESULTS_DIR / "coredata_h5ad_index_20260701.tsv"
CORE_INVENTORY = CORE_ROOT / "results/core_h5ad_inventory_scfair_20260701.tsv"
CORE_FIELD_COVERAGE = CORE_ROOT / "results/core_h5ad_scfair_field_coverage_20260701.tsv"
SIDEcar_DIR = CORE_ROOT / "sidecars"
AUDIT_SCRIPT = CORE_ROOT / "incoming/scfair_h5ad_audit.py"

OUT_SOURCE_INDEX = RESULTS_DIR / "cell_correspondence_source_index_20260701.tsv"
OUT_CANDIDATES = RESULTS_DIR / "disease_atlas_candidate_inventory_20260701.tsv"
OUT_STD = RESULTS_DIR / "disease_level_1_standardization_by_object_20260701.tsv"
OUT_STD_COUNTS = RESULTS_DIR / "disease_level_1_standard_counts_20260701.tsv"
OUT_EDGES = RESULTS_DIR / "cell_correspondence_edges_20260701.tsv"
OUT_CELL_LEVEL = RESULTS_DIR / "cell_level_correspondence_all_20260701.tsv.gz"
OUT_CELL_MANIFEST = RESULTS_DIR / "cell_level_correspondence_manifest_20260701.tsv"
OUT_SANK_DISEASE = VIZ_DIR / "sankey_edges_disease_atlas_disease_L1_L2_L3_20260701.tsv"
OUT_SANK_SOURCE = VIZ_DIR / "sankey_edges_disease_atlas_source_disease_L1_L2_L3_20260701.tsv"
OUT_SANK_DATASET = VIZ_DIR / "sankey_edges_disease_atlas_dataset_sample_disease_L1_20260701.tsv"
OUT_REFERENCE = DOCS_DIR / "scfair_disease_atlas_unified_maintenance_reference_zh_20260701.md"


BLANK_TO_HEALTHY = {"", "na", "nan", "none", "null", "n/a", "missing", "unknown"}
HEALTHY_LIKE = {"healthy", "health", "control", "normal"}
UNINFORMATIVE = BLANK_TO_HEALTHY | {
    "unassigned",
    "undefined",
    "other",
    "others",
    "not available",
}

L1_PATTERNS: list[tuple[str, str]] = [
    (r"^epi$", "Epithelial"),
    (r"epithel|basal|secretory|goblet|ciliated|club|ionocyte|tuft|alveolar|at1|at2|krt|muc", "Epithelial"),
    (r"^b$", "B/Plasma"),
    (r"\bb[ /_-]?cell|plasma|plasmablast|bmem|bnaive|memory[_ -]?b|igh|cd79", "B/Plasma"),
    (r"^t$", "T/NK/ILC"),
    (r"\bt[ /_-]?cell|t/nk|nk|ilc|cd4|cd8|nkt|mait|gd[ _-]?t|gamma", "T/NK/ILC"),
    (r"^macro$", "Myeloid"),
    (r"myeloid|monocyte|macrophage|dendritic|\bdc\b|mast|neutrophil|basophil", "Myeloid"),
    (r"endothel|\bec\b|vascular|blood vessel|lymphatic", "Endothelial"),
    (r"fibro|stromal|mesenchym|matrix|adventitial", "Fibroblast/Stromal"),
    (r"smooth|smc|muscle|pericyte|perivascular", "SMC/Pericyte"),
]

L2_PATTERNS: list[tuple[str, str]] = [
    (r"basal|suprabasal", "Basal epithelial"),
    (r"secretory|club|serous|mucous|muc5|bpifa|scgb", "Secretory epithelial"),
    (r"goblet", "Goblet epithelial"),
    (r"ciliated|deuterosomal|foxj1|tppp3", "Ciliated epithelial"),
    (r"alveolar|at1|at2", "Alveolar epithelial"),
    (r"ionocyte|tuft|rare", "Rare epithelial"),
    (r"plasma|plasmablast", "Plasma cell"),
    (r"\bb[ /_-]?cell|bmem|bnaive|memory[_ -]?b", "B cell"),
    (r"cd4", "CD4 T"),
    (r"cd8", "CD8 T"),
    (r"\bnk\b|ilc|nkt|mait|gd[ _-]?t|gamma", "NK/ILC-like"),
    (r"macrophage|alveolar macrophage", "Macrophage"),
    (r"monocyte", "Monocyte"),
    (r"dendritic|\bdc\b", "Dendritic cell"),
    (r"mast", "Mast cell"),
    (r"neutrophil", "Neutrophil"),
    (r"lymphatic", "Lymphatic endothelial"),
    (r"endothel|\bec\b|vascular|blood vessel", "Vascular endothelial"),
    (r"fibro|matrix|adventitial", "Fibroblast"),
    (r"smooth|smc|muscle", "Smooth muscle"),
    (r"pericyte|perivascular", "Pericyte/perivascular"),
]

L1_PRIORITY = [
    "cell_type_final_l1",
    "cell_type_L1",
    "cell_type_l1",
    "Cell_type_annotation_level1",
    "original_ann_level_1",
    "ann_level_1",
    "Annotation",
    "cell_ann_me",
    "cell_type",
]
L2_PRIORITY = [
    "cell_type_final_l2",
    "cell_type_L2",
    "cell_type_l2",
    "Cell_type_annotation_level2",
    "original_ann_level_2",
    "ann_level_2",
    "Annotation",
    "cell_ann_me",
    "cell_type",
]
L3_PRIORITY = [
    "cell_type_final_l3",
    "cell_type_L3",
    "cell_type_l3",
    "Cell_type_annotation_level3",
    "cell_type_L3_curated",
    "original_ann_level_3",
    "ann_level_3",
    "ann_finest_level",
    "cell_type",
    "Annotation",
    "cell_ann_me",
]


def load_audit_module():
    spec = importlib.util.spec_from_file_location("scfair_h5ad_audit", AUDIT_SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    assert spec and spec.loader
    spec.loader.exec_module(mod)
    return mod


AUDIT = load_audit_module()


def clean_text(value: object, default: str = "") -> str:
    if value is None or pd.isna(value):
        return default
    text = str(value).strip()
    return text if text else default


def lower_clean(value: object) -> str:
    return clean_text(value).lower()


def informative(value: object) -> bool:
    return lower_clean(value) not in UNINFORMATIVE


def first_present(columns: list[str], available: set[str]) -> str:
    for column in columns:
        if column in available:
            return column
    return ""


def first_nonempty(row: pd.Series, columns: list[str], default: str = "Unknown") -> tuple[str, str]:
    for column in columns:
        if column not in row.index:
            continue
        value = clean_text(row[column], "Unknown")
        if informative(value):
            return value, column
    return default, "fallback"


def match_patterns(text: str, patterns: list[tuple[str, str]], default: str) -> str:
    lowered = clean_text(text).lower().replace("_", " ")
    for pattern, label in patterns:
        if re.search(pattern, lowered, flags=re.IGNORECASE):
            return label
    return default


def standardize_l1(row: pd.Series) -> tuple[str, str]:
    raw, source = first_nonempty(row, L1_PRIORITY)
    label = match_patterns(raw, L1_PATTERNS, raw)
    if not informative(label):
        label = "Unknown/Unresolved"
    return label, source


def standardize_l2(row: pd.Series, l1_label: str) -> tuple[str, str]:
    raw, source = first_nonempty(row, L2_PRIORITY)
    label = match_patterns(raw, L2_PATTERNS, raw)
    if not informative(label):
        label = f"{l1_label} unresolved"
    return label, source


def standardize_l3(row: pd.Series, l2_label: str) -> tuple[str, str]:
    raw, source = first_nonempty(row, L3_PRIORITY)
    label = raw if informative(raw) else f"{l2_label} unresolved"
    return label, source


def standardize_l1_value(value: object) -> str:
    raw = clean_text(value, "Unknown")
    label = match_patterns(raw, L1_PATTERNS, raw)
    return label if informative(label) else "Unknown/Unresolved"


def standardize_l2_value(value: object, l1_label: str) -> str:
    raw = clean_text(value, "Unknown")
    label = match_patterns(raw, L2_PATTERNS, raw)
    return label if informative(label) else f"{l1_label} unresolved"


def standardize_l3_value(value: object, l2_label: str) -> str:
    raw = clean_text(value, "Unknown")
    return raw if informative(raw) else f"{l2_label} unresolved"


def standardize_disease_level_1(raw_value: object) -> tuple[str, str]:
    raw = clean_text(raw_value)
    lowered = raw.lower()
    if lowered in BLANK_TO_HEALTHY:
        return "healthy", "filled_empty_or_unknown_to_healthy"
    if lowered in HEALTHY_LIKE:
        return "healthy", "normalized_explicit_healthy"
    return raw, "passthrough"


def read_obs_columns(h5ad_path: Path, columns: list[str]) -> pd.DataFrame:
    data: dict[str, pd.Series] = {}
    with h5py.File(h5ad_path, "r") as handle:
        obs = handle["obs"]
        obs_name_series = AUDIT.read_h5ad_series(obs["_index"], "_index")
        data["obs_name"] = pd.Series([clean_text(x, "") for x in obs_name_series.astype(object).tolist()])
        n_obs = len(data["obs_name"])
        for column in columns:
            if column in obs:
                raw_series = AUDIT.read_h5ad_series(obs[column], column)
                data[column] = pd.Series([clean_text(x, "") for x in raw_series.astype(object).tolist()])
            else:
                data[column] = pd.Series([""] * n_obs)
    return pd.DataFrame(data)


def read_obs_columns_available(h5ad_path: Path) -> set[str]:
    with h5py.File(h5ad_path, "r") as handle:
        return set(handle["obs"].keys())


def sidecar_by_path() -> tuple[dict[str, dict[str, Any]], dict[str, dict[str, Any]]]:
    by_path: dict[str, dict[str, Any]] = {}
    by_object: dict[str, dict[str, Any]] = {}
    for path in SIDEcar_DIR.glob("*.json"):
        data = json.loads(path.read_text())
        by_path[str(data.get("remote_path", ""))] = data
        by_object[str(data.get("object_id", ""))] = data
    return by_path, by_object


def build_source_validation_rows(
    source_index_df: pd.DataFrame,
    coverage_df: pd.DataFrame,
    sidecars_path: dict[str, dict[str, Any]],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    coverage_objects = set(coverage_df["object_id"].astype(str).unique())
    rows: list[dict[str, Any]] = []
    validated_rows: list[dict[str, Any]] = []

    for _, row in source_index_df.iterrows():
        h5ad_path = str(row["h5ad_path"])
        object_id = str(row.get("object_id", ""))
        sidecar = sidecars_path.get(h5ad_path, {})
        object_id = object_id or str(sidecar.get("object_id", "")) or Path(h5ad_path).stem
        has_d1_flag = str(row.get("has_disease_level_1", "")).strip().lower() == "true"
        available_cols = set(str(row.get("disease_columns_present", "")).split(";")) | set(
            str(row.get("annotation_columns_present", "")).split(";")
        )
        explicit_d1_raw = ""
        for candidate in ["disease_level_1", "disease_leve_1"]:
            if candidate in available_cols:
                explicit_d1_raw = candidate
                break

        in_core_registry = object_id in coverage_objects or bool(sidecar)
        validation = "validated_reuse"
        reasons: list[str] = []
        if not in_core_registry and "whole_atlas" not in str(row.get("candidate_role", "")):
            validation = "needs_review_outside_core_registry"
            reasons.append("outside_core_registry")
        if has_d1_flag and not explicit_d1_raw:
            validation = "refresh_recommended"
            reasons.append("has_d1_true_but_raw_columns_missing")

        rows.append(
            {
                "object_id": object_id,
                "h5ad_path": h5ad_path,
                "candidate_role": str(row.get("candidate_role", "")),
                "root_class": str(row.get("root_class", "")),
                "has_disease_level_1": has_d1_flag,
                "has_disease_level_2": str(row.get("has_disease_level_2", "")).strip().lower() == "true",
                "disease_columns_present": str(row.get("disease_columns_present", "")),
                "annotation_columns_present": str(row.get("annotation_columns_present", "")),
                "explicit_d1_raw_column_detected": explicit_d1_raw,
                "in_core_registry": in_core_registry,
                "validation_status": validation,
                "validation_reasons": ";".join(reasons),
            }
        )
        if validation in {"validated_reuse", "needs_review_outside_core_registry"}:
            validated_rows.append(row.to_dict())

    return pd.DataFrame(rows), pd.DataFrame(validated_rows)


def classify_candidate(
    source_row: pd.Series,
    sidecar: dict[str, Any],
    core_inventory_by_path: dict[str, pd.Series],
) -> dict[str, Any]:
    h5ad_path = str(source_row["h5ad_path"])
    object_id = str(source_row.get("object_id", "")) or Path(h5ad_path).stem
    available = read_obs_columns_available(Path(h5ad_path))
    raw_d1_col = "disease_level_1" if "disease_level_1" in available else ("disease_leve_1" if "disease_leve_1" in available else "")
    l1_col = first_present(L1_PRIORITY, available)
    l2_col = first_present(L2_PRIORITY, available)
    l3_col = first_present(L3_PRIORITY, available)

    sidecar_field_map = sidecar.get("scfair_field_map", {}) if sidecar else {}
    barcode_col = clean_text(sidecar_field_map.get("barcode", {}).get("matched_column", ""))
    sample_col = clean_text(sidecar_field_map.get("sample_id", {}).get("matched_column", ""))
    dataset_col = clean_text(sidecar_field_map.get("dataset_id", {}).get("matched_column", ""))
    if not barcode_col:
        barcode_col = "barcode" if "barcode" in available else ("cell_id" if "cell_id" in available else "_index")
    if not sample_col:
        sample_col = "sample" if "sample" in available else ("sample_id" if "sample_id" in available else "")
    if not dataset_col:
        dataset_col = "dataset" if "dataset" in available else ""

    core_row = core_inventory_by_path.get(h5ad_path)
    core_category = clean_text(core_row["category"]) if core_row is not None else clean_text(sidecar.get("category", ""))
    core_role = clean_text(core_row["role"]) if core_row is not None else clean_text(sidecar.get("role", ""))
    lineage = clean_text(core_row["lineage"]) if core_row is not None else clean_text(sidecar.get("lineage", ""))
    priority = clean_text(core_row["priority"]) if core_row is not None else clean_text(sidecar.get("priority", ""))

    has_all_annotation_levels = bool(l1_col and l2_col and l3_col)
    has_grain = bool(sample_col or dataset_col)
    candidate_role = clean_text(source_row.get("candidate_role", ""))

    authority_class = "reference_only"
    rationale = []
    if "whole_atlas" in candidate_role or core_category == "manuscript_core":
        authority_class = "reference_only"
        rationale.append("whole_atlas_reference_only")
    elif core_category.startswith("disease_extension") and raw_d1_col and has_all_annotation_levels and barcode_col and has_grain:
        authority_class = "disease_authority"
        rationale.append("core_disease_extension_with_explicit_d1")
    elif core_category.startswith("disease_extension") and not raw_d1_col:
        authority_class = "needs_mapping"
        rationale.append("core_disease_extension_without_explicit_d1")
    elif raw_d1_col and has_all_annotation_levels and barcode_col and has_grain and candidate_role.startswith("disease_extension"):
        authority_class = "disease_authority"
        rationale.append("source_index_disease_extension_with_explicit_d1")
    elif raw_d1_col and barcode_col and has_grain:
        authority_class = "reference_only"
        rationale.append("explicit_d1_but_outside_maintained_authority_registry")
    elif not barcode_col and has_grain:
        authority_class = "aggregate_only"
        rationale.append("no_cell_level_key")
    else:
        authority_class = "needs_mapping"
        rationale.append("missing_authority_requirements")

    return {
        "object_id": object_id,
        "h5ad_path": h5ad_path,
        "category": core_category or clean_text(sidecar.get("category", "")),
        "lineage": lineage,
        "role": core_role or clean_text(sidecar.get("role", "")),
        "priority": priority,
        "source_index_candidate_role": candidate_role,
        "authority_class": authority_class,
        "explicit_d1_raw_column": raw_d1_col,
        "canonical_d1_column": "disease_level_1" if raw_d1_col else "",
        "d1_alias_used": raw_d1_col == "disease_leve_1",
        "l1_source_column": l1_col,
        "l2_source_column": l2_col,
        "l3_source_column": l3_col,
        "barcode_column": barcode_col,
        "sample_column": sample_col,
        "dataset_column": dataset_col,
        "cell_key_strategy": "barcode" if barcode_col == "barcode" else ("cell_id" if barcode_col == "cell_id" else "obs_name"),
        "match_grain_default": "sample" if sample_col else "dataset",
        "sidecar_available": bool(sidecar),
        "core_registry_available": core_row is not None,
        "obs_column_count": len(available),
        "rationale": ";".join(rationale),
    }


def build_candidate_inventory(
    source_index_df: pd.DataFrame,
    core_inventory_df: pd.DataFrame,
    sidecars_path: dict[str, dict[str, Any]],
) -> pd.DataFrame:
    core_by_path = {str(row["remote_path"]): row for _, row in core_inventory_df.iterrows()}
    candidates = source_index_df[
        source_index_df["has_disease_level_1"].fillna(False).astype(bool)
        | source_index_df["candidate_role"].astype(str).str.contains("disease_extension", na=False)
        | source_index_df["candidate_role"].astype(str).str.contains("whole_atlas", na=False)
    ].copy()
    rows = []
    for _, row in candidates.iterrows():
        sidecar = sidecars_path.get(str(row["h5ad_path"]), {})
        rows.append(classify_candidate(row, sidecar, core_by_path))
    out = pd.DataFrame(rows).drop_duplicates(subset=["h5ad_path"]).sort_values(
        ["authority_class", "priority", "object_id"], na_position="last"
    )
    return out


def append_cell_rows_gzip(header: list[str], part_df: pd.DataFrame, path: Path, first_write: bool) -> None:
    mode = "wt" if first_write else "at"
    with gzip.open(path, mode, encoding="utf-8", newline="") as handle:
        part_df.to_csv(handle, sep="\t", index=False, header=first_write, columns=header)


def build_cell_outputs(candidate_df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    std_rows: list[dict[str, Any]] = []
    edge_rows: list[dict[str, Any]] = []
    source_rows: list[dict[str, Any]] = []
    manifest_rows: list[dict[str, Any]] = []

    header = [
        "source_object_id",
        "source_h5ad_path",
        "category",
        "lineage",
        "role",
        "authority_class",
        "match_grain",
        "cell_key_strategy",
        "cell_key",
        "obs_name",
        "barcode",
        "dataset",
        "sample",
        "sample_or_dataset_grain",
        "sample_or_dataset_value",
        "disease_level_1_raw",
        "disease_level_1_standard",
        "disease_level_1_source_column_raw",
        "disease_level_1_source_column_canonical",
        "disease_level_2_raw",
        "condition_raw",
        "disease_raw",
        "L1_standard",
        "L1_source_column",
        "L2_standard",
        "L2_source_column",
        "L3_standard",
        "L3_source_column",
        "matched_reference_object",
    ]
    first_write = True

    for _, meta in candidate_df.iterrows():
        authority_class = str(meta["authority_class"])
        if authority_class not in {"disease_authority", "aggregate_only"}:
            continue

        print(f"[build] object={meta['object_id']} class={authority_class}", flush=True)

        raw_d1_col = clean_text(meta["explicit_d1_raw_column"])
        if authority_class == "disease_authority" and not raw_d1_col:
            continue

        cols = sorted(
            {
                clean_text(meta["barcode_column"]),
                clean_text(meta["sample_column"]),
                clean_text(meta["dataset_column"]),
                clean_text(meta["l1_source_column"]),
                clean_text(meta["l2_source_column"]),
                clean_text(meta["l3_source_column"]),
                raw_d1_col,
                "disease_level_2",
                "condition",
                "disease",
            }
            - {""}
        )
        df = read_obs_columns(Path(str(meta["h5ad_path"])), cols)
        df["source_object_id"] = str(meta["object_id"])
        df["source_h5ad_path"] = str(meta["h5ad_path"])
        df["category"] = str(meta["category"])
        df["lineage"] = str(meta["lineage"])
        df["role"] = str(meta["role"])
        df["authority_class"] = authority_class
        df["cell_key_strategy"] = str(meta["cell_key_strategy"])
        barcode_col = clean_text(meta["barcode_column"])
        sample_col = clean_text(meta["sample_column"])
        dataset_col = clean_text(meta["dataset_column"])
        df["barcode"] = df[barcode_col] if barcode_col in df else ""
        df["sample"] = df[sample_col] if sample_col in df else ""
        df["dataset"] = df[dataset_col] if dataset_col in df else ""
        df["sample_or_dataset_grain"] = df["sample"].map(lambda x: "sample" if clean_text(x) else "dataset")
        df["sample_or_dataset_value"] = df.apply(
            lambda row: row["sample"] if clean_text(row["sample"]) else row["dataset"], axis=1
        )
        df["match_grain"] = df["sample_or_dataset_grain"].map(lambda x: "cell_level" if x == "sample" else "aggregate_only")
        if str(meta["cell_key_strategy"]) == "barcode":
            df["cell_key"] = df["barcode"]
        elif str(meta["cell_key_strategy"]) == "cell_id" and "cell_id" in df:
            df["cell_key"] = df["cell_id"]
        else:
            df["cell_key"] = df["obs_name"]

        if raw_d1_col:
            df["disease_level_1_raw"] = df[raw_d1_col]
            standardized = [standardize_disease_level_1(value) for value in df["disease_level_1_raw"].astype(object).tolist()]
            df["disease_level_1_standard"] = [x[0] for x in standardized]
            df["disease_level_1_rule"] = [x[1] for x in standardized]
            df["disease_level_1_source_column_raw"] = raw_d1_col
            df["disease_level_1_source_column_canonical"] = "disease_level_1"
        else:
            df["disease_level_1_raw"] = ""
            df["disease_level_1_standard"] = "unresolved"
            df["disease_level_1_rule"] = "no_explicit_d1_column"
            df["disease_level_1_source_column_raw"] = ""
            df["disease_level_1_source_column_canonical"] = ""

        df["disease_level_2_raw"] = df["disease_level_2"] if "disease_level_2" in df else ""
        df["condition_raw"] = df["condition"] if "condition" in df else ""
        df["disease_raw"] = df["disease"] if "disease" in df else ""

        l1_source = clean_text(meta["l1_source_column"])
        l2_source = clean_text(meta["l2_source_column"])
        l3_source = clean_text(meta["l3_source_column"])
        if l1_source and l1_source in df:
            df["L1_standard"] = [standardize_l1_value(value) for value in df[l1_source].astype(object).tolist()]
            df["L1_source_column"] = l1_source
        else:
            l1_pairs = df.apply(standardize_l1, axis=1)
            df["L1_standard"] = [x[0] for x in l1_pairs]
            df["L1_source_column"] = [x[1] for x in l1_pairs]
        if l2_source and l2_source in df:
            raw_l2_values = df[l2_source].astype(object).tolist()
            df["L2_standard"] = [
                standardize_l2_value(value, l1_label)
                for value, l1_label in zip(raw_l2_values, df["L1_standard"].tolist())
            ]
            df["L2_source_column"] = l2_source
        else:
            l2_pairs = df.apply(lambda row: standardize_l2(row, row["L1_standard"]), axis=1)
            df["L2_standard"] = [x[0] for x in l2_pairs]
            df["L2_source_column"] = [x[1] for x in l2_pairs]
        if l3_source and l3_source in df:
            raw_l3_values = df[l3_source].astype(object).tolist()
            df["L3_standard"] = [
                standardize_l3_value(value, l2_label)
                for value, l2_label in zip(raw_l3_values, df["L2_standard"].tolist())
            ]
            df["L3_source_column"] = l3_source
        else:
            l3_pairs = df.apply(lambda row: standardize_l3(row, row["L2_standard"]), axis=1)
            df["L3_standard"] = [x[0] for x in l3_pairs]
            df["L3_source_column"] = [x[1] for x in l3_pairs]
        df["matched_reference_object"] = "within_source_object_only"

        std_group = (
            df.groupby(
                [
                    "source_object_id",
                    "source_h5ad_path",
                    "disease_level_1_source_column_raw",
                    "disease_level_1_source_column_canonical",
                    "disease_level_1_raw",
                    "disease_level_1_standard",
                    "disease_level_1_rule",
                ],
                dropna=False,
                observed=True,
            )
            .size()
            .reset_index(name="n_cells")
        )
        std_rows.extend(std_group.to_dict("records"))

        edge_group = (
            df.groupby(
                [
                    "source_h5ad_path",
                    "source_object_id",
                    "cell_key_strategy",
                    "match_grain",
                    "dataset",
                    "sample",
                    "sample_or_dataset_grain",
                    "sample_or_dataset_value",
                    "disease_level_1_standard",
                    "L1_standard",
                    "L2_standard",
                    "L3_standard",
                ],
                dropna=False,
                observed=True,
            )
            .size()
            .reset_index(name="n_cells")
        )
        edge_rows.extend(edge_group.to_dict("records"))

        source_rows.append(
            {
                "object_id": str(meta["object_id"]),
                "h5ad_path": str(meta["h5ad_path"]),
                "authority_class": authority_class,
                "category": str(meta["category"]),
                "lineage": str(meta["lineage"]),
                "role": str(meta["role"]),
                "cell_key_strategy": str(meta["cell_key_strategy"]),
                "barcode_column": barcode_col,
                "sample_column": sample_col,
                "dataset_column": dataset_col,
                "disease_level_1_raw_column": raw_d1_col,
                "disease_level_1_canonical_column": "disease_level_1" if raw_d1_col else "",
                "l1_source_column": clean_text(meta["l1_source_column"]),
                "l2_source_column": clean_text(meta["l2_source_column"]),
                "l3_source_column": clean_text(meta["l3_source_column"]),
                "n_rows_written": int(len(df)),
            }
        )
        manifest_rows.append(
            {
                "path": str(OUT_CELL_LEVEL),
                "object_id": str(meta["object_id"]),
                "rows": int(len(df)),
                "match_grain_levels": ";".join(sorted(set(df["match_grain"]))),
            }
        )
        append_cell_rows_gzip(header, df[header], OUT_CELL_LEVEL, first_write=first_write)
        first_write = False

    std_df = pd.DataFrame(std_rows)
    source_df = pd.DataFrame(source_rows)
    edge_df = pd.DataFrame(edge_rows)
    manifest_df = pd.DataFrame(manifest_rows)
    return std_df, source_df, edge_df, manifest_df


def build_sankey_table(edge_df: pd.DataFrame, columns: list[str]) -> pd.DataFrame:
    pieces = []
    for idx, (left, right) in enumerate(zip(columns[:-1], columns[1:]), start=1):
        grouped = (
            edge_df.groupby([left, right], dropna=False)["n_cells"]
            .sum()
            .reset_index()
            .rename(columns={left: "source", right: "target"})
        )
        grouped.insert(0, "step", idx)
        grouped.insert(1, "source_level", left)
        grouped.insert(2, "target_level", right)
        pieces.append(grouped)
    return pd.concat(pieces, ignore_index=True).sort_values(["step", "n_cells"], ascending=[True, False])


def write_reference_markdown(
    candidate_df: pd.DataFrame,
    source_df: pd.DataFrame,
    std_counts_df: pd.DataFrame,
    edge_df: pd.DataFrame,
) -> None:
    authority_df = candidate_df[candidate_df["authority_class"] == "disease_authority"].copy()
    total_rows = int(edge_df["n_cells"].sum()) if not edge_df.empty else 0
    disease_counts = (
        std_counts_df.groupby("disease_level_1_standard", dropna=False)["n_cells"].sum().sort_values(ascending=False)
        if not std_counts_df.empty
        else pd.Series(dtype="int64")
    )
    disease_lines = "\n".join(
        f"- `{disease}`: {int(count)} cells" for disease, count in disease_counts.head(12).items()
    ) or "- none"
    authority_lines = "\n".join(
        f"- `{row.object_id}` | `{row.lineage}` | raw `{row.explicit_d1_raw_column}` -> canonical `disease_level_1` | key `{row.cell_key_strategy}` | sample `{row.sample_column}` | dataset `{row.dataset_column}` | L1/L2/L3 `{row.l1_source_column}` / `{row.l2_source_column}` / `{row.l3_source_column}`"
        for row in authority_df.itertuples()
    ) or "- none"
    blocked_candidates = candidate_df[candidate_df["authority_class"].isin(["needs_mapping", "reference_only", "aggregate_only"])]
    blocked_lines = "\n".join(
        f"- `{row.object_id}` -> `{row.authority_class}` ({row.rationale})"
        for row in blocked_candidates.head(20).itertuples()
    ) or "- none"

    text = f"""# scFAIR disease atlas unified maintenance reference

## Scope

- lane root: `{LANE_ROOT}`
- generated by: `script/py/20260701/build_scfair_disease_atlas_correspondence_sankey_20260701.py`
- source row total in correspondence edges: `{total_rows}`

## Hard rules

- whole-atlas missing disease labels are reference/context only and never disease-atlas authority
- only objects with explicit `disease_level_1` or `disease_leve_1` semantics are allowed into disease authority
- blank-like values inside those authority fields are standardized to `healthy`
- L1, L2, L3 source columns are recorded per object and propagated into correspondence outputs
- dataset-only fallback is labeled `aggregate_only`; it is not claimed as exact cell-level matching

## Disease authority objects

{authority_lines}

## Standardized disease groups

{disease_lines}

## Non-authority or downgraded candidates

{blocked_lines}

## Durable outputs

- `{OUT_CANDIDATES}`
- `{OUT_STD}`
- `{OUT_STD_COUNTS}`
- `{OUT_SOURCE_INDEX}`
- `{OUT_EDGES}`
- `{OUT_CELL_LEVEL}`
- `{OUT_SANK_DISEASE}`
- `{OUT_SANK_SOURCE}`
- `{OUT_SANK_DATASET}`

## Boundary

- `matched_reference_object` is deliberately set to `within_source_object_only`; this lane builds source-object-to-disease/L1/L2/L3 correspondence and does not claim a new cross-object exact join beyond the canonical barcode/sample/dataset structure already carried by each authority object.
- Objects lacking explicit `disease_level_1` semantics remain outside authority even when `condition` contains disease-like labels such as `nasal polyp` or `Healthy`.
"""
    OUT_REFERENCE.write_text(text)


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    DOCS_DIR.mkdir(parents=True, exist_ok=True)
    VIZ_DIR.mkdir(parents=True, exist_ok=True)

    source_index_df = pd.read_csv(SOURCE_INDEX, sep="\t")
    core_inventory_df = pd.read_csv(CORE_INVENTORY, sep="\t")
    coverage_df = pd.read_csv(CORE_FIELD_COVERAGE, sep="\t")
    sidecars_path, _ = sidecar_by_path()

    source_validation_df, validated_index_df = build_source_validation_rows(source_index_df, coverage_df, sidecars_path)
    source_validation_df.to_csv(OUT_SOURCE_INDEX, sep="\t", index=False)

    candidate_df = build_candidate_inventory(validated_index_df, core_inventory_df, sidecars_path)
    candidate_df.to_csv(OUT_CANDIDATES, sep="\t", index=False)

    std_df, source_df, edge_df, manifest_df = build_cell_outputs(candidate_df)
    std_df.to_csv(OUT_STD, sep="\t", index=False)
    std_counts_df = (
        std_df.groupby(
            ["source_object_id", "disease_level_1_standard", "disease_level_1_rule"], dropna=False
        )["n_cells"]
        .sum()
        .reset_index()
        .sort_values(["source_object_id", "n_cells"], ascending=[True, False])
    )
    std_counts_df.to_csv(OUT_STD_COUNTS, sep="\t", index=False)
    edge_df.to_csv(OUT_EDGES, sep="\t", index=False)
    manifest_df.to_csv(OUT_CELL_MANIFEST, sep="\t", index=False)

    sank_disease = build_sankey_table(edge_df, ["disease_level_1_standard", "L1_standard", "L2_standard", "L3_standard"])
    sank_disease.to_csv(OUT_SANK_DISEASE, sep="\t", index=False)
    sank_source = build_sankey_table(
        edge_df, ["source_object_id", "disease_level_1_standard", "L1_standard", "L2_standard", "L3_standard"]
    )
    sank_source.to_csv(OUT_SANK_SOURCE, sep="\t", index=False)
    sank_dataset = build_sankey_table(
        edge_df, ["dataset", "sample_or_dataset_value", "disease_level_1_standard", "L1_standard"]
    )
    sank_dataset.to_csv(OUT_SANK_DATASET, sep="\t", index=False)

    write_reference_markdown(candidate_df, source_df, std_counts_df, edge_df)

    summary = {
        "candidate_rows": int(len(candidate_df)),
        "disease_authority_rows": int(candidate_df["authority_class"].eq("disease_authority").sum()),
        "standardization_rows": int(len(std_df)),
        "edge_rows": int(len(edge_df)),
        "cell_manifest_rows": int(len(manifest_df)),
    }
    print(json.dumps(summary, ensure_ascii=True))


if __name__ == "__main__":
    main()
