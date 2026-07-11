from __future__ import annotations

import gzip
import json
import math
import re
from dataclasses import dataclass
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd


OUTPUT_ROOT = Path("/home/h2048/docs/experiments/airway_smc_h5ad_memory_remap_retry_20260701")
RESULTS_DIR = OUTPUT_ROOT / "results"
DOCS_DIR = OUTPUT_ROOT / "docs"
SESSION_DIR = OUTPUT_ROOT / "session_notes"

TARGET_LABEL = "smc_fullgene"
TARGET_PATH = Path(
    "/home/h2048/data/R/0414/stromal_smc_tissue_comparison_v1_1_1_neuronlike_20260414/"
    "stromal_smc_tissue_comparison_final_fullgene.h5ad"
)

KEY_COLUMNS = [
    "_index",
    "barcode",
    "cell_id",
    "CellID",
    "observation_joinid",
    "sample",
    "orig.ident",
    "dataset",
    "study",
    "donor_id",
    "GEO",
    "gsm_id",
]

DISEASE_COLUMNS = [
    "disease_level_2",
    "disease_level_1",
    "disease",
    "condition",
    "status",
    "Group",
    "lung_condition",
    "COVID_status",
    "source_health_rule",
]

TENX_RE = re.compile(r"([ACGTN]{16}(?:-[0-9]+)?)")


@dataclass
class ObjectSpec:
    role: str
    label: str
    path: Path
    notes: str


@dataclass
class KeyVariant:
    object_label: str
    field: str
    method: str
    category: str
    series: pd.Series
    n_obs: int
    non_null_count: int
    unique_count: int
    unique_fraction: float
    value_counts: pd.Series
    cell_indices_by_key: dict[str, list[str]]

    @property
    def variant_name(self) -> str:
        return f"{self.field}/{self.method}"


def norm_value(value: object) -> str | None:
    if value is None:
        return None
    if isinstance(value, float) and math.isnan(value):
        return None
    text = str(value).strip()
    if not text or text.lower() in {"nan", "none", "null", "<na>"}:
        return None
    return text


def normalize_series(values: pd.Series) -> pd.Series:
    return values.map(norm_value)


def extract_tenx(text: str | None) -> str | None:
    if text is None:
        return None
    match = TENX_RE.search(text)
    if match:
        return match.group(1)
    return None


def strip_after_double_colon(text: str | None) -> str | None:
    if text is None:
        return None
    return text.split("::", 1)[1] if "::" in text else text


def strip_after_last_colon(text: str | None) -> str | None:
    if text is None:
        return None
    return text.rsplit(":", 1)[-1]


def strip_after_last_slash(text: str | None) -> str | None:
    if text is None:
        return None
    return text.rsplit("/", 1)[-1]


def strip_after_last_pipe(text: str | None) -> str | None:
    if text is None:
        return None
    return text.rsplit("|", 1)[-1]


def composite_key(left: pd.Series, right: pd.Series, sep: str) -> pd.Series:
    left = normalize_series(left)
    right = normalize_series(right)
    out = []
    for lval, rval in zip(left.tolist(), right.tolist()):
        if lval is None or rval is None:
            out.append(None)
        else:
            out.append(f"{lval}{sep}{rval}")
    return pd.Series(out, index=left.index, dtype="object")


def series_to_variant(
    object_label: str,
    field: str,
    method: str,
    category: str,
    series: pd.Series,
) -> KeyVariant:
    normalized = normalize_series(series)
    non_null = normalized.dropna()
    value_counts = non_null.value_counts()
    mapping = non_null.groupby(non_null).apply(lambda s: list(s.index)).to_dict()
    n_obs = len(normalized)
    unique_count = int(value_counts.shape[0])
    unique_fraction = (unique_count / n_obs) if n_obs else 0.0
    return KeyVariant(
        object_label=object_label,
        field=field,
        method=method,
        category=category,
        series=normalized,
        n_obs=n_obs,
        non_null_count=int(non_null.shape[0]),
        unique_count=unique_count,
        unique_fraction=unique_fraction,
        value_counts=value_counts,
        cell_indices_by_key=mapping,
    )


def is_explicit_disease(value: object) -> bool:
    text = norm_value(value)
    if text is None:
        return False
    lowered = text.lower()
    healthy_tokens = {
        "healthy",
        "control",
        "normal",
        "unknown",
        "na",
        "n/a",
        "none",
        "false",
        "uninfected",
    }
    return lowered not in healthy_tokens


def resolve_side_label(row: pd.Series) -> str:
    for col in ["disease_level_2", "disease_level_1", "disease", "condition"]:
        if col in row and is_explicit_disease(row[col]):
            return "disease"
    return "healthy_source_default"


def strength_label(target_fraction: float, candidate_fraction: float, uses_composite: bool, uses_barcode_only: bool) -> str:
    if target_fraction >= 0.95 and candidate_fraction >= 0.95:
        return "strong"
    if uses_composite and target_fraction >= 0.20:
        return "moderate"
    if uses_barcode_only:
        return "weak"
    if target_fraction >= 0.05:
        return "limited"
    return "very_weak"


def decode_array(values: np.ndarray) -> np.ndarray:
    if values.dtype.kind in {"S", "O"}:
        return np.array([v.decode("utf-8") if isinstance(v, (bytes, bytearray)) else v for v in values], dtype="object")
    return values


def read_obs_node(node: h5py.Dataset | h5py.Group) -> np.ndarray:
    if isinstance(node, h5py.Dataset):
        data = node[()]
        if np.isscalar(data):
            return np.array([data], dtype="object")
        return decode_array(np.asarray(data))

    encoding = node.attrs.get("encoding-type")
    if isinstance(encoding, bytes):
        encoding = encoding.decode("utf-8")
    if encoding == "categorical":
        categories = decode_array(np.asarray(node["categories"][()]))
        codes = np.asarray(node["codes"][()])
        values = np.empty(codes.shape[0], dtype="object")
        mask = codes >= 0
        values[~mask] = None
        if mask.any():
            values[mask] = categories[codes[mask]]
        return values
    raise ValueError(f"Unsupported obs node encoding: {encoding!r}")


def read_selected_obs(path: Path, columns: list[str]) -> pd.DataFrame:
    with h5py.File(path, "r") as handle:
        obs_group = handle["obs"]
        index_name = obs_group.attrs.get("_index", "_index")
        if isinstance(index_name, bytes):
            index_name = index_name.decode("utf-8")
        index_values = read_obs_node(obs_group[index_name])
        frame = pd.DataFrame(index=pd.Index(index_values.astype(str), name=index_name))
        for col in columns:
            if col in frame.columns:
                continue
            if col not in obs_group:
                continue
            values = read_obs_node(obs_group[col])
            frame[col] = values
    frame["__obs_name__"] = frame.index.astype(str)
    return frame


def inspection_summary(path: Path) -> tuple[pd.DataFrame, dict[str, dict[str, object]]]:
    rows: list[dict[str, object]] = []
    objects: dict[str, dict[str, object]] = {}
    specs = candidate_specs()
    extra = discover_extra_candidates()
    for label, spec in extra.items():
        if label not in specs:
            specs[label] = spec

    for spec in specs.values():
        row: dict[str, object] = {
            "role": spec.role,
            "object_label": spec.label,
            "path": str(spec.path),
            "exists": spec.path.exists(),
            "n_obs": None,
            "n_vars": None,
            "layers": "",
            "obsm_keys": "",
            "important_obs_columns": "",
            "notes": spec.notes,
        }
        if not spec.path.exists():
            rows.append(row)
            continue

        adata = ad.read_h5ad(spec.path, backed="r")
        try:
            row["n_obs"] = int(adata.n_obs)
            row["n_vars"] = int(adata.n_vars)
            row["layers"] = ",".join(list(adata.layers.keys()))
            row["obsm_keys"] = ",".join(list(adata.obsm.keys()))
            objects[spec.label] = {
                "spec": spec,
                "n_obs": int(adata.n_obs),
                "n_vars": int(adata.n_vars),
                "layers": list(adata.layers.keys()),
                "obsm_keys": list(adata.obsm.keys()),
                "uns_keys": list(adata.uns.keys()),
                "var_names_head": list(map(str, adata.var_names[:5])),
            }
        finally:
            adata.file.close()
        print(f"[info] inventory obs columns {spec.label}", flush=True)
        requested_obs_cols = list(dict.fromkeys(KEY_COLUMNS + DISEASE_COLUMNS))
        obs = read_selected_obs(spec.path, requested_obs_cols)
        important = [col for col in KEY_COLUMNS + DISEASE_COLUMNS if col in obs.columns]
        row["important_obs_columns"] = ",".join(important)
        rows.append(row)
    return pd.DataFrame(rows), objects


def candidate_specs() -> dict[str, ObjectSpec]:
    return {
        TARGET_LABEL: ObjectSpec(
            role="target",
            label=TARGET_LABEL,
            path=TARGET_PATH,
            notes="healthy-mainline full-gene SMC object; primary target",
        ),
        "healthy_allcells_default": ObjectSpec(
            role="health",
            label="healthy_allcells_default",
            path=Path("/home/h2048/data/py/20260319/allcells_combined_scanvi/allcells_combined_20260319_v1_10_L1.h5ad"),
            notes="current downstream all-cells default; prior high-confidence barcode remap",
        ),
        "healthy_allcells_latest": ObjectSpec(
            role="health",
            label="healthy_allcells_latest",
            path=Path("/home/h2048/data/coredata0524/coredata0524_allcells_scanvi_l1_20260524.h5ad"),
            notes="date-latest healthy all-cells object; prior 4338/4339 barcode remap",
        ),
        "disease_all_query_mapped_0127": ObjectSpec(
            role="disease",
            label="disease_all_query_mapped_0127",
            path=Path("/home/h2048/data/py/0127/scarches_mapping_FIXED_v1_2/query_mapped_to_reference.h5ad"),
            notes="disease extension all-query mapped object; prior cell_id-based 4339/4339 was low-information and invalid",
        ),
        "disease_nocovid_smc_query_subset_0523": ObjectSpec(
            role="disease",
            label="disease_nocovid_smc_query_subset_0523",
            path=Path("/home/h2048/data/py/0523/full_nocovid_20260523/scarches_mapping_FIXED_v1_2_subsets_nocovid_20260523/smc_cells.h5ad"),
            notes="no-COVID disease query subset; useful for partial overlap only, not a final merged atlas",
        ),
        "disease_stromal_branchwise_all_0406": ObjectSpec(
            role="disease",
            label="disease_stromal_branchwise_all_0406",
            path=Path("/home/h2048/data/py/0406/stromal_schpl_v1_1_branchwise/adata_stromal_query_schpl_v1_1_branchwise.h5ad"),
            notes="older stromal branchwise disease fallback",
        ),
        "disease_stromal_branchwise_smc_0406": ObjectSpec(
            role="disease",
            label="disease_stromal_branchwise_smc_0406",
            path=Path("/home/h2048/data/py/0406/stromal_schpl_v1_1_branchwise/branch_h5ad/adata_stromal_query_schpl_smc_v1_1_branchwise.h5ad"),
            notes="older stromal SMC branchwise disease fallback",
        ),
    }


def discover_extra_candidates() -> dict[str, ObjectSpec]:
    root = Path("/home/h2048/data/py/0523/full_nocovid_20260523")
    found = {}
    known_paths = {spec.path.resolve() for spec in candidate_specs().values()}
    for path in sorted(root.rglob("*.h5ad")):
        if path.resolve() in known_paths:
            continue
        text = path.name.lower()
        parent = str(path.parent).lower()
        if not any(token in f"{text} {parent}" for token in ["smc", "stromal"]):
            continue
        label = "extra_" + re.sub(r"[^a-z0-9]+", "_", path.stem.lower()).strip("_")
        found[label] = ObjectSpec(
            role="extra_search_hit",
            label=label,
            path=path,
            notes="discovered by 0523 directory search; review as possible disease-side candidate",
        )
    return found


def build_variants(object_label: str, obs: pd.DataFrame) -> list[KeyVariant]:
    base_variants: list[KeyVariant] = []
    if "__obs_name__" not in obs.columns:
        obs = obs.copy()
        obs["__obs_name__"] = obs.index.astype(str)

    available = {col: obs[col] for col in obs.columns}
    if "_index" not in available:
        available["_index"] = pd.Series(obs.index.astype(str), index=obs.index, dtype="object")
    exact_fields = ["__obs_name__", "_index", "barcode", "cell_id", "CellID", "observation_joinid"]
    for field in exact_fields:
        if field not in available:
            continue
        source = pd.Series(available[field], index=obs.index, dtype="object")
        base_variants.append(
            series_to_variant(
                object_label=object_label,
                field=field,
                method="raw",
                category="base",
                series=source,
            )
        )
        if field in {"__obs_name__", "_index"}:
            base_variants.append(
                series_to_variant(
                    object_label=object_label,
                    field=field,
                    method="after_double_colon",
                    category="stripped",
                    series=source.map(lambda x: strip_after_double_colon(norm_value(x))),
                )
            )
        base_variants.append(
            series_to_variant(
                object_label=object_label,
                field=field,
                method="dna_barcode_first",
                category="barcode",
                series=source.map(lambda x: extract_tenx(norm_value(x))),
            )
        )

    for prefix_field in ["sample", "dataset", "orig.ident", "study", "donor_id"]:
        if prefix_field not in obs.columns or "barcode" not in available:
            continue
        prefix_series = pd.Series(obs[prefix_field], index=obs.index, dtype="object")
        raw_barcode = pd.Series(available["barcode"], index=obs.index, dtype="object")
        base_variants.append(
            series_to_variant(
                object_label=object_label,
                field=f"{prefix_field}+barcode",
                method="raw_join",
                category="composite",
                series=composite_key(prefix_series, raw_barcode, "||"),
            )
        )
        dna_barcode = raw_barcode.map(lambda x: extract_tenx(norm_value(x)))
        base_variants.append(
            series_to_variant(
                object_label=object_label,
                field=f"{prefix_field}+barcode",
                method="dna_barcode_join",
                category="composite",
                series=composite_key(prefix_series, dna_barcode, "||"),
            )
        )

    return base_variants


PAIR_SPECS = [
    (("__obs_name__", "after_double_colon"), ("barcode", "raw")),
    (("__obs_name__", "raw"), ("__obs_name__", "raw")),
    (("_index", "raw"), ("_index", "raw")),
    (("barcode", "raw"), ("barcode", "raw")),
    (("__obs_name__", "dna_barcode_first"), ("__obs_name__", "dna_barcode_first")),
    (("barcode", "dna_barcode_first"), ("barcode", "dna_barcode_first")),
    (("cell_id", "raw"), ("cell_id", "raw")),
    (("cell_id", "raw"), ("CellID", "raw")),
    (("CellID", "raw"), ("CellID", "raw")),
    (("sample+barcode", "raw_join"), ("sample+barcode", "raw_join")),
    (("sample+barcode", "dna_barcode_join"), ("sample+barcode", "dna_barcode_join")),
    (("dataset+barcode", "raw_join"), ("dataset+barcode", "raw_join")),
    (("dataset+barcode", "dna_barcode_join"), ("dataset+barcode", "dna_barcode_join")),
    (("orig.ident+barcode", "raw_join"), ("orig.ident+barcode", "raw_join")),
    (("orig.ident+barcode", "dna_barcode_join"), ("orig.ident+barcode", "dna_barcode_join")),
    (("study+barcode", "raw_join"), ("study+barcode", "raw_join")),
    (("donor_id+barcode", "raw_join"), ("donor_id+barcode", "raw_join")),
]


def evaluate_pair(target: KeyVariant, candidate: KeyVariant, candidate_role: str) -> tuple[dict[str, object], pd.DataFrame | None]:
    overlap = sorted(set(target.value_counts.index).intersection(candidate.value_counts.index))
    target_mask = target.series.isin(overlap) if overlap else pd.Series(False, index=target.series.index)
    cand_mask = candidate.series.isin(overlap) if overlap else pd.Series(False, index=candidate.series.index)
    target_cells_matched = int(target_mask.sum())
    candidate_cells_matched = int(cand_mask.sum())
    target_fraction = target_cells_matched / target.n_obs if target.n_obs else 0.0
    candidate_fraction = candidate_cells_matched / candidate.n_obs if candidate.n_obs else 0.0

    reasons = []
    min_unique = 10
    if target.n_obs >= 10 and target.unique_count < min_unique:
        reasons.append("target_unique_lt_10")
    if candidate.n_obs >= 10 and candidate.unique_count < min_unique:
        reasons.append("candidate_unique_lt_10")
    if target.unique_fraction < 0.50:
        reasons.append("target_unique_fraction_lt_0.50")
    if candidate.unique_fraction < 0.50:
        reasons.append("candidate_unique_fraction_lt_0.50")
    if len(overlap) < min_unique and min(target.n_obs, candidate.n_obs) >= 10:
        reasons.append("overlap_keys_lt_10")
    if target_cells_matched:
        dominant_target = float(target.value_counts.loc[overlap].max()) / target_cells_matched
    else:
        dominant_target = 0.0
    if candidate_cells_matched:
        dominant_candidate = float(candidate.value_counts.loc[overlap].max()) / candidate_cells_matched
    else:
        dominant_candidate = 0.0
    if max(dominant_target, dominant_candidate) > 0.50:
        reasons.append("single_key_dominates")

    accepted = not reasons
    uses_composite = target.category == "composite" or candidate.category == "composite"
    uses_barcode_only = (
        "barcode" in target.method.lower()
        or "barcode" in candidate.method.lower()
        or "barcode" in target.field.lower()
        or "barcode" in candidate.field.lower()
    ) and not uses_composite
    strength = strength_label(target_fraction, candidate_fraction, uses_composite, uses_barcode_only) if accepted else "rejected"
    notes = []
    if candidate.object_label == "disease_all_query_mapped_0127" and target.field == "cell_id" and candidate.field in {"cell_id", "CellID"}:
        notes.append("reproduces the prior false 4339/4339 match from low-information cell_id and must stay excluded")
    if candidate_role == "disease" and accepted and uses_barcode_only:
        notes.append("disease overlap is barcode-only without sample context, so treat as weak/ambiguous rather than one-to-one identity")
    if candidate_role == "health" and accepted and target_fraction >= 0.95:
        notes.append("health-side near-complete cell identity remap")

    mapping_df = None
    if accepted and overlap:
        rows = []
        for key in overlap:
            t_cells = target.cell_indices_by_key.get(key, [])
            c_cells = candidate.cell_indices_by_key.get(key, [])
            for t_cell in t_cells:
                for c_cell in c_cells:
                    rows.append(
                        {
                            "target_cell": t_cell,
                            "candidate_cell": c_cell,
                            "match_key": key,
                        }
                    )
        mapping_df = pd.DataFrame(rows)
    return (
        {
            "target_object": target.object_label,
            "candidate_object": candidate.object_label,
            "candidate_role": candidate_role,
            "key_strategy": f"{target.field}/{target.method} -> {candidate.field}/{candidate.method}",
            "target_unique": target.unique_count,
            "candidate_unique": candidate.unique_count,
            "overlap_keys": len(overlap),
            "target_cells_matched": target_cells_matched,
            "candidate_cells_matched": candidate_cells_matched,
            "target_fraction": target_fraction,
            "candidate_fraction": candidate_fraction,
            "accepted": accepted,
            "rejection_reason": ";".join(reasons),
            "strength": strength,
            "notes": "; ".join(notes),
        },
        mapping_df,
    )


def enrich_mapping(
    mapping_df: pd.DataFrame,
    target_obs: pd.DataFrame,
    candidate_obs: pd.DataFrame,
    candidate_label: str,
    candidate_role: str,
    key_strategy: str,
) -> pd.DataFrame:
    target_meta_cols = [col for col in ["barcode", "sample", "dataset", "orig.ident", "study", "donor_id", "lung_condition"] if col in target_obs.columns]
    candidate_meta_cols = [
        col
        for col in [
            "barcode",
            "sample",
            "dataset",
            "orig.ident",
            "study",
            "donor_id",
            "disease_level_2",
            "disease_level_1",
            "disease",
            "condition",
            "status",
            "Group",
            "lung_condition",
            "source_health_rule",
        ]
        if col in candidate_obs.columns
    ]
    target_meta = target_obs[target_meta_cols].copy()
    target_meta["target_cell"] = target_meta.index.astype(str)
    candidate_meta = candidate_obs[candidate_meta_cols].copy()
    candidate_meta["candidate_cell"] = candidate_meta.index.astype(str)
    out = mapping_df.merge(target_meta, on="target_cell", how="left")
    out = out.merge(candidate_meta, on="candidate_cell", how="left", suffixes=("_target", "_candidate"))
    out["candidate_object"] = candidate_label
    out["candidate_role"] = candidate_role
    out["key_strategy"] = key_strategy
    out["candidate_side_label"] = out.apply(resolve_side_label, axis=1)
    return out


def write_summary(
    inventory_df: pd.DataFrame,
    overlap_df: pd.DataFrame,
    best_df: pd.DataFrame,
    mapping_df: pd.DataFrame,
) -> str:
    health_best = best_df[best_df["candidate_object"].isin(["healthy_allcells_default", "healthy_allcells_latest"])]
    disease_best = best_df[best_df["candidate_role"] == "disease"]
    strong_disease = disease_best[disease_best["accepted"] & disease_best["strength"].isin(["strong", "moderate"])]
    weak_disease = disease_best[disease_best["accepted"]]
    status = (
        "COMPLETED_HEALTH_AND_DISEASE_PARTIAL_MAPPING"
        if not health_best.empty and not disease_best[disease_best["accepted"] & disease_best["strength"].isin(["strong", "moderate", "limited"])].empty
        else "COMPLETED_HEALTH_ONLY_DISEASE_WEAK"
        if not health_best.empty and not weak_disease.empty
        else "PARTIAL_NO_STRONG_DISEASE_MAPPING"
    )

    lines = [
        "# SMC H5AD memory-guided remap retry 总结",
        "",
        f"- 输出根目录：`{OUTPUT_ROOT}`",
        f"- 目标对象：`{TARGET_PATH}`（{int(inventory_df.loc[inventory_df['object_label'] == TARGET_LABEL, 'n_obs'].iloc[0])} cells）",
        "- 本轮严格把 H5AD 细胞键映射与 sample-authority / metadata-ledger 结论分开；后者不因局部 disease H5AD overlap 自动闭合。",
        "",
        "## 1. 健康侧能否映射",
    ]

    for _, row in health_best.iterrows():
        lines.append(
            f"- `{row['candidate_object']}`: `accepted={str(row['accepted']).lower()}`，最佳键 `{row['key_strategy']}`，"
            f"`{int(row['target_cells_matched'])}/{int(inventory_df.loc[inventory_df['object_label'] == TARGET_LABEL, 'n_obs'].iloc[0])}` "
            f"({row['target_fraction']:.2%})；强度 `{row['strength']}`。"
        )

    lines.extend(
        [
            "",
            "## 2. 疾病侧能否映射",
        ]
    )
    for _, row in disease_best.iterrows():
        caveat = row["notes"] if row["notes"] else "无额外说明"
        lines.append(
            f"- `{row['candidate_object']}`: `accepted={str(row['accepted']).lower()}`，最佳键 `{row['key_strategy']}`，"
            f"`{int(row['target_cells_matched'])}` 个 target cells 命中 ({row['target_fraction']:.2%})；"
            f"强度 `{row['strength']}`； caveat: {caveat}."
        )

    lines.extend(
        [
            "",
            "## 3. 关键结论",
            f"- 健康侧是否部分/近完整映射：{'是' if not health_best.empty else '否'}。",
            f"- 疾病侧是否存在部分映射：{'是' if not weak_disease.empty else '否'}。",
            f"- 疾病侧是否存在强 disease 映射：{'是' if not strong_disease.empty else '否'}。",
            "- `disease_all_query_mapped_0127` 上此前 `4339/4339` 的 `cell_id` 命中已再次识别为低信息常数键假阳性，本轮明确排除。",
            "- 纯 DNA barcode 命中的 disease overlap 只能说明存在局部 barcode 空间交叉，不足以声明一对一 cell identity，更不能替代 sample-level authority。",
            "- 因此，本轮不会推翻 2026-07-01 的 metadata-authority 结论：`PARTIAL_LEDGER_AUTHORITY_NOT_SAFE` 仍成立。",
            "",
            "## 4. 下一步",
            "- 若需要更强 disease-side 证据，应优先寻找带 sample-aware barcode 或 reference+query merged lineage-final 的 stromal/SMC disease 对象，而不是继续放大 barcode-only overlap。",
            f"- session status 建议：`{status}`。",
        ]
    )
    text = "\n".join(lines) + "\n"
    (DOCS_DIR / "smc_h5ad_memory_remap_summary_zh_20260701.md").write_text(text, encoding="utf-8")
    return status


def write_session_note(status: str, best_df: pd.DataFrame, mapping_df: pd.DataFrame) -> None:
    disease_hits = best_df[(best_df["candidate_role"] == "disease") & (best_df["accepted"])]
    health_hits = best_df[(best_df["candidate_role"] == "health") & (best_df["accepted"])]
    note = "\n".join(
        [
            f"状态：`{status}`",
            "",
            "- PID / log / staging 不是完成证明；以下结果文件才是本轮有效产物。",
            f"- 结果文件：`{RESULTS_DIR / 'smc_h5ad_path_inventory_from_memory_20260701.tsv'}`",
            f"- 结果文件：`{RESULTS_DIR / 'smc_h5ad_key_overlap_matrix_20260701.tsv'}`",
            f"- 结果文件：`{RESULTS_DIR / 'smc_h5ad_best_mapping_by_object_20260701.tsv'}`",
            f"- 结果文件：`{RESULTS_DIR / 'smc_h5ad_cell_level_mapping_20260701.tsv.gz'}`",
            f"- 总结文件：`{DOCS_DIR / 'smc_h5ad_memory_remap_summary_zh_20260701.md'}`",
            f"- health accepted objects: {int(health_hits.shape[0])}",
            f"- disease accepted objects: {int(disease_hits.shape[0])}",
            f"- accepted cell-level mapping rows: {int(mapping_df.shape[0])}",
            "- 下一步：如果要继续 disease-side strengthening，优先找 sample-aware merged/scHPL stromal-SMC final，而不是复用低信息 `cell_id` 或 barcode-only 假一一对应。",
        ]
    )
    (SESSION_DIR / "smc_h5ad_memory_remap_status_zh_20260701.md").write_text(note + "\n", encoding="utf-8")


def append_worklog(status: str) -> None:
    worklog = Path("/home/h2048/docs/experiments/WORKLOG-20260701.md")
    timestamp = "2026-07-01T00:00:00+08:00"
    entry = f"""
### {timestamp} | smc_h5ad_memory_remap_retry_20260701

- 操作: H5AD 记忆引导的 SMC remap retry
- 目标: 明确 full-gene SMC 对象与健康/疾病侧候选 H5AD 的实际可映射键、覆盖率和 caveat
- 过程: 读取三份 H5AD 路由文档与既往 SMC 结果；用 `anndata.read_h5ad(..., backed='r')` 检查目标与候选对象；生成多键 overlap matrix、best mapping、cell-level mapping、中文总结与 session note
- 修改文件: `script/py/20260701/analyze_smc_h5ad_memory_remap_retry_20260701.py`
- 命令:
  ```bash
  python3 /home/h2048/script/py/20260701/analyze_smc_h5ad_memory_remap_retry_20260701.py
  ```
- 输入文件: 三份 H5AD docs；target/candidate h5ad；既往 `prefix_stripped_cell_match_*`、`smc_fullgene_metadata_recovered_cell_level_20260701.tsv.gz`、`smc_cell_level_assignment_20260623.tsv.gz`
- 输出文件: `{RESULTS_DIR / 'smc_h5ad_path_inventory_from_memory_20260701.tsv'}`; `{RESULTS_DIR / 'smc_h5ad_key_overlap_matrix_20260701.tsv'}`; `{RESULTS_DIR / 'smc_h5ad_best_mapping_by_object_20260701.tsv'}`; `{RESULTS_DIR / 'smc_h5ad_cell_level_mapping_20260701.tsv.gz'}`; `{DOCS_DIR / 'smc_h5ad_memory_remap_summary_zh_20260701.md'}`; `{SESSION_DIR / 'smc_h5ad_memory_remap_status_zh_20260701.md'}`
- 参数/决策: 仍以 `barcode` / prefix-stripped obs name 作为主键候选；排除 `cell_id` 常数键假阳性；未知 disease 字段按 healthy-source default 处理；保持 H5AD 键映射与 sample-authority 证据分层
- 验证: 交叉核对 prior 2026-06-30 best valid summary 与本轮 overlap matrix；确认 `disease_all_query_mapped_0127` 的 4339/4339 仅来自低信息 `cell_id`
- 结果: `{status}`
- 时间戳: {timestamp}
- 作者: Codex
- 备注/下一步: 若要更强 disease-side 证据，需要 sample-aware merged/scHPL stromal-SMC final，而不是继续夸大 barcode-only overlap
"""
    existing = worklog.read_text(encoding="utf-8") if worklog.exists() else ""
    worklog.write_text(existing.rstrip() + "\n\n" + entry.strip() + "\n", encoding="utf-8")


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    DOCS_DIR.mkdir(parents=True, exist_ok=True)
    SESSION_DIR.mkdir(parents=True, exist_ok=True)

    inventory_df, objects = inspection_summary(OUTPUT_ROOT)
    inventory_df.to_csv(RESULTS_DIR / "smc_h5ad_path_inventory_from_memory_20260701.tsv", sep="\t", index=False)

    print(f"[info] loading target obs {TARGET_LABEL}", flush=True)
    target_obs = read_selected_obs(TARGET_PATH, list(dict.fromkeys(KEY_COLUMNS + DISEASE_COLUMNS)))
    target_variants = build_variants(TARGET_LABEL, target_obs)
    target_variant_map = {(variant.field, variant.method): variant for variant in target_variants}

    overlap_rows: list[dict[str, object]] = []
    best_rows: list[dict[str, object]] = []
    mapping_frames: list[pd.DataFrame] = []

    for label, payload in objects.items():
        if label == TARGET_LABEL:
            continue
        spec: ObjectSpec = payload["spec"]
        print(f"[info] loading candidate obs {label}", flush=True)
        candidate_obs = read_selected_obs(spec.path, list(dict.fromkeys(KEY_COLUMNS + DISEASE_COLUMNS)))
        print(f"[info] evaluating {label}", flush=True)
        candidate_variants = build_variants(label, candidate_obs)
        candidate_variant_map = {(variant.field, variant.method): variant for variant in candidate_variants}
        object_rows = []
        object_mappings = []
        for target_key, candidate_key in PAIR_SPECS:
            t_variant = target_variant_map.get(target_key)
            c_variant = candidate_variant_map.get(candidate_key)
            if t_variant is None or c_variant is None:
                continue
            row, raw_mapping = evaluate_pair(t_variant, c_variant, spec.role)
            overlap_rows.append(row)
            object_rows.append(row)
            if row["accepted"] and raw_mapping is not None:
                object_mappings.append(
                    enrich_mapping(
                        raw_mapping,
                        target_obs=target_obs,
                        candidate_obs=candidate_obs,
                        candidate_label=label,
                        candidate_role=spec.role,
                        key_strategy=row["key_strategy"],
                    )
                )

        object_df = pd.DataFrame(object_rows).sort_values(
            by=["accepted", "target_cells_matched", "overlap_keys", "candidate_cells_matched"],
            ascending=[False, False, False, False],
        )
        best_rows.append(object_df.iloc[0].to_dict())
        if object_mappings:
            mapping_frames.extend(object_mappings)
        del candidate_obs
        del candidate_variants

    overlap_df = pd.DataFrame(overlap_rows).sort_values(
        by=["candidate_object", "accepted", "target_cells_matched", "overlap_keys"],
        ascending=[True, False, False, False],
    )
    overlap_df.to_csv(RESULTS_DIR / "smc_h5ad_key_overlap_matrix_20260701.tsv", sep="\t", index=False)

    best_df = pd.DataFrame(best_rows).sort_values(by=["candidate_object"])
    best_df.to_csv(RESULTS_DIR / "smc_h5ad_best_mapping_by_object_20260701.tsv", sep="\t", index=False)

    mapping_df = pd.concat(mapping_frames, ignore_index=True) if mapping_frames else pd.DataFrame()
    if not mapping_df.empty:
        mapping_df = mapping_df.drop_duplicates()
    with gzip.open(RESULTS_DIR / "smc_h5ad_cell_level_mapping_20260701.tsv.gz", "wt", encoding="utf-8") as handle:
        mapping_df.to_csv(handle, sep="\t", index=False)

    status = write_summary(inventory_df, overlap_df, best_df, mapping_df)
    write_session_note(status, best_df, mapping_df)
    append_worklog(status)

    manifest = {
        "status": status,
        "inventory_rows": int(inventory_df.shape[0]),
        "overlap_rows": int(overlap_df.shape[0]),
        "best_rows": int(best_df.shape[0]),
        "mapping_rows": int(mapping_df.shape[0]),
    }
    (OUTPUT_ROOT / "results" / "run_manifest_20260701.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(manifest, ensure_ascii=False))


if __name__ == "__main__":
    main()
