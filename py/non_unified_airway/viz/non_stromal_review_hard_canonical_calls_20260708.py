#!/usr/bin/env python3
"""Write hard canonical single-class calls for non-stromal review clusters."""

from __future__ import annotations

from pathlib import Path

import pandas as pd


EXP_ROOT = Path("/home/h2048/docs/experiments/EXP-20260707-airway-fig2-5-full-panel-review")
REVIEW_ROOT = EXP_ROOT / "runtime" / "non_stromal_scanvi_leiden_review_20260707"
FINDALL_ROOT = EXP_ROOT / "runtime" / "non_stromal_review_findallmarker_20260708"

HARD_CALLS = {
    ("myeloid", "13"): {
        "final_canonical_label": "Neutrophils",
        "basis_zh": "core / scanvi / top markers 同时指向 neutrophils，且 FCGR3B/CXCR1/CXCR2/CSF3R/CXCL8 很强。",
    },
    ("myeloid", "14"): {
        "final_canonical_label": "Typical Classical monocytes",
        "basis_zh": "core 与 scanvi 主体都落在 typical classical monocytes，FCN1/VCAN/LST1/CTSS 主轴清楚。",
    },
    ("myeloid", "3"): {
        "final_canonical_label": "Inflammatory Classical monocytes",
        "basis_zh": "core / scanvi 主体都落在 inflammatory classical monocytes，S100A8/S100A9/S100A12 是炎症强化而非改类依据。",
    },
    ("myeloid", "11"): {
        "final_canonical_label": "Inflammatory Interstitial macrophages",
        "basis_zh": "core / scanvi 绝大多数细胞都指向 inflammatory interstitial macrophages，因此硬分类回到这个 canonical 类。",
    },
    ("tnk", "0"): {
        "final_canonical_label": "gdT",
        "basis_zh": "core 最高类是 gdT，scanvi 也以 gdT 为绝对主类；虽然 top markers 被 cell-cycle 覆盖，但硬 canonical 归类应定到 gdT。",
    },
    ("tnk", "1"): {
        "final_canonical_label": "CD8 Trm",
        "basis_zh": "core / source / scanvi 都以 CD8 Trm 为主，且 ITGA1/CXCR6/ZNF683 支持 TRM 主身份。",
    },
    ("tnk", "6"): {
        "final_canonical_label": "CD8 Temra",
        "basis_zh": "scanvi 与 core 主体都落在 CD8 Temra，TRDV/TRGV 程序说明有 gdT 化信号，但硬单类仍应归为 CD8 Temra。",
    },
    ("tnk", "12"): {
        "final_canonical_label": "CD8 Teff",
        "basis_zh": "scanvi / core 主体都落在 CD8 Teff，热休克程序是状态层，不改变主类。",
    },
    ("epithelial", "15"): {
        "final_canonical_label": "Ionocyte",
        "basis_zh": "core 几乎全部是 Ionocyte，强 ionocyte markers 也支持它回到 Ionocyte 这个 canonical 类。",
    },
    ("epithelial", "13"): {
        "final_canonical_label": "SMG_Serous",
        "basis_zh": "虽然混杂明显，但 source / scanvi / core 的最高主类仍是 SMG_Serous；硬单类时只能回到 serous 主类。",
    },
    ("epithelial", "17"): {
        "final_canonical_label": "Ciliogenesis_Deuterosomal",
        "basis_zh": "core / source / scanvi 都以 Ciliogenesis_Deuterosomal 为主体，硬分类维持该 canonical 类。",
    },
}


def load_cluster_table(lineage: str) -> pd.DataFrame:
    path = REVIEW_ROOT / lineage / "csv" / f"{lineage}_cluster_review_table.tsv"
    df = pd.read_csv(path, sep="\t")
    df["leiden"] = df["leiden"].astype(str)
    return df


def load_cells(lineage: str) -> pd.DataFrame:
    path = REVIEW_ROOT / lineage / "csv" / f"{lineage}_cell_leiden_assignments.tsv"
    df = pd.read_csv(path, sep="\t").rename(columns={"Unnamed: 0": "cell_id"})
    df["codex_leiden_r1.0"] = df["codex_leiden_r1.0"].astype(str)
    df["lineage"] = lineage
    return df


def load_marker_call(lineage: str, cluster: str) -> str:
    path = FINDALL_ROOT / lineage / "tables" / f"{lineage}_cluster_{cluster}_top_markers.tsv"
    if not path.exists():
        return ""
    df = pd.read_csv(path, sep="\t")
    return ", ".join(df["names"].astype(str).head(10).tolist())


def main() -> None:
    cluster_rows = []
    cell_frames = []

    for lineage in ["myeloid", "tnk", "epithelial"]:
        cluster_df = load_cluster_table(lineage)
        cells_df = load_cells(lineage)

        lineage_rows = []
        for (ln, cluster), payload in HARD_CALLS.items():
            if ln != lineage:
                continue
            row = cluster_df[cluster_df["leiden"] == cluster].iloc[0]
            marker_call = load_marker_call(lineage, cluster)
            out = {
                "lineage": lineage,
                "cluster": cluster,
                "final_canonical_label": payload["final_canonical_label"],
                "top_source_l3": row["top_source_l3"],
                "top_core_l3": row["top_core_l3"],
                "top_tissue": row["top_tissue"],
                "n_cells": int(row["n_cells"]),
                "n_suspicious_cells": int(row["n_suspicious_cells"]),
                "basis_zh": payload["basis_zh"],
                "top_markers": marker_call,
            }
            lineage_rows.append(out)
            cluster_rows.append(out)

            sub = cells_df[cells_df["codex_leiden_r1.0"] == cluster].copy()
            sub["final_canonical_label"] = payload["final_canonical_label"]
            sub["basis_zh"] = payload["basis_zh"]
            sub["top_markers"] = marker_call
            cell_frames.append(sub)

        lineage_out = pd.DataFrame(lineage_rows)
        lineage_dir = FINDALL_ROOT / lineage / "tables"
        lineage_dir.mkdir(parents=True, exist_ok=True)
        lineage_out.to_csv(lineage_dir / f"{lineage}_review_cluster_hard_canonical_calls.tsv", sep="\t", index=False)
        pd.concat([x for x in cell_frames if not x.empty and x["lineage"].iloc[0] == lineage], ignore_index=True).to_csv(
            lineage_dir / f"{lineage}_review_cells_hard_canonical_labels.tsv", sep="\t", index=False
        )

    cluster_out = pd.DataFrame(cluster_rows).sort_values(["lineage", "cluster"])
    cell_out = pd.concat(cell_frames, ignore_index=True)
    cluster_out.to_csv(FINDALL_ROOT / "review_cluster_hard_canonical_calls_20260708.tsv", sep="\t", index=False)
    cell_out.to_csv(FINDALL_ROOT / "review_cells_hard_canonical_labels_20260708.tsv", sep="\t", index=False)

    lines = [
        "# Non-stromal review cluster hard canonical calls",
        "",
        "## 原则",
        "",
        "- 这版只做单一主类归并，不保留 hybrid / bridge / state / contamination 这类中间标签。",
        "- 如果 marker 与 canonical class 有冲突，优先回到最接近的 canonical 主类。",
        "",
        "## Hard Calls",
        "",
    ]
    for _, row in cluster_out.iterrows():
        lines.extend(
            [
                f"- `{row['lineage']} cluster {row['cluster']}` -> `{row['final_canonical_label']}`",
                f"  - top source/core: `{row['top_source_l3']}` / `{row['top_core_l3']}`",
                f"  - tissue: `{row['top_tissue']}`; cells: `{row['n_cells']}`; suspicious: `{row['n_suspicious_cells']}`",
                f"  - basis: {row['basis_zh']}",
                f"  - top markers: {row['top_markers']}",
            ]
        )
    (FINDALL_ROOT / "judgment_hard_canonical_zh.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
