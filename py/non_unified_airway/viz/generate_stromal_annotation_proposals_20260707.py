#!/usr/bin/env python3
"""Generate manual-ready stromal annotation proposal tables from review outputs."""

from __future__ import annotations

from pathlib import Path
import pandas as pd
import textwrap


ROOT = Path("/home/h2048/docs/experiments/EXP-20260707-airway-fig2-5-full-panel-review/runtime/stromal_lineages_review_20260707")

CONFIG = {
    "stromal_smc": {
        "recommended_carrier": "source_cluster_id",
        "l3_map": {
            "Muscle_pericyte_pulmonary": ("Muscle_pericyte_pulmonary", "保留原大类名；该支整体稳定，但后续解读要结合组织来源。"),
            "Muscle_smooth_pulmonary": ("Muscle_smooth_pulmonary", "保留原大类名；这轮只在原命名范围内复核，不另造新 umbrella。"),
            "Muscle_pericyte_systemic": ("Muscle_pericyte_systemic", "保留原大类名；主要通过组织来源和 mismatch 提示 upper-airway 偏向。"),
            "Muscle_perivascular_immune_recruiting": ("Muscle_perivascular_immune_recruiting", "保留原大类名；功能语义仍可沿用。"),
            "Peripheral_neuron_like": ("Peripheral_neuron_like", "保留原大类名，但对该标签的生物学解释要保守，作为 contested/review 使用。"),
            "Muscle_smooth_arterial_systemic": ("Muscle_smooth_arterial_systemic", "保留原大类名；是否真能解释为 arterial/systemic 需看组织来源和局部 marker。"),
        },
        "cluster_overrides": {
            "Muscle_smooth_arterial_systemic_c0": {
                "proposed_cluster_annotation": "Peripheral_neuron_like",
                "confidence": "low",
                "recommended_action": "review_before_claim",
                "rationale_zh": "仍留在原标签池内，先按 dominant label 暂挂为 Peripheral_neuron_like；但它以 sinus 为主，且 marker 不足以支持强神经样结论，必须复审。",
            },
            "Muscle_smooth_pulmonary_c0": {
                "proposed_cluster_annotation": "Muscle_smooth_pulmonary",
                "confidence": "medium",
                "recommended_action": "keep_with_note",
                "rationale_zh": "保留原大类名 Muscle_smooth_pulmonary，但 nose 占主导且向 perivascular/neuron-like 漂移，需要在图注里注明 mixed 风险。",
            },
        },
    },
    "stromal_endothelial": {
        "recommended_carrier": "source_cluster_id",
        "l3_map": {
            "Endothelia_vascular_venous_systemic": ("Endothelia_vascular_venous_systemic", "保留原大类名；是否应继续按 systemic 解读要结合组织来源。"),
            "Endothelia_Lymphatic": ("Endothelia_Lymphatic", "保留原大类名；争议主要通过 mixed/review 备注体现。"),
            "Endothelia_vascular_Cap_g": ("Endothelia_vascular_Cap_g", "保留原大类名；上皮外推解释不在本轮改名中完成。"),
            "Endothelia_vascular_Cap_a": ("Endothelia_vascular_Cap_a", "保留原大类名。"),
            "Endothelia_vascular_venous_pulmonary": ("Endothelia_vascular_venous_pulmonary", "保留原大类名；肺偏向由组织来源承载。"),
            "Endothelia_vascular_arterial_pulmonary": ("Endothelia_vascular_arterial_pulmonary", "保留原大类名；肺偏向由组织来源承载。"),
            "Endothelia_vascular_arterial_systemic": ("Endothelia_vascular_arterial_systemic", "保留原大类名；upper-airway 倾向主要写在备注里。"),
        },
        "cluster_overrides": {
            "Endothelia_vascular_venous_systemic_c0": {
                "proposed_cluster_annotation": "Endothelia_vascular_venous_systemic",
                "confidence": "medium",
                "recommended_action": "review_before_claim",
                "rationale_zh": "保留原大类 Endothelia_vascular_venous_systemic，但 nose 中有明显 venous -> lymphatic 漂移，正式结论前需复审。",
            },
            "Endothelia_Lymphatic_c0": {
                "proposed_cluster_annotation": "Endothelia_Lymphatic",
                "confidence": "medium",
                "recommended_action": "keep_with_note",
                "rationale_zh": "保留原大类 Endothelia_Lymphatic，但混入 venous systemic 成分，且 nose 比例高，应在图注里标明 mixed 风险。",
            },
            "Endothelia_vascular_Cap_g_c0": {
                "proposed_cluster_annotation": "Endothelia_vascular_Cap_g",
                "confidence": "medium",
                "recommended_action": "keep_with_note",
                "rationale_zh": "保留原大类 Endothelia_vascular_Cap_g，但该 upper-airway cluster 向 pulmonary arterial/venous 漂移，需写明 mixed 风险。",
            },
        },
    },
    "stromal_fibroblast": {
        "recommended_carrier": "source_cluster_id",
        "l3_map": {
            "Fibro_adventitial": ("Fibro_adventitial", "保留原大类名。"),
            "Fibro_peribronchial": ("Fibro_peribronchial", "保留原大类名；upper-airway 偏向通过组织来源和风险备注体现。"),
            "Fibro_alveolar": ("Fibro_alveolar", "保留原大类名。"),
            "Fibro_myofibroblast": ("Fibro_myofibroblast", "保留原大类名。"),
            "Fibro_stress_activated": ("Fibro_stress_activated", "保留原大类名；carry-over 风险通过 review 备注体现。"),
        },
        "cluster_overrides": {
            "Endothelia_vascular_venous_systemic_c4": {
                "proposed_cluster_annotation": "Fibro_stress_activated",
                "confidence": "low",
                "recommended_action": "review_before_claim",
                "rationale_zh": "保留原大类 Fibro_stress_activated，但 source_cluster_id 仍显示 endothelial 来源，这支必须单列 carry-over review。",
            },
            "Fibro_adventitial_c2": {
                "proposed_cluster_annotation": "Fibro_peribronchial",
                "confidence": "medium",
                "recommended_action": "keep_with_note",
                "rationale_zh": "仍留在原 fibro 命名池内，这支 dominant 已转向 Fibro_peribronchial；但应在说明中强调其来自 upper-airway continuum 重排。",
            },
            "Fibro_adventitial_c1": {
                "proposed_cluster_annotation": "Fibro_adventitial",
                "confidence": "medium",
                "recommended_action": "keep_with_note",
                "rationale_zh": "保留原大类 Fibro_adventitial，但 upper-airway 中混入 peribronchial/alveolar 成分，应在图注中写 mixed 提示。",
            },
        },
    },
}


def auto_confidence(mismatch_fraction_pct: float) -> str:
    if mismatch_fraction_pct >= 50:
        return "low"
    if mismatch_fraction_pct >= 20:
        return "medium"
    return "high"


def auto_action(mismatch_fraction_pct: float) -> str:
    if mismatch_fraction_pct >= 50:
        return "review_before_claim"
    if mismatch_fraction_pct >= 20:
        return "keep_with_note"
    return "stable_candidate"


def build_l3_table(lineage: str, cfg: dict) -> pd.DataFrame:
    rows = []
    for old_label, (new_label, rationale) in cfg["l3_map"].items():
        rows.append(
            {
                "current_label": old_label,
                "proposed_neutral_label": new_label,
                "recommended_carrier": cfg["recommended_carrier"],
                "rationale_zh": rationale,
            }
        )
    df = pd.DataFrame(rows)
    out = ROOT / lineage / "csv" / f"{lineage}_annotation_proposal_L3_zh.tsv"
    df.to_csv(out, sep="\t", index=False)
    return df


def build_cluster_table(lineage: str, cfg: dict, carrier: str, out_name: str, allow_overrides: bool = True) -> pd.DataFrame:
    path = ROOT / lineage / "csv" / f"{lineage}_cluster_annotation_{carrier}.tsv"
    df = pd.read_csv(path, sep="\t")
    rows = []
    for _, row in df.iterrows():
        cluster = row["cluster"]
        dominant = row["dominant_cell_type_L3"]
        proposed = cfg["l3_map"].get(dominant, (dominant, "未匹配到手工 neutral map，先保留 dominant label。"))[0]
        rationale = cfg["l3_map"].get(dominant, (dominant, "未匹配到手工 neutral map，先保留 dominant label。"))[1]
        confidence = auto_confidence(row["mismatch_fraction_pct"])
        action = auto_action(row["mismatch_fraction_pct"])
        if allow_overrides and cluster in cfg["cluster_overrides"]:
            override = cfg["cluster_overrides"][cluster]
            proposed = override["proposed_cluster_annotation"]
            rationale = override["rationale_zh"]
            confidence = override["confidence"]
            action = override["recommended_action"]
        rows.append(
            {
                "cluster": cluster,
                "n_cells": row["n_cells"],
                "mismatch_fraction_pct": row["mismatch_fraction_pct"],
                "dominant_cell_type_L3": dominant,
                "dominant_tissue": row["dominant_tissue"],
                "carrier": carrier,
                "proposed_cluster_annotation": proposed,
                "confidence": confidence,
                "recommended_action": action,
                "rationale_zh": rationale,
            }
        )
    out_df = pd.DataFrame(rows).sort_values(["confidence", "mismatch_fraction_pct", "n_cells"], ascending=[True, False, False])
    out = ROOT / lineage / "csv" / out_name
    out_df.to_csv(out, sep="\t", index=False)
    return out_df


def write_judgment_md() -> None:
    text = textwrap.dedent(
        """\
        # Stromal annotation relisting judgment (2026-07-07)

        ## 总判断

        - 三条 stromal lineage 都不建议从最粗的 `leiden` 直接重命名；默认主 carrier 应优先使用 `source_cluster_id`，scanvi UMAP 上单独重跑的 `leiden_scanvi_r1p0` 作为新的观察层，`leiden_bbknn` 不再作为默认视角。
        - 本轮“重新列注释”的约束是：不新造大的 umbrella 名称，主标签尽量落回原有命名范围；风险、混合度和组织偏向主要通过 `confidence / recommended_action / rationale_zh` 表达。
        - `stromal_smc` 最需要保守命名：这轮先不改原大类名，重点是把 `Peripheral_neuron_like`、`pulmonary/systemic` 的可疑解释降到 review 层。
        - `stromal_endothelial` 可以做中度细分，但本轮仍保留原 venous/lymphatic/capillary 大类名，争议主要写在备注里。
        - `stromal_fibroblast` 也先保留原 fibro 大类名；carry-over 风险单独标出来，但不直接改写主标签体系。

        ## 推荐 carrier

        - `stromal_smc`: `source_cluster_id` 主用，`leiden_scanvi_r1p0` 用于 scanvi UMAP 上逐簇复核。
        - `stromal_endothelial`: `source_cluster_id` 主用，`leiden_scanvi_r1p0` 用于观察 scanvi 结构是否把 venous/lymphatic/capillary 争议拆开。
        - `stromal_fibroblast`: `source_cluster_id` 主用，`leiden_scanvi_r1p0` 用于观察 upper-airway continuum 被切出的轮廓。

        ## 这轮最重要的新结论

        1. `stromal_smc`
        - `leiden_bbknn` 对 SMC 太粗，单个 cluster 吞掉了约 96% 细胞，不适合作为重注释主 carrier。
        - `source_cluster_id` 把 SMC 拆成 12 个稳定子群，更适合人工复核。
        - `Muscle_smooth_arterial_systemic_c0` 这支最值得优先复审：它以 sinus 为主，但 core 端大比例写成 `Peripheral_neuron_like`，marker 不支持强神经样解释；本轮仍保留在原标签池里。

        2. `stromal_endothelial`
        - 上游 `venous_systemic -> lymphatic` 和 `cap_g -> pulmonary arterial/venous` 是最核心的 remap 风险。
        - `source_cluster_id` 拆出的 endothelial 子群在 scanvi UMAP 上基本有独立空间位置，因此比 `leiden_bbknn` 更适合当重注释主表。
        - `Endothelia_vascular_venous_systemic_c0` 与 `Endothelia_Lymphatic_c0` 应保留 contested/mixed 标记，不能直接当 manuscript-safe 结论，但主大类名先不改。

        3. `stromal_fibroblast`
        - `Fibro_adventitial_c2` 在 nose/sinus 明显往 `Fibro_peribronchial` 收口，更像 upper-airway fibro continuum 内部重排，而不是新的强确定性细胞类型。
        - `Endothelia_vascular_venous_systemic_c4 -> Fibro_stress_activated` 这支应优先单列为 carry-over review；但本轮仍保留 `Fibro_stress_activated` 这一原大类名。
        - fibro 这支本轮不改成新的 umbrella 体系，而是在 `adventitial / peribronchial / alveolar / myofibroblast / stress_activated` 原范围内复核。

        ## 输出文件

        - 每条 lineage 的 L3 neutral map：
          - `stromal_smc/csv/stromal_smc_annotation_proposal_L3_zh.tsv`
          - `stromal_endothelial/csv/stromal_endothelial_annotation_proposal_L3_zh.tsv`
          - `stromal_fibroblast/csv/stromal_fibroblast_annotation_proposal_L3_zh.tsv`
        - 每条 lineage 的 cluster proposal：
          - `*/csv/*_cluster_annotation_proposal_zh.tsv`
          - `*/csv/*_cluster_annotation_leiden_scanvi_r1p0_proposal_zh.tsv`
        """
    )
    (ROOT / "judgment_zh.md").write_text(text, encoding="utf-8")


def main() -> None:
    for lineage, cfg in CONFIG.items():
        build_l3_table(lineage, cfg)
        build_cluster_table(
            lineage,
            cfg,
            carrier="source_cluster_id",
            out_name=f"{lineage}_cluster_annotation_proposal_zh.tsv",
            allow_overrides=True,
        )
        build_cluster_table(
            lineage,
            cfg,
            carrier="leiden_scanvi_r1p0",
            out_name=f"{lineage}_cluster_annotation_leiden_scanvi_r1p0_proposal_zh.tsv",
            allow_overrides=False,
        )
    write_judgment_md()


if __name__ == "__main__":
    main()
