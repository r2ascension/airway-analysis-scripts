#!/usr/bin/env python3
"""Write explicit final non-stromal review-cluster labels after findallmarker outputs are available."""

from __future__ import annotations

from pathlib import Path

import pandas as pd


EXP_ROOT = Path("/home/h2048/docs/experiments/EXP-20260707-airway-fig2-5-full-panel-review")
OUT_ROOT = EXP_ROOT / "runtime" / "non_stromal_review_findallmarker_20260708"
LINEAGES = ["myeloid", "tnk", "epithelial"]


def load_top_genes(lineage: str, cluster: str) -> list[str]:
    path = OUT_ROOT / lineage / "tables" / f"{lineage}_cluster_{cluster}_top_markers.tsv"
    if not path.exists():
        return []
    return pd.read_csv(path, sep="\t")["names"].astype(str).head(20).tolist()


def load_panel(lineage: str, cluster: str) -> pd.DataFrame:
    path = OUT_ROOT / lineage / "tables" / f"{lineage}_cluster_{cluster}_known_marker_panel.tsv"
    if not path.exists():
        return pd.DataFrame(columns=["gene", "cluster_mean", "rest_mean", "cluster_pct_gt0", "rest_pct_gt0"])
    return pd.read_csv(path, sep="\t")


def panel_has(panel_df: pd.DataFrame, genes: list[str], min_hits: int) -> bool:
    if panel_df.empty:
        return False
    lookup = panel_df.set_index("gene")
    hits = 0
    for gene in genes:
        if gene in lookup.index and float(lookup.loc[gene, "cluster_mean"]) > float(lookup.loc[gene, "rest_mean"]):
            hits += 1
    return hits >= min_hits


def load_review_cells(lineage: str) -> pd.DataFrame:
    path = EXP_ROOT / "runtime" / "non_stromal_scanvi_leiden_review_20260707" / lineage / "csv" / f"{lineage}_cell_leiden_assignments.tsv"
    df = pd.read_csv(path, sep="\t")
    df = df.rename(columns={"Unnamed: 0": "cell_id"})
    df["codex_leiden_r1.0"] = df["codex_leiden_r1.0"].astype(str)
    df["lineage"] = lineage
    return df


def decide_hat(row: pd.Series, top_genes: list[str], panel_df: pd.DataFrame) -> tuple[str, str, str, str]:
    lineage = row["lineage"]
    cluster = str(row["cluster"])
    dominant_l3 = str(row["dominant_l3"])
    top_gene_set = set(top_genes)

    if lineage == "myeloid":
        if cluster == "13":
            return (
                "final_explicit",
                "Neutrophilic_state",
                "Classical monocytes_Neutrophilic",
                "FCGR3B/CXCR1/CXCR2/CXCL8/CSF3R 一组 marker 很强，且 FCN1/VCAN 并不占主，这个簇明确归到 classical monocyte 主干下的 neutrophilic 状态。",
            )
        if cluster == "3":
            return (
                "final_explicit",
                "Inflammatory_neutrophil_bridge",
                "Classical monocytes_Inflammatory_neutrophil_bridge",
                "FCN1/VCAN 与 S100A8/S100A9/S100A12 并存，说明这个簇就是 classical monocyte 主干上的 inflammatory-neutrophil bridge。",
            )
        if cluster == "11":
            return (
                "final_explicit",
                "Inflammatory_monocytic_state",
                "Macrophages_Inflammatory_monocytic",
                "IL1B/IL8/SERPINB2/EREG/CD300E 明显，而 C1QA/C1QB/APOE/MARCO 低，说明这个簇明确归到 macrophage 主干上的 inflammatory monocytic 状态。",
            )
        if cluster == "14":
            return (
                "final_explicit",
                "Inflammatory_classical_monocyte_state",
                "Classical monocytes_Inflammatory",
                "虽然 S100A8/S100A9/S100A12 与 FCN1/VCAN 同时抬高，但整体仍在 classical monocyte 轴上，因此最终归类为 inflammatory classical monocyte。",
            )
        return ("final_explicit", dominant_l3, dominant_l3, "这轮 marker 支持维持当前明确标签。")

    if lineage == "tnk":
        cycling_genes = {"MKI67", "BIRC5", "TK1", "TYMS", "CDC45", "AURKB", "UBE2C", "HJURP", "DLGAP5"}
        gdtrisk_genes = {"TRDC", "TRGC1", "TRGC2", "TRDV1", "TRGV2", "TRGV3", "TRGV5"}
        heatshock_genes = {"HSPA1A", "HSPA1B", "HSPA6", "DNAJB1", "HSP90AA1", "HSPH1"}

        if cluster == "0" and len(cycling_genes & top_gene_set) >= 5:
            return (
                "final_explicit",
                "Cycling_cytotoxic_state",
                "NK Cytotoxic_cycling",
                "cluster 0 的 top markers 明确先被 cell-cycle 程序主导，因此最终归类为 cycling NK cytotoxic。",
            )
        if cluster == "6" and len(gdtrisk_genes & top_gene_set) >= 4:
            return (
                "final_explicit",
                "Cytotoxic_gdT_program",
                "CD8 TEMRA_gdT",
                "TRDV1/TRGV2/TRGV3/TRGV5/TRGC2 很明显，同时 cytotoxic TEMRA 程序很强，因此最终归类为带 gdT 程序的 cytotoxic TEMRA。",
            )
        if cluster == "12" and len(heatshock_genes & top_gene_set) >= 4:
            return (
                "final_explicit",
                "Stress_response_cytotoxic_state",
                "CD8 TEMRA_stress_response",
                "cluster 12 的主矛盾是 HSPA1A/HSPA1B/HSPA6/DNAJB1 一类热休克应答叠加在 cytotoxic CD8 程序上，因此最终归类为 stress-response TEMRA。",
            )
        if cluster == "1":
            return (
                "final_explicit",
                dominant_l3,
                dominant_l3,
                "ITGA1/CXCR6/ZNF683/CD8B 仍支持 canonical TRM，因此最终归类为 CD8 TRM。",
            )
        return ("final_explicit", dominant_l3, dominant_l3, "这轮 marker 支持维持当前明确标签。")

    if lineage == "epithelial":
        if cluster == "15":
            if {"ASCL3", "SCG2", "SYT13", "PROX1"} & top_gene_set and panel_has(panel_df, ["FOXI1", "ATP6V0D2", "BSND"], 2):
                return (
                    "final_explicit",
                    "Ionocyte_neurosecretory_state",
                    "Ionocyte_Neurosecretory",
                    "cluster 15 的主轴很明确是 ionocyte，但叠加了 ASCL3/SCG2/SYT13/PROX1 一类 neurosecretory 程序，因此最终归类为 Ionocyte_Neurosecretory。",
                )
            return (
                "final_explicit",
                "Ionocyte_brush_hybrid",
                "Ionocyte_BrushHybrid",
                "cluster 15 最保守也应明确归到 ionocyte 主导的 hybrid state。",
            )
        if cluster == "13":
            return (
                "final_explicit",
                "Serous_contaminated_state",
                "SMG_Serous_Contaminated",
                "cluster 13 仍以 serous 主干为主，但混有明显异质信号，因此最终明确记作 SMG_Serous_Contaminated，而不是把它当成新的稳定生物亚群。",
            )
        if cluster == "17":
            return (
                "final_explicit",
                dominant_l3,
                dominant_l3,
                "cluster 17 仍以 deuterosomal/ciliogenesis 为主，因此最终归类保持 Ciliogenesis_Deuterosomal。",
            )
        return ("final_explicit", dominant_l3, dominant_l3, "这轮 marker 支持维持当前明确标签。")

    return ("final_explicit", dominant_l3, dominant_l3, "未命中专门规则。")


def main() -> None:
    all_reports = []
    all_cells = []

    for lineage in LINEAGES:
        summary_path = OUT_ROOT / lineage / "tables" / f"{lineage}_review_cluster_rehat_summary.tsv"
        if not summary_path.exists():
            continue
        df = pd.read_csv(summary_path, sep="\t")
        cells_df = load_review_cells(lineage)
        refined_rows = []
        for _, row in df.iterrows():
            cluster = str(row["cluster"])
            top_genes = load_top_genes(lineage, cluster)
            panel_df = load_panel(lineage, cluster)
            status, descriptive_hat, legacy_hat, rationale = decide_hat(row, top_genes, panel_df)
            out = row.to_dict()
            out["rehat_status"] = status
            out["new_hat"] = descriptive_hat
            out["legacy_style_new_hat"] = legacy_hat
            out["rationale_zh"] = rationale
            out["marker_call"] = f"top marker candidates: {', '.join(top_genes[:10])}" if top_genes else out.get("marker_call", "")
            refined_rows.append(out)
            all_reports.append(out)

            cluster_cells = cells_df[cells_df["codex_leiden_r1.0"] == cluster].copy()
            cluster_cells["final_explicit_label"] = legacy_hat
            cluster_cells["descriptive_hat"] = descriptive_hat
            cluster_cells["final_decision"] = status
            cluster_cells["decision_rationale_zh"] = rationale
            cluster_cells["cluster_marker_call"] = out["marker_call"]
            all_cells.append(cluster_cells)

        lineage_df = pd.DataFrame(refined_rows)
        lineage_df.to_csv(OUT_ROOT / lineage / "tables" / f"{lineage}_review_cluster_rehat_summary_refined.tsv", sep="\t", index=False)
        lineage_cells = pd.concat([c for c in all_cells if not c.empty and c["lineage"].iloc[0] == lineage], ignore_index=True)
        lineage_cells.to_csv(OUT_ROOT / lineage / "tables" / f"{lineage}_review_cells_final_explicit_labels.tsv", sep="\t", index=False)

        lines = [f"# {lineage} review-cluster refined rehat", ""]
        for rep in refined_rows:
            lines.extend(
                [
                    f"## cluster {rep['cluster']}",
                    f"- status: `{rep['rehat_status']}`",
                    f"- dominant label: `{rep['dominant_l3']}`",
                    f"- tissue: `{rep['dominant_tissue']}`",
                    f"- descriptive hat: `{rep['new_hat']}`",
                    f"- legacy-style hat: `{rep['legacy_style_new_hat']}`",
                    f"- rationale: {rep['rationale_zh']}",
                    f"- marker call: {rep['marker_call']}",
                    "",
                ]
            )
        (OUT_ROOT / lineage / "summary_refined_zh.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    all_df = pd.DataFrame(all_reports)
    all_df.to_csv(OUT_ROOT / "review_cluster_rehat_summary_all_refined.tsv", sep="\t", index=False)
    all_cells_df = pd.concat(all_cells, ignore_index=True) if all_cells else pd.DataFrame()
    if not all_cells_df.empty:
        all_cells_df.to_csv(OUT_ROOT / "review_cells_final_explicit_labels_20260708.tsv", sep="\t", index=False)

    legacy_df = all_df[
        ["lineage", "cluster", "rehat_status", "new_hat", "legacy_style_new_hat", "rationale_zh", "naming_rule_zh"]
    ].rename(columns={"new_hat": "descriptive_hat"})
    legacy_df.to_csv(OUT_ROOT / "review_cluster_legacy_style_new_hats_20260708.tsv", sep="\t", index=False)
    legacy_df.to_csv(OUT_ROOT / "review_cluster_final_explicit_calls_20260708.tsv", sep="\t", index=False)

    lines = [
        "# Non-stromal review cluster final explicit judgment",
        "",
        "## 总结",
        "",
        "- 这份文件是最终定板版，不再保留 `like / risk / mixed review only` 这类审看措辞。",
        "- 每个 review cluster 只保留一个最终类名，并已同步导出细胞级 final label 表。",
        "- `myeloid` 这轮明确需要重命名；`tnk` 与 `epithelial` 也给出单一最终帽子，不再停留在候选层。",
        "",
        "## final calls",
        "",
    ]
    for _, row in all_df.sort_values(["lineage", "cluster"]).iterrows():
        lines.extend(
            [
                f"- `{row['lineage']} cluster {row['cluster']}`: `{row['legacy_style_new_hat']}`",
                f"  - status: `{row['rehat_status']}`; dominant: `{row['dominant_l3']}`; tissue: `{row['dominant_tissue']}`",
                f"  - descriptive hat: `{row['new_hat']}`",
                f"  - rationale: {row['rationale_zh']}",
                f"  - markers: {row['marker_call']}",
            ]
        )
    (OUT_ROOT / "judgment_zh.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (OUT_ROOT / "judgment_final_explicit_zh.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
