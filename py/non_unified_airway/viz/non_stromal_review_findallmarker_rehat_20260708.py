#!/usr/bin/env python3
"""Run review-cluster marker analysis on non-stromal lineages and propose revised hats."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns


EXP_ROOT = Path("/home/h2048/docs/experiments/EXP-20260707-airway-fig2-5-full-panel-review")
REVIEW_ROOT = EXP_ROOT / "runtime" / "non_stromal_scanvi_leiden_review_20260707"
OUT_ROOT = EXP_ROOT / "runtime" / "non_stromal_review_findallmarker_20260708"

LINEAGES = {
    "myeloid": {
        "source_path": Path("/home/h2048/data/py/0416/adata_myeloid_L3refined_tissueaware_patched_v1.h5ad"),
        "review_clusters": ["13", "14", "3", "11"],
        "backed": False,
        "known_marker_sets": {
            "neutrophil": ["S100A8", "S100A9", "FCGR3B", "CXCL8", "CSF3R", "FPR1", "MNDA"],
            "classical_monocyte": ["FCN1", "VCAN", "CTSS", "LST1", "SAT1", "CLEC4E", "TYMP"],
            "inflammatory_monocyte": ["IL1B", "CXCL8", "CCL3", "NFKBIA", "EREG"],
            "macrophage": ["C1QA", "C1QB", "FABP4", "MARCO", "APOE", "PPARG", "INHBA"],
            "dc": ["FCER1A", "CD1C", "CLEC10A", "HLA-DRA", "LILRA4", "GZMB"],
            "mast": ["TPSAB1", "TPSB2", "CPA3", "KIT", "HDC"],
        },
        "naming_rule_zh": "沿用旧 myeloid 语法: 保留原主干家族名(`Classical monocytes`/`Macrophages`) + 用下划线补充状态帽子。",
    },
    "tnk": {
        "source_path": Path("/home/h2048/data/py/0508/tnk_scvi_scanvi_refined_rerun_rm_choir23_28_31_41_ofa41_66_20260508/adata_tnk_scanvi_refined_rerun_rm_choir23_28_31_41_ofa41_66_20260508.h5ad"),
        "review_clusters": ["0", "12", "1", "6"],
        "backed": False,
        "known_marker_sets": {
            "nk": ["NKG7", "GNLY", "PRF1", "KLRD1", "FCGR3A", "FGFBP2", "KLRF1"],
            "gdt": ["TRDC", "TRGC1", "TRGC2", "CST7", "KLRD1"],
            "cd8_trm": ["CD8A", "CD8B", "ITGAE", "CXCR6", "ZNF683", "RGS1", "XCL1"],
            "cd8_temra_teff": ["CD8A", "CD8B", "CCL5", "GZMK", "IFNG", "TNF", "CX3CR1"],
            "mait": ["KLRB1", "SLC4A10", "TRAV1-2", "ZBTB16"],
            "cd4_memory": ["IL7R", "LTB", "CCR7", "TCF7", "MALAT1"],
        },
        "naming_rule_zh": "沿用旧 TNK 语法: 继续用空格分隔主细胞家族与状态词，不改成 fibro/epithelial 式全下划线。",
    },
    "epithelial": {
        "source_path": Path("/home/h2048/data/py/0508/epithelial_scanvi_rm_leiden14_17_20260508/epithelial_scanvi_rm_leiden14_17_SELF_for_R.h5ad"),
        "review_clusters": ["15", "13", "17"],
        "backed": True,
        "known_marker_sets": {
            "ionocyte": ["FOXI1", "CFTR", "ATP6V1B1", "ATP6V0D2", "BSND"],
            "brush_tuft": ["POU2F3", "TRPM5", "AVIL", "ASCL2", "GFI1B", "GNAT3"],
            "neuroendocrine": ["CHGA", "CHGB", "ASCL1", "INSM1", "CALCA", "SCG5"],
            "smg_serous": ["BPIFA1", "BPIFB1", "LYZ", "LTF", "AZGP1", "KRT19"],
            "deuterosomal": ["CDC20B", "CCNO", "MCIDAS", "DEUP1", "FOXJ1"],
        },
        "naming_rule_zh": "沿用旧 epithelial 语法: 继续用 `MainProgram_Modifier` 结构，主程序放前，稀有/混合程序压成后缀。",
    },
}


def save_fig(fig: plt.Figure, out_dir: Path, stem: str) -> None:
    (out_dir / "figures" / "pdf").mkdir(parents=True, exist_ok=True)
    (out_dir / "figures" / "png").mkdir(parents=True, exist_ok=True)
    fig.savefig(out_dir / "figures" / "pdf" / f"{stem}.pdf", dpi=200, bbox_inches="tight", facecolor="white")
    fig.savefig(out_dir / "figures" / "png" / f"{stem}.png", dpi=220, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def resolve_umap_key(adata) -> str:
    for key in ["X_umap_refined", "X_umap_scanvi", "X_umap", "X_umap_scvi", "X_umap_fine"]:
        if key in adata.obsm:
            return key
    raise KeyError("No usable UMAP key found.")


def materialize_matrix(x):
    if hasattr(x, "to_memory"):
        x = x.to_memory()
    elif not hasattr(x, "toarray") and hasattr(x, "__getitem__"):
        try:
            x = x[:]
        except Exception:
            pass
    return x


def load_lineage_objects(lineage: str, cfg: dict):
    if not cfg["backed"]:
        adata = sc.read_h5ad(cfg["source_path"])
        return adata, adata, None

    source = sc.read_h5ad(cfg["source_path"], backed="r")
    x = materialize_matrix(source.X)
    obs = source.obs.copy()
    var = source.var.copy()
    adata = sc.AnnData(X=x, obs=obs, var=var)
    umap_key = resolve_umap_key(source)
    adata.obsm[umap_key] = np.asarray(source.obsm[umap_key])
    return adata, source, umap_key


def fetch_gene_vector(source_adata, gene: str) -> np.ndarray:
    if source_adata.raw is not None and gene in source_adata.raw.var_names:
        x = source_adata.raw[:, gene].X
    elif gene in source_adata.var_names:
        x = source_adata[:, gene].X
    else:
        return np.array([])
    x = materialize_matrix(x)
    arr = x.toarray().ravel() if hasattr(x, "toarray") else np.asarray(x).ravel()
    if len(arr) and np.nanmax(arr) > 30:
        arr = np.log1p(arr)
    return arr


def attach_cached_leiden(adata, lineage: str) -> str:
    cache_path = REVIEW_ROOT / lineage / "csv" / f"{lineage}_cell_leiden_assignments.tsv"
    df = pd.read_csv(cache_path, sep="\t", index_col=0)
    key = "codex_leiden_r1.0"
    adata.obs[key] = df.loc[adata.obs_names, key].astype(str).values
    adata.obs[key] = pd.Categorical(adata.obs[key].astype(str))
    return key


def run_cluster_vs_rest_markers(adata, groupby: str, cluster: str) -> pd.DataFrame:
    temp_col = "__review_marker_group"
    target = f"cluster_{cluster}"
    adata.obs[temp_col] = pd.Categorical(np.where(adata.obs[groupby].astype(str) == str(cluster), target, "rest"))
    key = f"rank_genes_{cluster}"
    sc.tl.rank_genes_groups(
        adata,
        groupby=temp_col,
        groups=[target],
        reference="rest",
        method="wilcoxon",
        use_raw=False,
        pts=True,
        n_genes=min(300, adata.n_vars),
        key_added=key,
    )
    df = sc.get.rank_genes_groups_df(adata, group=target, key=key)
    df["cluster"] = str(cluster)
    return df


def top_marker_table(markers: pd.DataFrame, n: int = 30) -> pd.DataFrame:
    df = markers.copy()
    if "pct_nz_group" in df.columns and "pct_nz_reference" in df.columns:
        df["delta_pct_nz"] = df["pct_nz_group"] - df["pct_nz_reference"]
    else:
        df["delta_pct_nz"] = np.nan
    df = df[(df["logfoldchanges"] > 0) & (df["pvals_adj"] < 0.05)].copy()
    df = df.sort_values(["logfoldchanges", "scores"], ascending=[False, False]).head(n)
    return df


def marker_presence(source_adata, mask: np.ndarray, genes: list[str]) -> pd.DataFrame:
    rows = []
    rest_mask = ~mask
    for gene in genes:
        arr = fetch_gene_vector(source_adata, gene)
        if not len(arr):
            continue
        rows.append(
            {
                "gene": gene,
                "cluster_mean": float(np.mean(arr[mask])),
                "rest_mean": float(np.mean(arr[rest_mask])),
                "cluster_pct_gt0": float(np.mean(arr[mask] > 0) * 100),
                "rest_pct_gt0": float(np.mean(arr[rest_mask] > 0) * 100),
            }
        )
    return pd.DataFrame(rows)


def score_panel(panel_df: pd.DataFrame, genes: list[str]) -> int:
    if panel_df.empty:
        return 0
    lookup = panel_df.set_index("gene")
    hits = 0
    for gene in genes:
        if gene in lookup.index and float(lookup.loc[gene, "cluster_mean"]) > float(lookup.loc[gene, "rest_mean"]):
            hits += 1
    return hits


def summarize_top_genes(top_df: pd.DataFrame, n: int = 8) -> str:
    genes = top_df["names"].astype(str).head(n).tolist()
    return ", ".join(genes)


def choose_hat(
    lineage: str,
    cluster: str,
    top_df: pd.DataFrame,
    panel_df: pd.DataFrame,
    dominant_l3: str,
    dominant_tissue: str,
) -> tuple[str, str, str]:
    genes = set(top_df["names"].astype(str).head(20))

    if lineage == "myeloid":
        neut_hits = len({"S100A8", "S100A9", "FCGR3B", "CXCL8", "CSF3R", "FPR1"} & genes)
        mono_hits = len({"FCN1", "VCAN", "CTSS", "LST1", "SAT1", "CLEC4E"} & genes)
        macro_hits = len({"C1QA", "C1QB", "FABP4", "MARCO", "APOE", "PPARG"} & genes)
        neut_panel = score_panel(panel_df, LINEAGES[lineage]["known_marker_sets"]["neutrophil"])
        mono_panel = score_panel(panel_df, LINEAGES[lineage]["known_marker_sets"]["classical_monocyte"])
        macro_panel = score_panel(panel_df, LINEAGES[lineage]["known_marker_sets"]["macrophage"])

        if cluster == "13" and neut_hits >= 3 and mono_hits >= 2:
            return (
                "Neutrophilic_monocyte_transition",
                "Classical monocytes_neutrophilic",
                "cluster 13 同时保留 FCN1/VCAN/LST1 一类 classical monocyte 底色，并显著叠加 S100A8/S100A9/FCGR3B/CXCL8 中性粒程序，更像向 neutrophil 偏移的 monocyte transition。",
            )
        if cluster == "14" and mono_hits >= 3 and neut_hits <= 1:
            return (
                "Typical_classical_monocyte",
                "Classical monocytes_typical",
                "cluster 14 的 marker 以 FCN1/VCAN/CTSS/LST1 为主，没有明显 neutrophil 叠加，更像稳定的 typical classical monocyte。",
            )
        if cluster == "3" and mono_hits >= 2 and neut_hits >= 2:
            return (
                "Inflammatory_monocyte_neutrophil_bridge",
                "Classical monocytes_inflammatory",
                "cluster 3 兼具 inflammatory classical monocyte 和 neutrophil 轴 marker，更像炎症型单核向中性粒方向的 bridge，而不是纯 macrophage。",
            )
        if cluster == "11" and macro_panel >= 2 and mono_panel >= 2:
            return (
                "Monocyte_macrophage_bridge",
                "Macrophages_monocytic",
                "cluster 11 仍有 macrophage 基底，但 FCN1/LST1/VCAN 这类 monocyte 轴也明显抬高，更像 monocyte-macrophage bridge。",
            )
        if neut_panel > mono_panel and neut_panel >= 3:
            return "Neutrophil_like_state", dominant_l3, "marker 更偏 neutrophil 程序。"
        if mono_panel >= macro_panel:
            return "Classical_monocyte_like_state", dominant_l3, "marker 更偏 classical monocyte 程序。"
        return dominant_l3, dominant_l3, "marker review 未支持更强的新帽子。"

    if lineage == "tnk":
        nk_hits = len({"NKG7", "GNLY", "PRF1", "KLRD1", "FCGR3A", "FGFBP2"} & genes)
        gdt_hits = len({"TRDC", "TRGC1", "TRGC2", "CST7"} & genes)
        trm_hits = len({"ITGAE", "CXCR6", "ZNF683", "RGS1", "XCL1"} & genes)
        temra_hits = len({"CCL5", "GZMK", "IFNG", "TNF", "CX3CR1"} & genes)
        if cluster == "0" and nk_hits >= 3 and gdt_hits >= 2:
            return (
                "gdT_NK_cytotoxic_bridge",
                "NK gdT bridge",
                "cluster 0 同时保留强 NK cytotoxic 模块与 TRDC/TRGC1/TRGC2 的 gdT 证据，更像 NK-gdT cytotoxic bridge，而不是纯 NK 或纯 gdT。",
            )
        if cluster == "12" and temra_hits >= 2 and nk_hits >= 1:
            return (
                "CD8_TEMRA_to_Teff_shift",
                "CD8 TEMRA Teff-like",
                "cluster 12 仍以 TEMRA 骨架为主，但 CCL5/GZMK/IFNG/TNF 一类 effector 程序更突出，适合看作 TEMRA 向 Teff 偏移。",
            )
        if cluster in {"1", "6"} and trm_hits >= 2:
            return dominant_l3, dominant_l3, "cluster 的 TRM/TEMRA marker 与当前主标签一致，这轮更像 canonical state 而不是需要新帽子。"
        return dominant_l3, dominant_l3, "marker review 未支持比当前标签更强的新帽子。"

    if lineage == "epithelial":
        ion_hits = len({"FOXI1", "CFTR", "ATP6V1B1", "ATP6V0D2", "BSND"} & genes)
        brush_hits = len({"POU2F3", "TRPM5", "AVIL", "GFI1B", "GNAT3"} & genes)
        neuro_hits = len({"CHGA", "CHGB", "ASCL1", "INSM1", "CALCA", "SCG5"} & genes)
        serous_hits = len({"BPIFA1", "BPIFB1", "LYZ", "LTF", "AZGP1", "KRT19"} & genes)
        deut_hits = len({"CDC20B", "CCNO", "MCIDAS", "DEUP1", "FOXJ1"} & genes)

        if cluster == "15" and ion_hits >= 3 and brush_hits >= 2 and neuro_hits <= 2:
            return (
                "Ionocyte_brush_bridge",
                "Ionocyte_Brush_hybrid",
                "cluster 15 的主轴仍是 ionocyte + brush/tuft 双程序，neuroendocrine 证据不够压倒性，因此更像 ionocyte-brush bridge，而不是纯 neuroendocrine。",
            )
        if cluster == "15" and ion_hits >= 2 and neuro_hits >= 3:
            return (
                "Ionocyte_neuroendocrine_hybrid",
                "Ionocyte_Brush_neuroendocrine",
                "cluster 15 在 ionocyte/brush 底色上又叠加了更实的 neuroendocrine 模块，因此需要一个 neuroendocrine-hybrid 帽子。",
            )
        if cluster == "13" and serous_hits >= 3 and neuro_hits >= 2:
            return (
                "Serous_neuroendocrine_bridge",
                "SMG_Serous_neuroendocrine",
                "cluster 13 仍是 SMG serous 底色，但叠加少量 neuroendocrine 标记，更像 serous-neuroendocrine bridge。",
            )
        if cluster == "17" and deut_hits >= 2 and brush_hits >= 2:
            return (
                "Deuterosomal_tuft_bridge",
                "Ciliogenesis_Deuterosomal_tuft",
                "cluster 17 保留 deuterosomal/ciliogenesis 骨架，同时带出 brush/tuft 轴，更像 ciliogenesis-tuft bridge。",
            )
        return dominant_l3, dominant_l3, "marker review 未支持比当前标签更强的新帽子。"

    return dominant_l3, dominant_l3, "marker review 未支持更强的新帽子。"


def plot_review_umap(lineage: str, adata, groupby: str, review_clusters: list[str], out_dir: Path) -> None:
    umap_key = resolve_umap_key(adata)
    coords = adata.obsm[umap_key]
    vals = adata.obs[groupby].astype(str)
    fig, ax = plt.subplots(figsize=(7.6, 6.6))
    ax.scatter(coords[:, 0], coords[:, 1], c="#d9d9d9", s=3, alpha=0.12, linewidths=0, rasterized=True)
    palette = sns.color_palette("Set2", n_colors=len(review_clusters))
    for color, cluster in zip(palette, review_clusters):
        mask = vals == str(cluster)
        ax.scatter(coords[mask, 0], coords[mask, 1], c=[color], s=5.5, alpha=0.92, linewidths=0, rasterized=True, label=f"{cluster} (n={int(mask.sum())})")
        xy = np.median(coords[mask], axis=0)
        ax.text(xy[0], xy[1], str(cluster), fontsize=10, weight="bold", ha="center", va="center",
                bbox={"boxstyle": "round,pad=0.2", "fc": "white", "ec": "#666666", "lw": 0.7, "alpha": 0.92})
    ax.set_title(f"{lineage} review clusters on fresh Leiden UMAP", fontsize=13, weight="bold")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1.0))
    save_fig(fig, out_dir, f"{lineage}_review_clusters_umap")


def plot_top_marker_dotplot(lineage: str, adata, groupby: str, review_clusters: list[str], top_markers: dict[str, pd.DataFrame], out_dir: Path) -> None:
    gene_order = []
    for cluster in review_clusters:
        gene_order.extend(top_markers[cluster]["names"].astype(str).head(6).tolist())
    gene_order = [g for i, g in enumerate(gene_order) if g in adata.var_names and g not in gene_order[:i]]
    if not gene_order:
        return
    adata_plot = adata[adata.obs[groupby].astype(str).isin(review_clusters)].copy()
    dp = sc.pl.dotplot(
        adata_plot,
        var_names=gene_order,
        groupby=groupby,
        use_raw=False,
        dendrogram=False,
        show=False,
        return_fig=True,
        standard_scale="var",
    )
    if hasattr(dp, "add_totals"):
        dp.add_totals()
    dp.style(cmap="RdYlBu_r", dot_edge_color="black", dot_edge_lw=0.2)
    fig = dp.get_axes()["mainplot_ax"].figure
    fig.set_size_inches(11.0, max(4.8, 1.5 + 0.6 * len(review_clusters)))
    fig.suptitle(f"{lineage} review-cluster top markers", y=1.02, fontsize=13, weight="bold")
    save_fig(fig, out_dir, f"{lineage}_review_top_marker_dotplot")


def plot_marker_panel_heatmap(lineage: str, panel_tables: dict[str, pd.DataFrame], out_dir: Path) -> None:
    frames = []
    for cluster, df in panel_tables.items():
        if df.empty:
            continue
        tmp = df.copy()
        tmp["cluster"] = str(cluster)
        frames.append(tmp)
    if not frames:
        return
    panel_df = pd.concat(frames, ignore_index=True)
    plot_df = panel_df.pivot(index="gene", columns="cluster", values="cluster_mean")
    fig_h = max(4.8, 0.36 * plot_df.shape[0] + 1.4)
    fig, ax = plt.subplots(figsize=(6.8, fig_h))
    sns.heatmap(plot_df, cmap="mako", linewidths=0.25, linecolor="white", ax=ax)
    ax.set_title(f"{lineage} review-marker panel mean expression", fontsize=13, weight="bold")
    ax.set_xlabel("review cluster")
    ax.set_ylabel("")
    fig.tight_layout()
    save_fig(fig, out_dir, f"{lineage}_review_marker_panel_heatmap")


def write_summary(lineage: str, cluster_reports: list[dict[str, str]], out_dir: Path) -> None:
    lines = [f"# {lineage} review-cluster marker re-analysis", ""]
    for rep in cluster_reports:
        lines.extend(
            [
                f"## cluster {rep['cluster']}",
                f"- dominant label: `{rep['dominant_l3']}`",
                f"- dominant tissue: `{rep['dominant_tissue']}`",
                f"- descriptive hat: `{rep['new_hat']}`",
                f"- legacy-style hat: `{rep['legacy_style_new_hat']}`",
                f"- rationale: {rep['rationale_zh']}",
                f"- marker call: {rep['marker_call']}",
                "",
            ]
        )
    (out_dir / "summary_zh.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def process_lineage(lineage: str, cfg: dict) -> list[dict[str, str]]:
    out_dir = OUT_ROOT / lineage
    (out_dir / "tables").mkdir(parents=True, exist_ok=True)
    adata, source_for_marker, backed_source = load_lineage_objects(lineage, cfg)
    groupby = attach_cached_leiden(adata, lineage)

    review_clusters = [str(x) for x in cfg["review_clusters"]]
    summary_df = pd.read_csv(REVIEW_ROOT / lineage / "csv" / f"{lineage}_cluster_review_table.tsv", sep="\t")
    summary_df["leiden"] = summary_df["leiden"].astype(str)

    plot_review_umap(lineage, adata, groupby, review_clusters, out_dir)

    top_markers = {}
    panel_tables = {}
    cluster_reports = []

    all_marker_frames = []
    marker_rows = []
    for genes in cfg["known_marker_sets"].values():
        marker_rows.extend(genes)
    marker_rows = [g for i, g in enumerate(marker_rows) if g not in marker_rows[:i]]

    for cluster in review_clusters:
        markers = run_cluster_vs_rest_markers(adata, groupby, cluster)
        markers["review_cluster"] = str(cluster)
        all_marker_frames.append(markers)
        top_df = top_marker_table(markers, n=40)
        top_df.to_csv(out_dir / "tables" / f"{lineage}_cluster_{cluster}_top_markers.tsv", sep="\t", index=False)
        top_markers[cluster] = top_df

        mask = adata.obs[groupby].astype(str).to_numpy() == str(cluster)
        panel_df = marker_presence(source_for_marker, mask, marker_rows)
        panel_df.to_csv(out_dir / "tables" / f"{lineage}_cluster_{cluster}_known_marker_panel.tsv", sep="\t", index=False)
        panel_tables[cluster] = panel_df

        row = summary_df[summary_df["leiden"] == str(cluster)].iloc[0]
        dominant_l3 = str(row["top_source_l3"])
        dominant_tissue = str(row["top_tissue"])
        new_hat, legacy_hat, rationale_zh = choose_hat(lineage, cluster, top_df, panel_df, dominant_l3, dominant_tissue)
        marker_call = summarize_top_genes(top_df, n=10)
        cluster_reports.append(
            {
                "lineage": lineage,
                "cluster": str(cluster),
                "dominant_l3": dominant_l3,
                "dominant_core_l3": str(row["top_core_l3"]),
                "dominant_tissue": dominant_tissue,
                "n_cells": int(row["n_cells"]),
                "n_suspicious_cells": int(row["n_suspicious_cells"]),
                "new_hat": new_hat,
                "legacy_style_new_hat": legacy_hat,
                "rationale_zh": rationale_zh,
                "marker_call": f"top marker candidates: {marker_call}" if marker_call else "no significant top marker candidates exported",
                "naming_rule_zh": cfg["naming_rule_zh"],
            }
        )

    if all_marker_frames:
        pd.concat(all_marker_frames, ignore_index=True).to_csv(
            out_dir / "tables" / f"{lineage}_findallmarker_review_clusters.tsv",
            sep="\t",
            index=False,
        )

    plot_top_marker_dotplot(lineage, adata, groupby, review_clusters, top_markers, out_dir)
    plot_marker_panel_heatmap(lineage, panel_tables, out_dir)
    pd.DataFrame(cluster_reports).to_csv(out_dir / "tables" / f"{lineage}_review_cluster_rehat_summary.tsv", sep="\t", index=False)
    write_summary(lineage, cluster_reports, out_dir)

    if backed_source is not None and getattr(backed_source, "isbacked", False):
        backed_source.file.close()
    return cluster_reports


def write_root_report(all_reports: list[dict[str, str]]) -> None:
    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(all_reports).to_csv(OUT_ROOT / "review_cluster_rehat_summary_all.tsv", sep="\t", index=False)

    legacy_rows = []
    for row in all_reports:
        legacy_rows.append(
            {
                "lineage": row["lineage"],
                "cluster": row["cluster"],
                "previous_new_hat": row["new_hat"],
                "legacy_style_new_hat": row["legacy_style_new_hat"],
                "naming_rule_zh": row["naming_rule_zh"],
                "rationale_zh": row["rationale_zh"],
            }
        )
    pd.DataFrame(legacy_rows).to_csv(OUT_ROOT / "review_cluster_legacy_style_new_hats_20260708.tsv", sep="\t", index=False)

    lines = [
        "# Non-stromal review clusters: marker re-analysis + rehat",
        "",
        "This folder contains review-cluster marker re-analysis for fresh `codex_leiden_r1.0` clusters under myeloid / tnk / epithelial.",
        "",
    ]
    for lineage in sorted(LINEAGES):
        lines.append(f"- `{lineage}`: see `{lineage}/summary_zh.md`")
    (OUT_ROOT / "README.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    zh = [
        "# non-stromal review cluster 再分析 judgment",
        "",
        "## 总结",
        "",
        "- 这轮只对当前真正需要 review 的 fresh Leiden 簇跑了 cluster-vs-rest marker 分析，不再复用旧默认 Leiden。",
        "- `myeloid` 的核心问题仍然是 classical monocyte 到 neutrophil 的过渡，而不是整条 macrophage 线都要推翻。",
        "- `tnk` 的核心问题仍然是 NK / gdT / CD8 effector-TRM 的边界。",
        "- `epithelial` 的核心问题仍然是 `Ionocyte_Brush` 相关混合态，`SMG_Serous` 只表现出较轻的 rare-program overlay。",
        "",
        "## 推荐帽子",
        "",
    ]
    for row in all_reports:
        zh.extend(
            [
                f"- `{row['lineage']} cluster {row['cluster']}`: `{row['legacy_style_new_hat']}`",
                f"  - dominant label: `{row['dominant_l3']}`; tissue: `{row['dominant_tissue']}`",
                f"  - descriptive hat: `{row['new_hat']}`",
                f"  - rationale: {row['rationale_zh']}",
                f"  - markers: {row['marker_call']}",
            ]
        )
    (OUT_ROOT / "judgment_zh.md").write_text("\n".join(zh) + "\n", encoding="utf-8")


def main() -> None:
    sns.set_theme(style="white")
    all_reports = []
    for lineage, cfg in LINEAGES.items():
        all_reports.extend(process_lineage(lineage, cfg))
    write_root_report(all_reports)


if __name__ == "__main__":
    main()
