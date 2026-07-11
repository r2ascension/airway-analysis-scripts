#!/usr/bin/env python3
"""Sparse targeted findallmarker rerun for epithelial review clusters."""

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
OUT_DIR = EXP_ROOT / "runtime" / "non_stromal_review_findallmarker_20260708" / "epithelial"
SOURCE_PATH = Path("/home/h2048/data/py/0508/epithelial_scanvi_rm_leiden14_17_20260508/epithelial_scanvi_rm_leiden14_17_SELF_for_R.h5ad")
REVIEW_CLUSTERS = ["15", "13", "17"]
KNOWN_MARKER_SETS = {
    "ionocyte": ["FOXI1", "CFTR", "ATP6V1B1", "ATP6V0D2", "BSND", "CLCNKB"],
    "brush_tuft": ["POU2F3", "TRPM5", "AVIL", "GNAT3", "GFI1B", "ASCL2"],
    "neurosecretory": ["ASCL3", "SCG2", "SYT13", "PROX1", "NXPH2", "SCUBE2"],
    "canonical_neuroendocrine": ["CHGA", "CHGB", "ASCL1", "INSM1", "CALCA", "SCG5"],
    "smg_serous": ["BPIFA1", "BPIFB1", "LYZ", "LTF", "AZGP1", "KRT19"],
    "deuterosomal": ["CDC20B", "CCNO", "MCIDAS", "DEUP1", "FOXJ1"],
}


def save_fig(fig: plt.Figure, stem: str) -> None:
    (OUT_DIR / "figures" / "pdf").mkdir(parents=True, exist_ok=True)
    (OUT_DIR / "figures" / "png").mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_DIR / "figures" / "pdf" / f"{stem}.pdf", dpi=200, bbox_inches="tight", facecolor="white")
    fig.savefig(OUT_DIR / "figures" / "png" / f"{stem}.png", dpi=220, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def resolve_umap_key(adata) -> str:
    for key in ["X_umap_scanvi", "X_umap_fine", "X_umap", "X_umap_major"]:
        if key in adata.obsm:
            return key
    raise KeyError("No usable UMAP key found for epithelial object.")


def attach_cached_leiden(adata) -> str:
    cache_path = REVIEW_ROOT / "epithelial" / "csv" / "epithelial_cell_leiden_assignments.tsv"
    df = pd.read_csv(cache_path, sep="\t", index_col=0)
    key = "codex_leiden_r1.0"
    adata.obs[key] = df.loc[adata.obs_names, key].astype(str).values
    adata.obs[key] = pd.Categorical(adata.obs[key].astype(str))
    return key


def top_marker_table(markers: pd.DataFrame, n: int = 40) -> pd.DataFrame:
    df = markers.copy()
    if "pct_nz_group" in df.columns and "pct_nz_reference" in df.columns:
        df["delta_pct_nz"] = df["pct_nz_group"] - df["pct_nz_reference"]
    else:
        df["delta_pct_nz"] = np.nan
    df = df[(df["logfoldchanges"] > 0) & (df["pvals_adj"] < 0.05)].copy()
    df = df.sort_values(["logfoldchanges", "scores"], ascending=[False, False]).head(n)
    return df


def summarize_top_genes(top_df: pd.DataFrame, n: int = 10) -> str:
    return ", ".join(top_df["names"].astype(str).head(n).tolist())


def load_sparse_epithelial():
    backed = sc.read_h5ad(SOURCE_PATH, backed="r")
    x = backed.X.to_memory() if hasattr(backed.X, "to_memory") else backed.X[:]
    obs = backed.obs.copy()
    var = backed.var.copy()
    adata = sc.AnnData(X=x, obs=obs, var=var)
    umap_key = resolve_umap_key(backed)
    adata.obsm[umap_key] = np.asarray(backed.obsm[umap_key])
    return adata, backed


def build_gene_cache(backed, genes: list[str]) -> dict[str, np.ndarray]:
    cache: dict[str, np.ndarray] = {}
    raw_genes = [gene for gene in genes if backed.raw is not None and gene in backed.raw.var_names]
    var_genes = [gene for gene in genes if gene not in raw_genes and gene in backed.var_names]

    if raw_genes:
        sub = backed.raw[:, raw_genes].X
        if hasattr(sub, "to_memory"):
            sub = sub.to_memory()
        elif hasattr(sub, "__getitem__") and not hasattr(sub, "toarray"):
            sub = sub[:]
        mat = sub.toarray() if hasattr(sub, "toarray") else np.asarray(sub)
        for idx, gene in enumerate(raw_genes):
            arr = np.asarray(mat[:, idx]).ravel()
            if len(arr) and np.nanmax(arr) > 30:
                arr = np.log1p(arr)
            cache[gene] = arr

    if var_genes:
        sub = backed[:, var_genes].X
        if hasattr(sub, "to_memory"):
            sub = sub.to_memory()
        elif hasattr(sub, "__getitem__") and not hasattr(sub, "toarray"):
            sub = sub[:]
        mat = sub.toarray() if hasattr(sub, "toarray") else np.asarray(sub)
        for idx, gene in enumerate(var_genes):
            arr = np.asarray(mat[:, idx]).ravel()
            if len(arr) and np.nanmax(arr) > 30:
                arr = np.log1p(arr)
            cache[gene] = arr
    return cache


def marker_presence(mask: np.ndarray, genes: list[str], gene_cache: dict[str, np.ndarray]) -> pd.DataFrame:
    rest_mask = ~mask
    rows = []
    for gene in genes:
        arr = gene_cache.get(gene)
        if arr is None:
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


def choose_hat(cluster: str, top_df: pd.DataFrame, panel_df: pd.DataFrame, dominant_l3: str) -> tuple[str, str, str]:
    genes = set(top_df["names"].astype(str).head(25))
    ion_hits = len({"FOXI1", "ATP6V0D2", "BSND", "CLCNKB", "CFTR"} & genes)
    brush_hits = len({"POU2F3", "TRPM5", "AVIL", "GNAT3"} & genes)
    neurosecretory_hits = len({"ASCL3", "SCG2", "SYT13", "PROX1", "NXPH2"} & genes)
    canonical_ne_hits = len({"CHGA", "CHGB", "ASCL1", "INSM1", "CALCA"} & genes)
    deut_hits = len({"CDC20B", "CCNO", "MCIDAS", "DEUP1", "FOXJ1"} & genes)
    serous_hits = len({"BPIFA1", "BPIFB1", "LTF", "AZGP1", "LYZ"} & genes)

    ion_panel = score_panel(panel_df, KNOWN_MARKER_SETS["ionocyte"])
    brush_panel = score_panel(panel_df, KNOWN_MARKER_SETS["brush_tuft"])
    neurosecretory_panel = score_panel(panel_df, KNOWN_MARKER_SETS["neurosecretory"])
    serous_panel = score_panel(panel_df, KNOWN_MARKER_SETS["smg_serous"])
    deut_panel = score_panel(panel_df, KNOWN_MARKER_SETS["deuterosomal"])

    if cluster == "15":
        if ion_hits >= 3 and (neurosecretory_hits >= 2 or neurosecretory_panel >= 3) and canonical_ne_hits <= 1:
            return (
                "Ionocyte_neurosecretory_state",
                "Ionocyte_Neurosecretory_state",
                "cluster 15 保留很强的 ionocyte 主轴，同时叠加 ASCL3/SCG2/SYT13/PROX1 一类 neurosecretory 程序，更像 ionocyte 的 rare secretory state，而不是干净 brush 或 canonical neuroendocrine。",
            )
        if ion_panel >= 3 and brush_panel >= 2:
            return (
                "Ionocyte_brush_hybrid",
                "Ionocyte_BrushHybrid",
                "cluster 15 同时保留 ionocyte 与 brush/tuft 证据，但 canonical neuroendocrine 证据不够实，先按 ionocyte-brush hybrid 记账更稳妥。",
            )
    if cluster == "13":
        if serous_panel >= 3 and (ion_panel >= 1 or brush_panel >= 1 or neurosecretory_panel >= 1):
            return (
                "SMG_serous_mixed_review",
                "SMG_Serous_Mixed",
                "cluster 13 仍以 serous 程序为底，但混入 rare/ionocyte-like 侧枝，更像 mixed review cluster，不建议当成稳定新细胞型。",
            )
    if cluster == "17":
        if deut_hits >= 2 or deut_panel >= 2:
            return (
                "Ciliogenesis_deuterosomal_canonical",
                "Ciliogenesis_Deuterosomal",
                "cluster 17 仍以 deuterosomal/ciliogenesis 程序为主，rare specialized 信号不足以支持额外命名。",
            )
    return dominant_l3, dominant_l3, "marker review 未支持比当前主标签更强的新帽子。"


def plot_review_umap(adata, groupby: str) -> None:
    umap_key = resolve_umap_key(adata)
    coords = adata.obsm[umap_key]
    vals = adata.obs[groupby].astype(str)
    fig, ax = plt.subplots(figsize=(7.6, 6.6))
    ax.scatter(coords[:, 0], coords[:, 1], c="#d9d9d9", s=3, alpha=0.12, linewidths=0, rasterized=True)
    palette = sns.color_palette("Set2", n_colors=len(REVIEW_CLUSTERS))
    for color, cluster in zip(palette, REVIEW_CLUSTERS):
        mask = vals == cluster
        ax.scatter(coords[mask, 0], coords[mask, 1], c=[color], s=5.5, alpha=0.92, linewidths=0, rasterized=True, label=f"{cluster} (n={int(mask.sum())})")
        xy = np.median(coords[mask], axis=0)
        ax.text(xy[0], xy[1], cluster, fontsize=10, weight="bold", ha="center", va="center",
                bbox={"boxstyle": "round,pad=0.2", "fc": "white", "ec": "#666666", "lw": 0.7, "alpha": 0.92})
    ax.set_title("epithelial review clusters on fresh Leiden UMAP", fontsize=13, weight="bold")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1.0))
    save_fig(fig, "epithelial_review_clusters_umap")


def plot_top_marker_dotplot(adata, groupby: str, top_markers: dict[str, pd.DataFrame]) -> None:
    gene_order = []
    for cluster in REVIEW_CLUSTERS:
        gene_order.extend(top_markers[cluster]["names"].astype(str).head(6).tolist())
    gene_order = [g for i, g in enumerate(gene_order) if g in adata.var_names and g not in gene_order[:i]]
    if not gene_order:
        return
    adata_plot = adata[adata.obs[groupby].astype(str).isin(REVIEW_CLUSTERS)].copy()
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
    fig.set_size_inches(11.0, 5.2)
    fig.suptitle("epithelial review-cluster top markers", y=1.02, fontsize=13, weight="bold")
    save_fig(fig, "epithelial_review_top_marker_dotplot")


def plot_marker_panel_heatmap(panel_tables: dict[str, pd.DataFrame]) -> None:
    frames = []
    for cluster, df in panel_tables.items():
        if df.empty:
            continue
        tmp = df.copy()
        tmp["cluster"] = cluster
        frames.append(tmp)
    if not frames:
        return
    panel_df = pd.concat(frames, ignore_index=True)
    plot_df = panel_df.pivot(index="gene", columns="cluster", values="cluster_mean")
    fig, ax = plt.subplots(figsize=(7.0, max(5.0, 0.34 * plot_df.shape[0] + 1.2)))
    sns.heatmap(plot_df, cmap="mako", linewidths=0.25, linecolor="white", ax=ax)
    ax.set_title("epithelial review-marker panel mean expression", fontsize=13, weight="bold")
    ax.set_xlabel("review cluster")
    ax.set_ylabel("")
    fig.tight_layout()
    save_fig(fig, "epithelial_review_marker_panel_heatmap")


def main() -> None:
    sns.set_theme(style="white")
    (OUT_DIR / "tables").mkdir(parents=True, exist_ok=True)

    adata, backed = load_sparse_epithelial()
    groupby = attach_cached_leiden(adata)
    summary_df = pd.read_csv(REVIEW_ROOT / "epithelial" / "csv" / "epithelial_cluster_review_table.tsv", sep="\t")
    summary_df["leiden"] = summary_df["leiden"].astype(str)

    marker_genes = []
    for genes in KNOWN_MARKER_SETS.values():
        marker_genes.extend(genes)
    marker_genes = [g for i, g in enumerate(marker_genes) if g not in marker_genes[:i]]
    gene_cache = build_gene_cache(backed, marker_genes)

    plot_review_umap(adata, groupby)

    all_marker_frames = []
    top_markers: dict[str, pd.DataFrame] = {}
    panel_tables: dict[str, pd.DataFrame] = {}
    cluster_reports = []

    for cluster in REVIEW_CLUSTERS:
        temp_col = "__review_marker_group"
        target = f"cluster_{cluster}"
        adata.obs[temp_col] = pd.Categorical(np.where(adata.obs[groupby].astype(str) == cluster, target, "rest"))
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
        markers = sc.get.rank_genes_groups_df(adata, group=target, key=key)
        markers["cluster"] = cluster
        markers["review_cluster"] = cluster
        all_marker_frames.append(markers)

        top_df = top_marker_table(markers, n=40)
        top_df.to_csv(OUT_DIR / "tables" / f"epithelial_cluster_{cluster}_top_markers.tsv", sep="\t", index=False)
        top_markers[cluster] = top_df

        mask = adata.obs[groupby].astype(str).to_numpy() == cluster
        panel_df = marker_presence(mask, marker_genes, gene_cache)
        panel_df.to_csv(OUT_DIR / "tables" / f"epithelial_cluster_{cluster}_known_marker_panel.tsv", sep="\t", index=False)
        panel_tables[cluster] = panel_df

        row = summary_df[summary_df["leiden"] == cluster].iloc[0]
        dominant_l3 = str(row["top_source_l3"])
        new_hat, legacy_hat, rationale_zh = choose_hat(cluster, top_df, panel_df, dominant_l3)
        cluster_reports.append(
            {
                "lineage": "epithelial",
                "cluster": cluster,
                "dominant_l3": dominant_l3,
                "dominant_core_l3": str(row["top_core_l3"]),
                "dominant_tissue": str(row["top_tissue"]),
                "n_cells": int(row["n_cells"]),
                "n_suspicious_cells": int(row["n_suspicious_cells"]),
                "new_hat": new_hat,
                "legacy_style_new_hat": legacy_hat,
                "rationale_zh": rationale_zh,
                "marker_call": f"top marker candidates: {summarize_top_genes(top_df, n=10)}",
                "naming_rule_zh": "沿用旧 epithelial 语法: 继续用 `MainProgram_Modifier` 结构，主程序放前，稀有/混合程序压成后缀。",
            }
        )

    if all_marker_frames:
        pd.concat(all_marker_frames, ignore_index=True).to_csv(
            OUT_DIR / "tables" / "epithelial_findallmarker_review_clusters.tsv",
            sep="\t",
            index=False,
        )

    plot_top_marker_dotplot(adata, groupby, top_markers)
    plot_marker_panel_heatmap(panel_tables)

    report_df = pd.DataFrame(cluster_reports)
    report_df.to_csv(OUT_DIR / "tables" / "epithelial_review_cluster_rehat_summary.tsv", sep="\t", index=False)

    lines = ["# epithelial review-cluster marker re-analysis", ""]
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
    (OUT_DIR / "summary_zh.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    if getattr(backed, "isbacked", False):
        backed.file.close()


if __name__ == "__main__":
    main()
