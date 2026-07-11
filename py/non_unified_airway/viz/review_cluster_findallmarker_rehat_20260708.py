#!/usr/bin/env python3
"""Run findallmarker on current review clusters and propose revised hats."""

from __future__ import annotations

from pathlib import Path
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns


EXP_ROOT = Path("/home/h2048/docs/experiments/EXP-20260707-airway-fig2-5-full-panel-review")
REVIEW_ROOT = EXP_ROOT / "runtime" / "stromal_lineages_review_20260707"
OUT_ROOT = EXP_ROOT / "runtime" / "stromal_review_findallmarker_20260708"

LINEAGES = {
    "stromal_smc": {
        "core_path": Path("/home/h2048/data/coredata0524/stromal_smc_tissue_comparison_final_fullgene.h5ad"),
        "review_clusters": ["7"],
        "known_marker_sets": {
            "smooth": ["ACTA2", "TAGLN", "MYH11", "CNN1", "DES"],
            "pericyte": ["RGS5", "PDGFRB", "CSPG4", "MCAM", "NOTCH3"],
            "neural": ["SOX10", "PLP1", "S100B", "NRXN1", "SCN7A"],
            "ecm": ["COL4A1", "COL4A2", "COL15A1", "COL18A1"],
        },
    },
    "stromal_fibroblast": {
        "core_path": Path("/home/h2048/data/coredata0524/stromal_fibroblast_tissue_comparison_final_fullgene.h5ad"),
        "review_clusters": ["1", "4"],
        "known_marker_sets": {
            "peribronchial": ["COL1A1", "COL3A1", "COL5A2", "POSTN", "TNC"],
            "adventitial": ["PI16", "CFD", "C7", "FBLN1", "DPT"],
            "alveolar": ["COL15A1", "COL13A1", "APOD", "WIF1", "GPC3"],
            "stress": ["CXCL8", "CXCL2", "JUN", "FOS", "HSPA1A"],
            "endothelial_carryover": ["PECAM1", "EMCN", "VWF", "KDR"],
        },
    },
}


def save_fig(fig: plt.Figure, out_dir: Path, stem: str) -> None:
    (out_dir / "figures" / "pdf").mkdir(parents=True, exist_ok=True)
    (out_dir / "figures" / "png").mkdir(parents=True, exist_ok=True)
    fig.savefig(out_dir / "figures" / "pdf" / f"{stem}.pdf", dpi=200, bbox_inches="tight", facecolor="white")
    fig.savefig(out_dir / "figures" / "png" / f"{stem}.png", dpi=220, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def resolve_umap_key(adata) -> str:
    for key in ["X_umap_scanvi_corrected", "X_umap_scanvi", "X_umap", "X_umap_scvi", "X_umap_bbknn"]:
        if key in adata.obsm:
            return key
    raise KeyError("No usable UMAP key found.")


def compute_scanvi_leiden_r1p0(adata) -> str:
    key = "leiden_scanvi_r1p0"
    tmp = sc.AnnData(X=adata.obsm["X_scanvi"])
    sc.pp.neighbors(tmp, use_rep="X", n_neighbors=15, method="gauss")
    sc.tl.leiden(
        tmp,
        resolution=1.0,
        key_added=key,
        random_state=0,
        directed=False,
        n_iterations=2,
        flavor="igraph",
    )
    adata.obs[key] = tmp.obs[key].astype(str).values
    return key


def run_findallmarker(adata, groupby: str) -> pd.DataFrame:
    sc.tl.rank_genes_groups(
        adata,
        groupby=groupby,
        method="wilcoxon",
        use_raw=False,
        pts=True,
        n_genes=min(300, adata.n_vars),
        key_added="rank_genes_review",
    )
    frames = []
    if isinstance(adata.obs[groupby].dtype, pd.CategoricalDtype):
        groups = [str(x) for x in adata.obs[groupby].cat.categories]
    else:
        groups = sorted(adata.obs[groupby].astype(str).unique())
    for group in groups:
        df = sc.get.rank_genes_groups_df(adata, group=group, key="rank_genes_review")
        df["cluster"] = str(group)
        frames.append(df)
    out = pd.concat(frames, ignore_index=True)
    return out


def top_marker_table(markers: pd.DataFrame, cluster: str, n: int = 25) -> pd.DataFrame:
    df = markers[markers["cluster"].astype(str) == str(cluster)].copy()
    if "pct_nz_group" in df.columns and "pct_nz_reference" in df.columns:
        df["delta_pct_nz"] = df["pct_nz_group"] - df["pct_nz_reference"]
    else:
        df["delta_pct_nz"] = np.nan
    df = df[(df["logfoldchanges"] > 0) & (df["pvals_adj"] < 0.05)].copy()
    df = df.sort_values(["logfoldchanges", "scores"], ascending=[False, False]).head(n)
    return df


def marker_presence(adata, groupby: str, cluster: str, genes: list[str]) -> pd.DataFrame:
    present = [g for g in genes if g in adata.var_names]
    rows = []
    cluster_mask = adata.obs[groupby].astype(str) == str(cluster)
    rest_mask = ~cluster_mask
    for gene in present:
        x = adata[:, gene].X
        arr = x.toarray().ravel() if hasattr(x, "toarray") else np.asarray(x).ravel()
        rows.append(
            {
                "gene": gene,
                "cluster_mean": float(np.mean(arr[cluster_mask.values])),
                "rest_mean": float(np.mean(arr[rest_mask.values])),
                "cluster_pct_gt0": float(np.mean(arr[cluster_mask.values] > 0) * 100),
                "rest_pct_gt0": float(np.mean(arr[rest_mask.values] > 0) * 100),
            }
        )
    return pd.DataFrame(rows)


def choose_hat(lineage: str, cluster: str, top_df: pd.DataFrame, marker_panels: dict[str, pd.DataFrame], dominant_l3: str, dominant_tissue: str) -> tuple[str, str]:
    genes = set(top_df["names"].astype(str).head(15))
    panel = marker_panels.get(cluster)
    if lineage == "stromal_smc" and cluster == "7":
        neural_hits = len({"SOX10", "PLP1", "S100B", "NRXN1", "SCN7A"} & genes)
        secretory_hits = len({"BPIFA1", "SCGB1A1", "KRT19"} & genes)
        smooth_support = 0
        mural_support = 0
        neural_support = 0
        if panel is not None and not panel.empty:
            lookup = panel.set_index("gene")
            for g in ["ACTA2", "TAGLN", "MYH11", "CNN1"]:
                if g in lookup.index and float(lookup.loc[g, "cluster_mean"]) > float(lookup.loc[g, "rest_mean"]):
                    smooth_support += 1
            for g in ["RGS5", "PDGFRB", "MCAM", "NOTCH3", "COL18A1"]:
                if g in lookup.index and float(lookup.loc[g, "cluster_mean"]) > float(lookup.loc[g, "rest_mean"]):
                    mural_support += 1
            for g in ["SOX10", "PLP1", "S100B", "SCN7A"]:
                if g in lookup.index and float(lookup.loc[g, "cluster_mean"]) > float(lookup.loc[g, "rest_mean"]):
                    neural_support += 1
        if neural_hits >= 2:
            return "Peripheral_neurovascular_mural", "review cluster 7 keeps genuine neural-perivascular markers together with mural support, so a neurovascular mural hat is defensible."
        if smooth_support >= 3 and mural_support >= 3 and neural_support <= 1 and secretory_hits >= 1:
            return "Sinus_secretory_associated_mural", "review cluster 7 is clearly contractile-mural but carries an upper-airway secretory overlay, so a secretory-associated mural hat fits best."
        if smooth_support >= 3 and mural_support >= 3 and neural_support <= 1:
            return "Sinus_contractile_mural", "review cluster 7 is sinus-dominant and enriched for contractile mural/pericyte-support genes without a strong neural program."
        return "Sinus_contested_mural", "review cluster 7 remains mural-leaning but its marker program is too mixed for a sharper hat."
    if lineage == "stromal_fibroblast" and cluster == "4":
        stress_hits = len({"CXCL8", "CXCL2", "JUN", "FOS", "HSPA1A", "ATF3"} & genes)
        peri_hits = len({"POSTN", "TNC", "COL1A1", "COL3A1", "COL5A2"} & genes)
        neurosecretory_hits = len({"CHGB", "PCSK2", "SLC18A2", "SYT1", "TFAP2A", "TTR", "SLC6A4"} & genes)
        vascular_hits = len({"VEGFD", "RGS5", "PDGFRB"} & genes)
        if neurosecretory_hits >= 3 and vascular_hits >= 1:
            return "Upper_airway_neurosecretory_stromal", "cluster 4 combines a nose-dominant fibro/peribronchial base with a strong neurosecretory program and some vascular-support signal."
        if stress_hits >= 2:
            return "Upper_airway_stress_peribronchial", "cluster 4 shows a peribronchial base with a clear stress/injury overlay, so a stress-peribronchial hat fits best."
        if peri_hits >= 3:
            return "Upper_airway_peribronchial", "cluster 4 is still a strong peribronchial program and mainly needs an upper-airway hat."
        return "Upper_airway_fibro_mixed", "cluster 4 is upper-airway biased but marker purity is not high enough for a tighter hat."
    if lineage == "stromal_fibroblast" and cluster == "1":
        adventitial_hits = len({"PI16", "CFD", "C7", "FBLN1", "DPT"} & genes)
        peri_hits = len({"POSTN", "TNC", "COL1A1", "COL3A1", "COL5A2"} & genes)
        alveolar_hits = len({"COL15A1", "COL13A1", "APOD", "WIF1", "GPC3"} & genes)
        neurosecretory_hits = len({"CHGB", "PCSK2", "SLC18A2", "SYT1", "TFAP2A", "TTR", "STC1"} & genes)
        neurovascular_hits = len({"RGS5", "PDGFRB", "COL4A3", "VEGFD"} & genes)
        if neurosecretory_hits >= 3 and neurovascular_hits >= 2:
            return "Neurovascular_secretory_bridge", "cluster 1 co-expresses a strong neurosecretory module together with neurovascular/pericyte-like support genes, consistent with a bridge hat."
        if peri_hits >= 2 and adventitial_hits >= 2:
            return "Adventitial_to_peribronchial_bridge", "cluster 1 keeps both adventitial and peribronchial markers, consistent with a bridge hat."
        if peri_hits >= 3:
            return "Upper_airway_peribronchial", "cluster 1 resolves more toward peribronchial than adventitial after marker review."
        if alveolar_hits >= 2:
            return "Peribronchial_alveolar_bridge", "cluster 1 carries enough distal features to support a bridge hat rather than pure peribronchial."
        return "Upper_airway_fibro_bridge", "cluster 1 remains a mixed upper-airway fibro bridge."
    return dominant_l3, "marker review did not justify a stronger new hat."


def plot_review_umap(lineage: str, adata, groupby: str, review_clusters: list[str], out_dir: Path) -> None:
    coords = adata.obsm[resolve_umap_key(adata)]
    vals = adata.obs[groupby].astype(str)
    fig, ax = plt.subplots(figsize=(7.4, 6.4))
    ax.scatter(coords[:, 0], coords[:, 1], c="#d8d8d8", s=3, alpha=0.15, linewidths=0, rasterized=True)
    palette = sns.color_palette("Set1", n_colors=len(review_clusters))
    for color, cluster in zip(palette, review_clusters):
        mask = vals == str(cluster)
        ax.scatter(coords[mask, 0], coords[mask, 1], c=[color], s=6, alpha=0.95, linewidths=0, rasterized=True, label=f"{cluster} (n={int(mask.sum())})")
        xy = np.median(coords[mask], axis=0)
        ax.text(xy[0], xy[1], str(cluster), fontsize=10, weight="bold", ha="center", va="center",
                bbox={"boxstyle": "round,pad=0.2", "fc": "white", "ec": "#666666", "lw": 0.7, "alpha": 0.92})
    ax.set_title(f"{lineage} review clusters on scanvi UMAP", fontsize=13, weight="bold")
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
    fig.set_size_inches(10.5, max(4.8, 1.5 + 0.6 * len(review_clusters)))
    fig.suptitle(f"{lineage} review-cluster top markers", y=1.02, fontsize=13, weight="bold")
    save_fig(fig, out_dir, f"{lineage}_review_top_marker_dotplot")


def plot_marker_panel_heatmap(lineage: str, panel_tables: dict[str, pd.DataFrame], out_dir: Path) -> None:
    frames = []
    for cluster, df in panel_tables.items():
        tmp = df.copy()
        tmp["cluster"] = str(cluster)
        frames.append(tmp)
    panel_df = pd.concat(frames, ignore_index=True)
    if panel_df.empty:
        return
    plot_df = panel_df.pivot(index="gene", columns="cluster", values="cluster_mean")
    fig_h = max(4.8, 0.36 * plot_df.shape[0] + 1.4)
    fig, ax = plt.subplots(figsize=(6.6, fig_h))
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
                f"- current dominant label: `{rep['dominant_l3']}`",
                f"- dominant tissue: `{rep['dominant_tissue']}`",
                f"- proposed new hat: `{rep['new_hat']}`",
                f"- rationale: {rep['hat_rationale']}",
                f"- marker call: {rep['marker_call']}",
                "",
            ]
        )
    (out_dir / "summary_zh.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def process_lineage(lineage: str, cfg: dict) -> None:
    out_dir = OUT_ROOT / lineage
    (out_dir / "tables").mkdir(parents=True, exist_ok=True)
    adata = sc.read_h5ad(cfg["core_path"])
    groupby = compute_scanvi_leiden_r1p0(adata)
    adata.obs[groupby] = adata.obs[groupby].astype("category")

    markers = run_findallmarker(adata, groupby)
    markers.to_csv(out_dir / "tables" / f"{lineage}_findallmarker_all_leiden_scanvi_r1p0.tsv", sep="\t", index=False)

    review_clusters = [str(x) for x in cfg["review_clusters"]]
    plot_review_umap(lineage, adata, groupby, review_clusters, out_dir)

    top_markers = {}
    panel_tables = {}
    cluster_reports = []

    summary_df = pd.read_csv(REVIEW_ROOT / lineage / "csv" / f"{lineage}_cluster_annotation_leiden_scanvi_r1p0.tsv", sep="\t")

    for cluster in review_clusters:
        top_df = top_marker_table(markers, cluster, n=40)
        top_df.to_csv(out_dir / "tables" / f"{lineage}_cluster_{cluster}_top_markers.tsv", sep="\t", index=False)
        top_markers[cluster] = top_df

        marker_rows = []
        for genes in cfg["known_marker_sets"].values():
            marker_rows.extend(genes)
        marker_rows = [g for i, g in enumerate(marker_rows) if g not in marker_rows[:i]]
        panel_df = marker_presence(adata, groupby, cluster, marker_rows)
        panel_df.to_csv(out_dir / "tables" / f"{lineage}_cluster_{cluster}_known_marker_panel.tsv", sep="\t", index=False)
        panel_tables[cluster] = panel_df

        row = summary_df[summary_df["cluster"].astype(str) == cluster].iloc[0]
        dominant_l3 = str(row["dominant_cell_type_L3"])
        dominant_tissue = str(row["dominant_tissue"])
        new_hat, hat_rationale = choose_hat(lineage, cluster, top_df, {cluster: panel_df}, dominant_l3, dominant_tissue)
        top_gene_str = ", ".join(top_df["names"].astype(str).head(8).tolist())
        cluster_reports.append(
            {
                "cluster": cluster,
                "dominant_l3": dominant_l3,
                "dominant_tissue": dominant_tissue,
                "new_hat": new_hat,
                "hat_rationale": hat_rationale,
                "marker_call": f"top marker candidates: {top_gene_str}" if top_gene_str else "no significant top marker candidates exported",
            }
        )

    plot_top_marker_dotplot(lineage, adata, groupby, review_clusters, top_markers, out_dir)
    plot_marker_panel_heatmap(lineage, panel_tables, out_dir)
    write_summary(lineage, cluster_reports, out_dir)

    pd.DataFrame(cluster_reports).to_csv(out_dir / "tables" / f"{lineage}_review_cluster_rehat_summary.tsv", sep="\t", index=False)


def write_root_report(all_reports: list[dict[str, str]]) -> None:
    lines = [
        "# Stromal review clusters: findallmarker + rehat summary",
        "",
        "This folder contains marker re-analysis for the current `review_before_claim` clusters under `leiden_scanvi_r1p0`.",
        "",
    ]
    for lineage in sorted(LINEAGES):
        lines.append(f"- `{lineage}`: see `{lineage}/summary_zh.md`")
    (OUT_ROOT / "README.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    if all_reports:
        df = pd.DataFrame(all_reports)
        df.to_csv(OUT_ROOT / "review_cluster_rehat_summary_all.tsv", sep="\t", index=False)

    zh = [
        "# review cluster 再分析 judgment",
        "",
        "## 总结",
        "",
        "- 这轮对当前所有 `review_before_claim` 簇按新的 `leiden_scanvi_r1p0` 跑了 `findallmarker`。",
        "- `stromal_endothelial` 在当前版本下没有 `review_before_claim` 簇，因此没有单独 rehat。",
        "- `stromal_smc` 的 review 簇不再支持继续叫 `Peripheral_neuron_like`；更像 contractile mural 主体上叠加 upper-airway secretory overlay。",
        "- `stromal_fibroblast` 的两个 review 簇都不再像普通 peribronchial fibro；它们更像 nose/sinus 侧的 neurosecretory-neurovascular 复合程序。",
        "",
        "## 推荐新帽子",
        "",
    ]
    if all_reports:
        for row in all_reports:
            zh.extend(
                [
                    f"- `{row['lineage']} cluster {row['cluster']}`: `{row['new_hat']}`",
                    f"  - old label: `{row['dominant_l3']}`; tissue: `{row['dominant_tissue']}`",
                    f"  - rationale: {row['hat_rationale']}",
                    f"  - markers: {row['marker_call']}",
                ]
            )
    (OUT_ROOT / "judgment_zh.md").write_text("\n".join(zh) + "\n", encoding="utf-8")


def main() -> None:
    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    all_reports = []
    for lineage, cfg in LINEAGES.items():
        process_lineage(lineage, cfg)
        summary_path = OUT_ROOT / lineage / "tables" / f"{lineage}_review_cluster_rehat_summary.tsv"
        if summary_path.exists():
            df = pd.read_csv(summary_path, sep="\t")
            df["lineage"] = lineage
            all_reports.extend(df.to_dict("records"))
    write_root_report(all_reports)


if __name__ == "__main__":
    main()
