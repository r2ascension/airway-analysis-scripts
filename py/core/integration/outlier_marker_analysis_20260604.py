#!/usr/bin/env python3
"""Run DEG on LLM-flagged outlier clusters to identify contaminated vs typical markers.

For each lineage with outlier clusters, this script:
  1. Loads the LLM screen to find which clusters are outliers
  2. Runs one-vs-rest DEG (fast t-test) on each outlier cluster
  3. Separates markers into "contaminated" (non-lineage) vs "typical" (lineage)
  4. Prints a clear summary for the user to decide on cleaning
"""
import sys, os, re
from pathlib import Path
import anndata as ad, pandas as pd, numpy as np, scanpy as sc

LINEAGES = {
    "endothelial": {
        "h5ad": "data/py/20260604/legacy_h5ads/endothelial_legacy.h5ad",
        "screen": "data/py/20260604/endothelial_query_cleaned_20260604/py_pipeline/reports/llm_choir_discovery_screen.tsv",
        "lineage_markers": {
            "Endothelial": ["PECAM1", "CDH5", "VWF", "KDR", "CLDN5", "EMCN", "ENG", "TEK", "ESAM"],
            "Lymphatic": ["PROX1", "PDPN", "LYVE1", "CCL21", "FLT4"],
            "Pericyte": ["RGS5", "PDGFRB", "CSPG4", "ACTA2"],
            "SMC": ["ACTA2", "MYH11", "TAGLN", "CNN1"],
            "Fibroblast": ["COL1A1", "COL1A2", "DCN", "LUM", "PDGFRA"],
            "Immune": ["PTPRC", "CD3D", "CD14", "CD68", "MS4A1", "CD79A"],
            "Epithelial": ["EPCAM", "KRT5", "KRT8", "SFTPC", "SCGB1A1"],
        },
        "contamination_patterns": [
            "PTPRC|CD3[DEG]|CD14|CD68|MS4A1|CD79A|CD19",  # immune
            "EPCAM|KRT[0-9]|SFTPC|SCGB1A1|MUC5AC|FOXJ1",  # epithelial
            "COL1A[12]|DCN|LUM|ACTA2|MYH11|TAGLN|RGS5",    # stromal/smc
            "HBA[12]|HBB|HBD|HBE1|HBG[12]|HBZ",            # erythrocyte
            "MALAT1|NEAT1|MTRNR2L",                          # stress/apoptosis
        ],
    },
    "smc": {
        "h5ad": "data/py/20260604/legacy_h5ads/smc_legacy.h5ad",
        "screen": "data/py/20260604/smc_query_cleaned_20260604/py_pipeline/reports/llm_choir_discovery_screen.tsv",
        "lineage_markers": {
            "SMC": ["ACTA2", "MYH11", "TAGLN", "CNN1", "MYLK", "CALD1", "TPM2"],
            "Pericyte": ["RGS5", "PDGFRB", "CSPG4", "ABCC9", "KCNJ8"],
            "Fibroblast": ["COL1A1", "COL1A2", "DCN", "LUM", "PDGFRA", "FAP"],
            "Endothelial": ["PECAM1", "CDH5", "VWF", "CLDN5", "KDR"],
            "Immune": ["PTPRC", "CD3D", "CD14", "CD68", "MS4A1"],
            "Epithelial": ["EPCAM", "KRT5", "KRT8", "SFTPC"],
        },
        "contamination_patterns": [
            "PTPRC|CD3[DEG]|CD14|CD68|MS4A1|CD79A|CD19",
            "EPCAM|KRT[0-9]|SFTPC|SCGB1A1|FOXJ1",
            "PECAM1|CDH5|VWF|CLDN5|KDR|EMCN",
            "HBA[12]|HBB|HBD",
        ],
    },
    "myeloid": {
        "h5ad": "data/py/20260604/legacy_h5ads/myeloid_legacy.h5ad",
        "screen": "data/py/20260604/myeloid_query_cleaned_20260604/py_pipeline/reports/llm_choir_discovery_screen.tsv",
        "lineage_markers": {
            "Macrophage": ["CD14", "CD68", "CD163", "MRC1", "CSF1R", "ITGAM", "FCGR3A"],
            "Monocyte": ["CD14", "FCGR3A", "S100A8", "S100A9", "VCAN", "LYZ"],
            "DC": ["FCER1A", "CLEC10A", "CLEC9A", "XCR1", "BATF3", "IRF8"],
            "Mast": ["KIT", "TPSAB1", "CPA3", "HDC", "MS4A2"],
            "Neutrophil": ["CSF3R", "FCGR3B", "CXCR2", "MMP8", "ELANE"],
            "B_cell": ["MS4A1", "CD79A", "CD19", "PAX5", "CD22"],
            "T_NK": ["CD3D", "CD3E", "CD2", "NKG7", "GNLY", "GZMB"],
            "Epithelial": ["EPCAM", "KRT5", "KRT8", "SFTPC", "SCGB1A1"],
            "Endothelial": ["PECAM1", "CDH5", "VWF", "CLDN5"],
            "Fibroblast": ["COL1A1", "COL1A2", "DCN", "LUM"],
        },
        "contamination_patterns": [
            "EPCAM|KRT[0-9]|SFTPC|SCGB1A1|MUC5AC|FOXJ1",  # epithelial
            "PECAM1|CDH5|VWF|CLDN5|KDR",                    # endothelial
            "COL1A[12]|DCN|LUM|ACTA2|MYH11|TAGLN",          # stromal
            "HBA[12]|HBB|HBD",                                # erythrocyte
        ],
    },
}


def classify_marker(gene, lineage_markers, contamination_patterns):
    """Classify a gene as 'typical', 'contaminated', or 'unknown'."""
    # Check lineage markers
    for cell_type, markers in lineage_markers.items():
        if gene in markers:
            return f"typical({cell_type})"

    # Check contamination patterns
    for pat in contamination_patterns:
        if re.search(pat, gene, re.IGNORECASE):
            return f"contaminated"

    return "unknown"


def analyze_lineage(name, cfg):
    """Run DEG on outlier clusters and print marker analysis."""
    print(f"\n{'='*70}")
    print(f"  {name.upper()} — Outlier Cluster Marker Analysis")
    print(f"{'='*70}")

    # Load LLM screen
    screen_path = Path(cfg["screen"])
    if not screen_path.exists():
        print(f"  SKIP: no screen file at {screen_path}")
        return

    screen = pd.read_csv(screen_path, sep="\t")
    outliers = screen[screen["outlier_flag"] == "yes"]
    if len(outliers) == 0:
        print("  No outlier clusters found.")
        return

    print(f"  Outlier clusters: {list(outliers['record_id'])}")
    for _, row in outliers.iterrows():
        print(f"    {row['record_id']}: {row.get('short_call', 'N/A')} "
              f"({row.get('biological_signal_class', 'N/A')})")

    # Load h5ad and clusters
    h5ad_path = Path(cfg["h5ad"])
    if not h5ad_path.exists():
        print(f"  SKIP: h5ad not found: {h5ad_path}")
        return

    sys.stdout.write(f"  Loading {h5ad_path}...\n"); sys.stdout.flush()
    adata = ad.read_h5ad(h5ad_path)
    clusters_csv = Path(cfg["screen"]).parent.parent / "reports" / "choir" / "choir_clusters.csv"
    if clusters_csv.exists():
        cluster_map = pd.read_csv(clusters_csv, index_col=0)
        cluster_map["cluster_id"] = cluster_map["cluster_id"].astype(str)
        clusters = adata.obs_names.to_series().map(
            dict(zip(cluster_map.index.astype(str), cluster_map["cluster_id"]))
        )
    else:
        print("  WARNING: no choir_clusters.csv, using Leiden directly")
        clusters = adata.obs["leiden_query_0.8"].astype(str)

    # For each outlier cluster, run DEG and analyze
    for _, row in outliers.iterrows():
        cid = row["record_id"].replace("query_", "")
        nc = (clusters == cid).sum()
        if nc < 20:
            print(f"\n  Cluster {cid}: {nc} cells — too few, skipping")
            continue

        print(f"\n  --- Cluster {cid} ({nc} cells) ---")
        print(f"  LLM: {row.get('short_call', 'N/A')}")

        # Run fast DEG
        sys.stdout.write(f"    DEG: c{cid} vs rest (t-test)...\n"); sys.stdout.flush()
        adata.obs["_tmp"] = clusters.map(
            lambda x, c=cid: f"c{c}" if x == c else "rest"
        ).astype("category")

        sc.tl.rank_genes_groups(
            adata, groupby="_tmp", groups=[f"c{cid}"], reference="rest",
            method="t-test", n_genes=100, pts=True,
        )

        deg = sc.get.rank_genes_groups_df(adata, group=f"c{cid}")
        deg = deg[deg["pvals_adj"] < 0.05].head(50)

        # Classify markers
        deg["marker_type"] = deg["names"].apply(
            lambda g: classify_marker(g, cfg["lineage_markers"], cfg["contamination_patterns"])
        )

        # Separate into contaminated vs typical
        contaminated = deg[deg["marker_type"] == "contaminated"]
        typical = deg[deg["marker_type"].str.startswith("typical")]
        unknown = deg[deg["marker_type"] == "unknown"]

        print(f"\n    🚫 CONTAMINATED markers ({len(contaminated)}):")
        if len(contaminated) > 0:
            for _, g in contaminated.head(15).iterrows():
                print(f"      {g['names']:20s} log2FC={g['logfoldchanges']:+6.2f}  "
                      f"padj={g['pvals_adj']:.1e}  "
                      f"pct_focal={g.get('pct_nz_group', 'NA')}  "
                      f"pct_rest={g.get('pct_nz_reference', 'NA')}")

        print(f"\n    ✅ TYPICAL lineage markers ({len(typical)}):")
        if len(typical) > 0:
            for _, g in typical.head(15).iterrows():
                marker_type = g["marker_type"].replace("typical(", "").rstrip(")")
                print(f"      {g['names']:20s} [{marker_type:15s}] "
                      f"log2FC={g['logfoldchanges']:+6.2f}  "
                      f"padj={g['pvals_adj']:.1e}")

        print(f"\n    ❓ UNKNOWN top markers ({len(unknown)}):")
        if len(unknown) > 0:
            for _, g in unknown.head(10).iterrows():
                print(f"      {g['names']:20s} log2FC={g['logfoldchanges']:+6.2f}  "
                      f"padj={g['pvals_adj']:.1e}")

        del adata.obs["_tmp"]

    # Summary
    print(f"\n  {'─'*60}")
    total_outliers = sum(
        (clusters == row["record_id"].replace("query_", "")).sum()
        for _, row in outliers.iterrows()
    )
    print(f"  SUMMARY: {len(outliers)} outlier clusters, {total_outliers} cells flagged")
    print(f"  Review contaminated markers above to decide on removal.")


def main():
    for name in ["endothelial", "smc", "myeloid"]:
        analyze_lineage(name, LINEAGES[name])
    print("\nDone. Review contaminated markers and decide on cleaning.")


if __name__ == "__main__":
    main()
