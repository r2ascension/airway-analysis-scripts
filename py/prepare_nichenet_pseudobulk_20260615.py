#!/usr/bin/env python3
"""
Prepare Pseudobulk Expression for Full NicheNet Regression Modeling
===================================================================
Extracts pseudobulk expression per cell type (L3 level) from lineage h5ad files
for full NicheNet ligand activity analysis in R.

Outputs pseudobulk matrices that R can load efficiently.
"""

import os, sys
from pathlib import Path
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
import warnings
warnings.filterwarnings("ignore")

# ═══════════════════════════════════════════════════════════════
# CONFIG
# ═══════════════════════════════════════════════════════════════

DATA_DIR = Path("/home/h2048/data/core20260322")
OUT_DIR = Path("/home/h2048/docs/experiments/airway_fig_staging_20260611/results/nichenet_inputs")
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Files
MYELOID_H5AD = DATA_DIR / "adata_myeloid_refined_FINAL.h5ad"
EPI_H5AD = DATA_DIR / "epithelial_scanvi_v2_7_HOTFIX_SELF_final.h5ad"
TNK_H5AD = DATA_DIR / "adata_tnk_scanvi_ref_retrain_v1_2.h5ad"

# Cell type columns per file
CT_COL_MAP = {
    "myeloid": "cell_type_L3_refined",
    "epithelial": "cell_type_L3",
    "tnk": "cell_type_L3",
}

# Tissue filter — use COVID_status for healthy filtering
# Tissue values: 'lung parenchyma', 'nose', 'respiratory airway', 'sinus'
# Use all tissues but filter to COVID_status == 'Healthy'


def extract_pseudobulk_full_genes(h5ad_path, ct_col, lineage_label, healthy_only=True):
    """
    Extract pseudobulk expression per cell type, using full gene set from raw.
    Returns: pseudobulk matrix (cell_types x genes), metadata, gene names
    """
    print(f"\n{'='*60}")
    print(f"Loading: {h5ad_path}")
    print(f"Cell type column: {ct_col}")

    # Load in backed mode first to check data
    adata_b = sc.read_h5ad(h5ad_path, backed='r')
    print(f"  Cells: {adata_b.n_obs:,}, Genes (X): {adata_b.n_vars:,}")

    # Check raw
    has_full = adata_b.raw is not None
    n_full = adata_b.raw.n_vars if has_full else adata_b.n_vars
    print(f"  Full genes (raw): {n_full:,}")

    # Identify cell types to use
    if ct_col in adata_b.obs.columns:
        all_cts = adata_b.obs[ct_col].value_counts()
        print(f"  Cell types ({ct_col}): {len(all_cts)}")
    else:
        print(f"  WARNING: {ct_col} not found. Available cols: {list(adata_b.obs.columns[:20])}")
        # Try to find best column
        for col in ['cell_type_L3_refined', 'cell_type_L3', 'cell_type_L2', 'Annotation']:
            if col in adata_b.obs.columns:
                ct_col = col
                print(f"  Using: {ct_col}")
                break

    # Filter to healthy only (COVID_status == 'Healthy')
    tissue_obs = pd.DataFrame({
        'tissue': adata_b.obs['tissue'].astype(str).values,
        'cell_type': adata_b.obs[ct_col].astype(str).values,
        'covid': adata_b.obs['COVID_status'].astype(str).values if 'COVID_status' in adata_b.obs.columns else pd.Series(['Healthy']*adata_b.n_obs),
    }, index=adata_b.obs_names)

    if healthy_only:
        healthy_mask = tissue_obs['covid'] == 'Healthy'
        n_healthy = healthy_mask.sum()
        print(f"  Healthy cells: {n_healthy:,} / {len(healthy_mask):,}")
        # For NicheNet, use all tissues to get enough cells for pseudobulk
        if n_healthy < 5000:
            print("  WARNING: <5000 healthy cells, using all cells for NicheNet pseudobulk")
            healthy_mask = pd.Series([True] * len(healthy_mask), index=healthy_mask.index)

    # Load full data (not backed) for cells we need
    print("  Loading full data...")
    adata = sc.read_h5ad(h5ad_path)  # Full load

    if healthy_only:
        adata = adata[healthy_mask].copy()

    # Filter to valid cell types
    ct_counts = adata.obs[ct_col].value_counts()
    valid_cts = ct_counts[ct_counts >= 5].index.tolist()
    print(f"  Valid cell types (>=5 cells): {len(valid_cts)}")

    # Get full gene expression matrix using raw
    if adata.raw is not None:
        print("  Using .raw for full gene expression")
        expr_matrix = adata.raw.X
        gene_names = adata.raw.var_names.tolist()
    elif 'raw_counts' in adata.layers:
        print("  Using layers['raw_counts'] for full gene expression")
        expr_matrix = adata.layers['raw_counts']
        gene_names = adata.var_names.tolist()
    else:
        print("  WARNING: No full gene access, using .X")
        expr_matrix = adata.X
        gene_names = adata.var_names.tolist()

    # Ensure sparse
    if not sparse.issparse(expr_matrix):
        expr_matrix = sparse.csr_matrix(expr_matrix)

    print(f"  Expression matrix: {expr_matrix.shape}")

    # Compute pseudobulk per cell type
    print("  Computing pseudobulk...")
    ct_list = adata.obs[ct_col].astype(str).values

    pseudobulk = {}
    cell_counts = {}
    for ct in valid_cts:
        mask = ct_list == ct
        n_cells = mask.sum()
        if n_cells == 0:
            continue
        # Sum counts per gene
        ct_expr = expr_matrix[mask, :].sum(axis=0)
        if sparse.issparse(ct_expr):
            ct_expr = np.asarray(ct_expr).flatten()
        else:
            ct_expr = np.asarray(ct_expr).flatten()
        pseudobulk[ct] = ct_expr.astype(np.float64)
        cell_counts[ct] = n_cells

    # Build matrix
    ct_names = sorted(pseudobulk.keys())

    if len(ct_names) == 0:
        print("  ERROR: No cell types with sufficient cells. Skipping.")
        return None

    pb_matrix = np.array([pseudobulk[ct] for ct in ct_names])

    # Normalize to CPM (counts per million)
    lib_sizes = pb_matrix.sum(axis=1, keepdims=True)
    lib_sizes[lib_sizes == 0] = 1
    pb_cpm = pb_matrix / lib_sizes * 1e6

    # Log2 transform
    pb_log2 = np.log2(pb_cpm + 1)

    print(f"  Pseudobulk matrix: {len(ct_names)} cell types x {len(gene_names)} genes")
    print(f"  Cell type examples: {ct_names[:5]}...")

    return {
        'pseudobulk_log2': pb_log2,
        'pseudobulk_cpm': pb_cpm,
        'cell_types': ct_names,
        'genes': gene_names,
        'n_cells': cell_counts,
        'lineage': lineage_label,
    }


def main():
    print("=" * 70)
    print("NICHE NET PSEUDOBULK PREPARATION")
    print("=" * 70)

    # Extract pseudobulk for each lineage
    results = {}

    for label, path, ct_col in [
        ("myeloid", MYELOID_H5AD, "cell_type_L3_refined"),
        ("epithelial", EPI_H5AD, "cell_type_L3"),
        ("tnk", TNK_H5AD, "cell_type_L3"),
    ]:
        if not path.exists():
            print(f"  SKIP: {path} not found")
            continue

        res = extract_pseudobulk_full_genes(path, ct_col, label)
        if res is None:
            print(f"  SKIP: Failed to extract pseudobulk for {label}")
            continue
        results[label] = res

        # Save pseudobulk matrix
        out_matrix = OUT_DIR / f"{label}_pseudobulk_log2.tsv.gz"
        pb_df = pd.DataFrame(
            res['pseudobulk_log2'],
            index=res['cell_types'],
            columns=res['genes']
        )
        pb_df.to_csv(out_matrix, sep="\t", compression="gzip")
        print(f"  Saved: {out_matrix} ({pb_df.shape})")

        # Save gene list
        out_genes = OUT_DIR / f"{label}_genes.txt"
        with open(out_genes, 'w') as f:
            f.write("\n".join(res['genes']))
        print(f"  Saved: {out_genes} ({len(res['genes'])} genes)")

        # Save cell type info
        out_ct = OUT_DIR / f"{label}_cell_types.tsv"
        ct_df = pd.DataFrame({
            'cell_type': res['cell_types'],
            'n_cells': [res['n_cells'].get(ct, 0) for ct in res['cell_types']],
        })
        ct_df.to_csv(out_ct, sep="\t", index=False)
        print(f"  Saved: {out_ct}")

    # ── Also save LIANA-identified top pairs for NicheNet targeting ──
    print("\n" + "=" * 70)
    print("SAVING TARGETED AXIS PAIR DEFINITIONS")
    print("=" * 70)

    # Define the sender→receiver pairs to test with NicheNet
    axis_pairs = {
        "axis1": {
            "label": "Epithelial → Myeloid (mucosal alarm)",
            "sender_lineage": "epithelial",
            "receiver_lineage": "myeloid",
            "sender_states": [
                "Basal_Inflammatory", "Basal_EMT_ECM", "Goblet_Defense_DUOX2",
                "Squamous_Metaplasia", "Goblet", "Basal_Progenitor",
                "Ciliated_Mature", "Suprabasal_Progenitor",
            ],
            "receiver_states": [
                "Inflammatory Interstitial macrophages",
                "Typical Classical monocytes",
                "Inflammatory Classical monocytes",
                "Neutrophils",
            ],
        },
        "axis1_rev": {
            "label": "Myeloid → Epithelial (myeloid support/repair)",
            "sender_lineage": "myeloid",
            "receiver_lineage": "epithelial",
            "sender_states": [
                "Inflammatory Interstitial macrophages",
                "Typical Classical monocytes",
                "Inflammatory Classical monocytes",
                "Resident Alveolar macrophages",
                "M2-like Interstitial macrophages",
            ],
            "receiver_states": [
                "Basal_EMT_ECM", "Basal_Inflammatory",
                "Goblet_Defense_DUOX2", "Goblet",
                "Squamous_Metaplasia", "AT2",
            ],
        },
        "axis2": {
            "label": "Myeloid → TNK (myeloid relay/amplifier)",
            "sender_lineage": "myeloid",
            "receiver_lineage": "tnk",
            "sender_states": [
                "Inflammatory Interstitial macrophages",
                "Typical Classical monocytes",
                "Inflammatory Classical monocytes",
                "Conventional cDC2", "pDC",
            ],
            "receiver_states": [
                "CD4 Treg", "CD8 TRM Activated",
                "NK Cytotoxic CD16+ HAVCR2hi",
                "CD4 TEM Inflammatory", "CD8 TEMRA Terminal CX3CR1hi",
            ],
        },
        "axis2_rev": {
            "label": "TNK → Myeloid (T cell feedback)",
            "sender_lineage": "tnk",
            "receiver_lineage": "myeloid",
            "sender_states": [
                "CD4 Treg", "NK Cytotoxic CD16+ CX3CR1hi",
                "CD8 TRM Activated", "CD4 TEM Inflammatory",
            ],
            "receiver_states": [
                "Inflammatory Interstitial macrophages",
                "Typical Classical monocytes",
                "Inflammatory Classical monocytes",
                "Conventional cDC2",
            ],
        },
    }

    import json
    out_pairs = OUT_DIR / "nichenet_axis_pairs.json"
    with open(out_pairs, 'w') as f:
        json.dump(axis_pairs, f, indent=2)
    print(f"  Saved: {out_pairs}")

    print("\nDone! Pseudobulk preparation complete.")
    print(f"Outputs in: {OUT_DIR}")


if __name__ == "__main__":
    main()
