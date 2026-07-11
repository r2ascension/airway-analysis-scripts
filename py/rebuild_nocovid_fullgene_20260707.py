#!/usr/bin/env python3
"""
Rebuild nocovid disease subset as true fullgene versions — directly from Layer 2.

Key finding (2026-07-07):
  - nocovid h5ad X matrix IS raw counts (X_sum ≈ nCount_RNA per cell, ratio=1.00)
  - Just missing named `counts` and `log1p` layers
  - Missing 341-1,553 genes per lineage vs tissue comparison curated gene set
    (almost all lncRNA/pseudogenes — no protein-coding markers missing)

Strategy:
  1. Load each nocovid h5ad (Layer 2, 83,690 CELLxGENE genes, 574K cells total)
  2. Create `counts` layer from X (raw integer counts)
  3. Create `log1p` layer = log1p(counts)
  4. Load corresponding tissue comparison fullgene → identify TC-only genes
  5. Add TC-only genes as zero columns → union gene set
  6. Preserve all obs/obsm/disease annotations
  7. Save with gzip compression

Output: nocovid_disease_fullgene_rebuilt_20260707/
"""

import scanpy as sc
import pandas as pd
import numpy as np
import scipy.sparse as sp
import os
import sys
import json
from pathlib import Path
from datetime import datetime

# ── Config ──────────────────────────────────────────────────
BASE_DIR = Path("/home/h2048/data/coredata0524")
NC_DIR = BASE_DIR / "nocovid_disease_fullgene_20260523"
OUT_DIR = BASE_DIR / "nocovid_disease_fullgene_rebuilt_20260707"

# Lineage mapping: nocovid filename → tissue comparison fullgene file
LINEAGE_MAP = {
    "b_cells": {
        "nc_file": NC_DIR / "b_cells.h5ad",
        "tc_file": BASE_DIR / "bcell_tissue_comparison_final_fullgene.h5ad",
        "label": "B cells",
    },
    "t_cells": {
        "nc_file": NC_DIR / "t_cells.h5ad",
        "tc_file": BASE_DIR / "tnk_tissue_comparison_final_fullgene.h5ad",
        "label": "T/NK cells",
    },
    "myeloid_cells": {
        "nc_file": NC_DIR / "myeloid_cells.h5ad",
        "tc_file": BASE_DIR / "myeloid_tissue_comparison_final_fullgene.h5ad",
        "label": "Myeloid cells",
    },
    "epithelial_cells": {
        "nc_file": NC_DIR / "epithelial_cells.h5ad",
        "tc_file": BASE_DIR / "epithelial_tissue_comparison_final_fullgene_cleaned_l3refined_20260531.h5ad",
        "label": "Epithelial cells",
    },
    "endothelial_cells": {
        "nc_file": NC_DIR / "endothelial_cells.h5ad",
        "tc_file": BASE_DIR / "stromal_endothelial_tissue_comparison_final_fullgene.h5ad",
        "label": "Endothelial cells",
    },
    "fibroblast_cells": {
        "nc_file": NC_DIR / "fibroblast_cells.h5ad",
        "tc_file": BASE_DIR / "stromal_fibroblast_tissue_comparison_final_fullgene.h5ad",
        "label": "Fibroblast cells",
    },
    "smc_cells": {
        "nc_file": NC_DIR / "smc_cells.h5ad",
        "tc_file": BASE_DIR / "stromal_smc_tissue_comparison_final_fullgene.h5ad",
        "label": "SMC cells",
    },
}


def rebuild_lineage(slug, info):
    """Rebuild one lineage from nocovid base + TC gene supplementation."""
    nc_path = info["nc_file"]
    tc_path = info["tc_file"]
    label = info["label"]

    print(f"\n{'='*60}")
    print(f"[{label}] Loading nocovid: {nc_path.name}")
    print(f"  Source file size: {nc_path.stat().st_size / (1024**2):.0f} MB")

    # ── Load nocovid h5ad ──
    ad = sc.read_h5ad(nc_path)
    n_cells = ad.n_obs
    n_nc_genes = ad.n_vars
    print(f"  Loaded: {n_cells} cells × {n_nc_genes} genes")

    # ── Verify X is raw counts ──
    nc_x = ad.X
    if sp.issparse(nc_x):
        row_sums = np.array(nc_x.sum(axis=1)).flatten()
    else:
        row_sums = nc_x.sum(axis=1)

    if 'nCount_RNA' in ad.obs.columns:
        ncount = ad.obs['nCount_RNA'].values.astype(float)
        ratios = ncount / np.maximum(row_sums, 1)
        mean_ratio = np.mean(ratios)
        if 0.99 < mean_ratio < 1.01:
            print(f"  ✓ X is raw counts (mean X_sum/nCount_RNA = {mean_ratio:.4f})")
        else:
            print(f"  ⚠ X may not be raw counts (mean X_sum/nCount_RNA = {mean_ratio:.4f})")

    # ── Step 1: Create counts and log1p layers ──
    print(f"  Creating layers: counts, log1p")
    if sp.issparse(nc_x):
        ad.layers['counts'] = nc_x.tocsr().copy().astype(np.float32)
    else:
        ad.layers['counts'] = nc_x.copy().astype(np.float32)
    ad.layers['log1p'] = sp.csr_matrix(np.log1p(ad.layers['counts']))
    print(f"  ✓ layers created: {list(ad.layers.keys())}")

    # ── Step 2: Identify TC-only genes to add ──
    tc_ad = sc.read_h5ad(tc_path, backed='r')
    nc_genes = set(ad.var_names)
    tc_genes = set(tc_ad.var_names)
    tc_only = tc_genes - nc_genes
    overlap = tc_genes & nc_genes

    print(f"  Gene comparison:")
    print(f"    nocovid genes:  {len(nc_genes)}")
    print(f"    TC fullgene:    {len(tc_genes)}")
    print(f"    Overlap:        {len(overlap)} ({len(overlap)/max(len(tc_genes),1)*100:.1f}% of TC)")
    print(f"    TC-only (add):  {len(tc_only)}")

    # ── Step 3: Add TC-only genes as zero columns ──
    if len(tc_only) > 0:
        tc_only_sorted = sorted(list(tc_only))
        new_var = pd.DataFrame(index=tc_only_sorted)

        # Pad X with zeros
        zero_pad = sp.csr_matrix((n_cells, len(tc_only_sorted)), dtype=np.float32)
        if sp.issparse(ad.X):
            new_X = sp.hstack([ad.X.tocsr(), zero_pad], format='csr')
        else:
            new_X = np.hstack([ad.X, zero_pad.toarray()])

        # Pad layers
        new_counts = sp.hstack([ad.layers['counts'].tocsr(), zero_pad], format='csr')
        new_log1p = sp.hstack([ad.layers['log1p'].tocsr(), zero_pad], format='csr')

        # Concatenate var
        new_var_full = pd.concat([ad.var, new_var], axis=0)

        # Build new AnnData
        ad_new = sc.AnnData(
            X=new_X,
            obs=ad.obs,
            var=new_var_full,
            obsm=dict(ad.obsm),
            uns=dict(ad.uns),
        )
        ad_new.layers['counts'] = new_counts
        ad_new.layers['log1p'] = new_log1p

        ad = ad_new
        print(f"  ✓ Added {len(tc_only)} TC-only genes (zero-filled)")
    else:
        print(f"  → No TC-only genes to add (nocovid already superset)")

    # ── Final gene count ──
    print(f"  Final: {ad.n_obs} cells × {ad.n_vars} genes")
    print(f"  Layers: {list(ad.layers.keys())}")

    # Report disease distribution
    if 'disease_level_1' in ad.obs.columns:
        dl1 = ad.obs['disease_level_1'].value_counts()
        print(f"  disease_level_1: {dict(dl1)}")

    return ad


def main():
    print("=" * 60)
    print("Rebuild nocovid disease subset → TRUE fullgene (from Layer 2)")
    print(f"Started: {datetime.now().isoformat()}")
    print(f"Input:  {NC_DIR}")
    print(f"Output: {OUT_DIR}")
    print("=" * 60)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    summary = {}
    total_cells = 0

    for slug, info in LINEAGE_MAP.items():
        if not info["nc_file"].exists():
            print(f"\n  SKIP {info['label']}: nocovid file not found")
            continue
        if not info["tc_file"].exists():
            print(f"\n  SKIP {info['label']}: TC file not found at {info['tc_file']}")
            continue

        ad = rebuild_lineage(slug, info)

        # Save
        out_path = OUT_DIR / f"{slug}.h5ad"
        print(f"  Writing: {out_path.name} ...")
        ad.write_h5ad(out_path, compression='gzip')

        file_size_mb = out_path.stat().st_size / (1024 * 1024)
        summary[slug] = {
            "label": info['label'],
            "cells": ad.n_obs,
            "genes": ad.n_vars,
            "layers": list(ad.layers.keys()),
            "file_size_mb": round(file_size_mb, 1),
        }
        total_cells += ad.n_obs
        print(f"  ✓ Saved: {file_size_mb:.0f} MB")

    # ── Write summary ──
    print(f"\n{'='*60}")
    print(f"REBUILD COMPLETE — {total_cells:,} cells across {len(summary)} lineages")
    print(f"{'='*60}")

    # JSON manifest
    manifest = {
        "date": datetime.now().isoformat(),
        "script": "script/py/rebuild_nocovid_fullgene_20260707.py",
        "method": "Layer 2 nocovid base + TC gene supplementation + layers(counts,log1p)",
        "source_nocovid": str(NC_DIR),
        "source_tc_genes": str(BASE_DIR),
        "total_cells": total_cells,
        "lineages": {k: {"cells": v["cells"], "genes": v["genes"],
                          "layers": v["layers"], "file_size_mb": v["file_size_mb"]}
                      for k, v in summary.items()},
    }
    json_path = OUT_DIR / "rebuild_manifest.json"
    with open(json_path, 'w') as f:
        json.dump(manifest, f, indent=2)
    print(f"Manifest: {json_path}")

    print("\nDone.")


if __name__ == "__main__":
    main()
