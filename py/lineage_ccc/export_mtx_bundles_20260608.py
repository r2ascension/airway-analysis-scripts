#!/usr/bin/env python3
"""Export MTX bundles from prepared h5ad subsets for CellChat R compatibility.

The CellChat R script (06a_cellchat_pairwise_L2_L3.R) expects MatrixMarket bundles:
  - counts_mtx: MatrixMarket file of raw counts
  - genes_tsv: gene list (gene_id, gene_symbol)
  - barcodes_tsv: cell barcode list (cell_id)
  - cell_metadata_tsv: metadata with cell_id, contrast_side, comm_celltype

This script reads the existing prepared_inputs_manifest.tsv, converts each
h5ad_subset to MTX format, and writes an updated manifest with MTX paths.

Usage::

    BASE_ENV=/home/h2048/miniconda3/envs/scarches_stable
    OVERLAY=/home/h2048/temp/cellcomm_overlay_20260526/site-packages
    export PYTHONPATH="${OVERLAY}:/home/h2048/script/py"
    "${BASE_ENV}/bin/python" \\
        /home/h2048/script/py/lineage_ccc/export_mtx_bundles_20260608.py \\
        --manifest /home/h2048/data/py/20260608/cross_lineage_ccc/prepared_inputs_manifest.tsv
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse, io as spio


def export_h5ad_to_mtx(adata_path: Path, level_dir: Path) -> dict[str, str]:
    """Convert a single h5ad subset to MTX bundle files.

    Returns dict with paths: counts_mtx, genes_tsv, barcodes_tsv.
    """
    import anndata as ad
    ad.settings.allow_write_nullable_strings = True

    mtx_path = level_dir / "counts.mtx.gz"
    genes_path = level_dir / "genes.tsv.gz"
    barcodes_path = level_dir / "barcodes.tsv.gz"

    # Skip if already exists
    if mtx_path.exists() and genes_path.exists() and barcodes_path.exists():
        return {
            "counts_mtx": str(mtx_path),
            "genes_tsv": str(genes_path),
            "barcodes_tsv": str(barcodes_path),
        }

    print(f"    Loading {adata_path} ...")
    adata = ad.read_h5ad(adata_path)

    # Get counts
    if "counts" in adata.layers:
        counts = adata.layers["counts"]
    elif adata.raw is not None:
        counts = adata.raw.X
    else:
        counts = adata.X

    # Convert to sparse if not already (cells × genes)
    if not sparse.issparse(counts):
        counts = sparse.csr_matrix(counts)

    # R's read_mtx_bundle() expects genes-as-rows, cells-as-columns — transpose
    counts_t = counts.T.tocsc()

    # Write MatrixMarket (gzipped) — genes × cells for R compatibility
    print(f"    Writing MTX ({counts_t.shape[0]} genes × {counts_t.shape[1]} cells) ...")
    spio.mmwrite(str(mtx_path).replace('.gz', ''), counts_t)
    # gzip the mtx
    import gzip
    import shutil
    mtx_uncompressed = str(mtx_path).replace('.gz', '')
    with open(mtx_uncompressed, 'rb') as f_in:
        with gzip.open(str(mtx_path), 'wb') as f_out:
            shutil.copyfileobj(f_in, f_out)
    Path(mtx_uncompressed).unlink()  # remove uncompressed

    # Write genes TSV
    genes_df = pd.DataFrame({
        "gene_id": adata.var_names.astype(str),
        "gene_symbol": adata.var_names.astype(str),
    })
    # Add gene_symbol column if available
    if "gene_symbol" in adata.var.columns:
        genes_df["gene_symbol"] = adata.var["gene_symbol"].astype(str).values
    elif "symbol_base" in adata.var.columns:
        genes_df["gene_symbol"] = adata.var["symbol_base"].astype(str).values
    genes_df.to_csv(genes_path, sep="\t", index=False, compression="gzip")
    print(f"    Wrote {genes_path} ({len(genes_df)} genes)")

    # Write barcodes TSV
    barcodes_df = pd.DataFrame({
        "cell_id": adata.obs_names.astype(str),
    })
    barcodes_df.to_csv(barcodes_path, sep="\t", index=False, compression="gzip")
    print(f"    Wrote {barcodes_path} ({len(barcodes_df)} cells)")

    return {
        "counts_mtx": str(mtx_path),
        "genes_tsv": str(genes_path),
        "barcodes_tsv": str(barcodes_path),
    }


def main():
    parser = argparse.ArgumentParser(description="Export MTX bundles for CellChat compatibility.")
    parser.add_argument("--manifest", type=Path, required=True,
                        help="Path to prepared_inputs_manifest.tsv")
    args = parser.parse_args()

    manifest_path = Path(args.manifest)
    if not manifest_path.exists():
        print(f"ERROR: manifest not found: {manifest_path}", file=sys.stderr)
        sys.exit(1)

    manifest = pd.read_csv(manifest_path, sep="\t")
    ready = manifest[manifest["status"] == "ready"].copy()
    print(f"Processing {len(ready)} ready inputs from {manifest_path}")

    updated_rows = []
    for idx, row in ready.iterrows():
        h5ad_path = Path(str(row["h5ad_subset"]))
        level_dir = Path(str(row["prepared_dir"]))

        if not h5ad_path.exists():
            print(f"  SKIP {row['contrast_id']}/{row['level']}: h5ad not found")
            updated_rows.append(dict(row))
            continue

        print(f"  Exporting {row['contrast_id']}/{row['level']} ...")
        try:
            mtx_info = export_h5ad_to_mtx(h5ad_path, level_dir)
            new_row = dict(row)
            new_row.update(mtx_info)
            new_row["n_export_cells"] = int(row["n_export_cells"])
            updated_rows.append(new_row)
            print(f"    Done.")
        except Exception as exc:
            print(f"    ERROR: {exc}")
            updated_rows.append(dict(row))

    # Also keep blocked rows
    blocked = manifest[manifest["status"] != "ready"]
    for idx, row in blocked.iterrows():
        updated_rows.append(dict(row))

    # Write updated manifest
    updated = pd.DataFrame(updated_rows)
    # Reorder columns to match original
    col_order = [c for c in manifest.columns if c in updated.columns]
    updated = updated[col_order]
    updated.to_csv(manifest_path, sep="\t", index=False)

    n_with_mtx = sum(1 for _, r in updated.iterrows()
                     if str(r.get("counts_mtx", "")).endswith(".mtx.gz"))
    print(f"\nDone. {n_with_mtx}/{len(ready)} inputs have MTX bundles.")
    print(f"Updated manifest: {manifest_path}")


if __name__ == "__main__":
    main()
