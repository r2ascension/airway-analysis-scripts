#!/usr/bin/env python3
"""
convert_h5ad_compat.py — Convert h5ad to backward-compatible format readable by
anndata <0.11 and reticulate.

Reads the h5ad with anndata 0.11.x (scvi_env), converts all obs columns to
simple types, and writes a legacy-format h5ad using h5py directly.

Usage:
    python convert_h5ad_compat.py --input INPUT.h5ad --output OUTPUT.h5ad
"""

import argparse
import os
import sys

import h5py
import numpy as np
import pandas as pd
from scipy import sparse


def parse_args():
    p = argparse.ArgumentParser(description="Convert h5ad to legacy-compatible format")
    p.add_argument("--input", required=True)
    p.add_argument("--output", required=True)
    return p.parse_args()


def normalize_obs(df: pd.DataFrame) -> pd.DataFrame:
    """Convert all obs columns to simple types that anndata <0.11 can read."""
    out = pd.DataFrame(index=df.index)
    for col in df.columns:
        ser = df[col]
        dtype_str = str(ser.dtype)
        has_na = ser.isna().any()

        if dtype_str == "string":
            # Convert to plain object array of strings, NA -> empty string
            arr = ser.fillna("").astype(str).to_numpy(dtype=object)
            out[col] = arr
        elif dtype_str == "boolean":
            # Convert to float: True=1, False=0, NA=NaN
            out[col] = ser.astype("float64").to_numpy()
        elif has_na and "category" in dtype_str:
            # Add "NA" category and fill
            with_na = ser.cat.add_categories("NA").fillna("NA")
            out[col] = with_na.astype(str).to_numpy(dtype=object)
        elif "category" in dtype_str:
            out[col] = ser.astype(str).to_numpy(dtype=object)
        elif "int" in dtype_str and has_na:
            out[col] = ser.astype("float64").to_numpy()
        else:
            out[col] = ser.to_numpy()

    return out


def write_legacy_h5ad(
    output_path: str,
    X: sparse.spmatrix | np.ndarray,
    obs: pd.DataFrame,
    var: pd.DataFrame,
    obsm: dict[str, np.ndarray],
    uns_keys: list[str],
):
    """Write an h5ad file in legacy format using h5py directly."""
    os.makedirs(os.path.dirname(output_path) or ".", exist_ok=True)

    with h5py.File(output_path, "w") as f:
        # /X — store as CSC (scipy convention for anndata)
        if sparse.issparse(X):
            X_csc = X.tocsc().copy()
            g = f.create_group("X")
            g.create_dataset("data", data=X_csc.data.astype(np.float32), compression="gzip")
            g.create_dataset("indices", data=X_csc.indices.astype(np.int32), compression="gzip")
            g.create_dataset("indptr", data=X_csc.indptr.astype(np.int32), compression="gzip")
            g.attrs["shape"] = np.array(X_csc.shape, dtype=np.int64)
            g.attrs["encoding-type"] = "csc_matrix"
            g.attrs["encoding-version"] = "0.1.0"
        else:
            f.create_dataset("X", data=X.astype(np.float32), compression="gzip")

        # /obs
        obs_g = f.create_group("obs")
        obs_norm = normalize_obs(obs)
        for col in obs_norm.columns:
            arr = obs_norm[col].to_numpy()
            if arr.dtype.kind == "O":
                # String column: store as fixed-length bytes
                max_len = max(len(str(v)) for v in arr)
                dt = f"S{max(max_len, 1)}"
                str_arr = np.array([str(v).encode("utf-8")[:max_len] for v in arr], dtype=dt)
                obs_g.create_dataset(col, data=str_arr, compression="gzip")
                obs_g[col].attrs["encoding-type"] = "string-array"
                obs_g[col].attrs["encoding-version"] = "0.2.0"
            elif arr.dtype.kind == "M":
                obs_g.create_dataset(col, data=arr.astype(np.int64), compression="gzip")
            else:
                obs_g.create_dataset(col, data=arr, compression="gzip")

        # /var — with gene names as _index
        var_g = f.create_group("var")
        # Store gene names as the index
        gene_names = np.array([str(n).encode("utf-8") for n in var.index], dtype=object)
        max_gene_len = max(len(n) for n in gene_names)
        gene_arr = np.array([n.ljust(max_gene_len)[:max_gene_len] for n in gene_names], dtype=f"S{max(max_gene_len,1)}")
        var_g.create_dataset("_index", data=gene_arr, compression="gzip")
        var_g["_index"].attrs["encoding-type"] = "string-array"
        var_g["_index"].attrs["encoding-version"] = "0.2.0"
        for col in var.columns:
            arr = var[col].to_numpy()
            if arr.dtype.kind == "O":
                max_len = max(len(str(v)) for v in arr)
                dt = f"S{max(max_len, 1)}"
                str_arr = np.array([str(v).encode("utf-8")[:max_len] for v in arr], dtype=dt)
                var_g.create_dataset(col, data=str_arr, compression="gzip")
                var_g[col].attrs["encoding-type"] = "string-array"
                var_g[col].attrs["encoding-version"] = "0.2.0"
            else:
                var_g.create_dataset(col, data=arr, compression="gzip")

        # /obsm
        obsm_g = f.create_group("obsm")
        for key, arr in obsm.items():
            obsm_g.create_dataset(key, data=arr, compression="gzip")

        # /uns (minimal — just what's needed)
        uns_g = f.create_group("uns")
        for key in uns_keys:
            uns_g.create_dataset(key, data=np.array([key], dtype="S32"))


def main():
    args = parse_args()

    print(f"Reading: {args.input}")
    # Use anndata to read (handles new format) but write with h5py (old format)
    import anndata as ad

    adata = ad.read_h5ad(args.input)
    print(f"  {adata.n_obs} cells x {adata.n_vars} genes")
    print(f"  {len(adata.obs.columns)} obs columns, {len(adata.obsm)} obsm keys")

    # Collect obsm arrays
    obsm_dict = {}
    for key in adata.obsm.keys():
        val = adata.obsm[key]
        if isinstance(val, np.ndarray) and val.ndim == 2:
            obsm_dict[key] = val

    write_legacy_h5ad(
        args.output,
        adata.X if sparse.issparse(adata.X) else sparse.csr_matrix(adata.X),
        adata.obs,
        adata.var,
        obsm_dict,
        list(adata.uns.keys())[:5],
    )
    size_mb = os.path.getsize(args.output) / 1024 / 1024
    print(f"Done: {args.output} ({size_mb:.1f} MB)")


if __name__ == "__main__":
    main()
