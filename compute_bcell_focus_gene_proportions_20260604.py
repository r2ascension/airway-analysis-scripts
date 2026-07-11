from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
from scipy import sparse


import os


H5AD_PATH = Path(os.environ.get(
    "BCELL_FOCUS_H5AD",
    "/home/h2048/data/R/0508/"
    "bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/"
    "bcell_tissue_comparison_final_fullgene.h5ad"
))
INPUT_DIR = Path(os.environ.get("BCELL_FOCUS_INPUT_DIR", "/home/h2048/data/py/20260604/fig2_bcell_assets/focus_raw"))


def pct_nonzero(matrix):
    if sparse.issparse(matrix):
        return np.asarray((matrix > 0).mean(axis=0)).ravel()
    return (np.asarray(matrix) > 0).mean(axis=0)


def compute_one(adata, celltype_l2, tissue1, tissue2, csv_name, out_name, forced_candidates):
    df = pd.read_csv(INPUT_DIR / csv_name)
    genes = df.loc[df["sig"].eq("sig"), "gene"].astype(str).unique().tolist() if "sig" in df.columns else df["gene"].astype(str).unique().tolist()
    genes = list(dict.fromkeys(genes + forced_candidates))
    genes = [g for g in genes if g in adata.var_names]

    obs = adata.obs[["cell_type_L2", "tissue"]].copy()
    mask1 = (obs["cell_type_L2"].astype(str) == celltype_l2) & (obs["tissue"].astype(str) == tissue1)
    mask2 = (obs["cell_type_L2"].astype(str) == celltype_l2) & (obs["tissue"].astype(str) == tissue2)

    sub1 = adata[mask1.values, genes]
    sub2 = adata[mask2.values, genes]
    pct1 = pct_nonzero(sub1.X)
    pct2 = pct_nonzero(sub2.X)

    out = pd.DataFrame({
        "gene": genes,
        "prop_group1": pct1,
        "prop_group2": pct2,
        "prop_max": np.maximum(pct1, pct2),
        "prop_diff": np.abs(pct1 - pct2),
        "group1": tissue1,
        "group2": tissue2,
        "cell_type_L2": celltype_l2,
        "n_group1_cells": int(mask1.sum()),
        "n_group2_cells": int(mask2.sum()),
    })
    out.to_csv(INPUT_DIR / out_name, sep="\t", index=False)


def main():
    adata = ad.read_h5ad(H5AD_PATH)
    compute_one(
        adata,
        celltype_l2="Memory_B",
        tissue1="sinus",
        tissue2="respiratory airway",
        csv_name="memory_b_sinus_vs_respiratory_airway_DESeq2_results.csv",
        out_name="memory_b_sinus_vs_respiratory_airway_gene_props.tsv",
        forced_candidates=["LINC02397", "MARCH1", "SELENOK", "C9orf16", "CLECL1", "STATH"],
    )
    compute_one(
        adata,
        celltype_l2="Naive_B",
        tissue1="nose",
        tissue2="lung parenchyma",
        csv_name="naive_b_nose_vs_lung_parenchyma_DESeq2_results.csv",
        out_name="naive_b_nose_vs_lung_parenchyma_gene_props.tsv",
        forced_candidates=["RESF1", "C1orf63", "C19orf43", "AES", "FAM46C", "C14orf166"],
    )
    compute_one(
        adata,
        celltype_l2="Plasma",
        tissue1="sinus",
        tissue2="lung parenchyma",
        csv_name="plasma_sinus_vs_lung_parenchyma_DESeq2_results.csv",
        out_name="plasma_sinus_vs_lung_parenchyma_gene_props.tsv",
        forced_candidates=["SF3B14", "LSMD1", "VIMP", "C19orf10", "GLTSCR2", "FAM46C"],
    )


if __name__ == "__main__":
    main()
