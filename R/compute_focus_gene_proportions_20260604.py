from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
from scipy import sparse


H5AD_PATH = Path("/home/h2048/data/py/0508/epithelial_scanvi_rm_leiden14_17_20260508/epithelial_scanvi_rm_leiden14_17_SELF_for_R.h5ad")
INPUT_DIR = Path("/home/h2048/data/py/20260604/fig1_upper_airway_focus_named")


def pct_nonzero(matrix):
    if sparse.issparse(matrix):
        return np.asarray((matrix > 0).mean(axis=0)).ravel()
    return (np.asarray(matrix) > 0).mean(axis=0)


def compute_one(adata, celltype_l2, tissue1, tissue2, csv_name, out_name):
    df = pd.read_csv(INPUT_DIR / csv_name)
    genes = df.loc[df["sig"].eq("sig"), "gene"].astype(str).unique().tolist()
    forced_candidates = {
        "basal_lineage_respiratory_airway_vs_nose_DESeq2_results.csv": ["IRX2", "HOTAIRM1", "AQP4-AS1", "NKX2-1", "LYPD2", "C9orf24"],
        "ciliated_lineage_sinus_vs_respiratory_airway_DESeq2_results.csv": ["C20orf85", "C9orf24", "PIFO", "IRX2", "HOTAIRM1", "AQP4-AS1", "CFAP144", "CFAP276"],
        "secretory_lineage_sinus_vs_nose_DESeq2_results.csv": ["AQP4-AS1", "C20orf85", "HOTAIRM1", "C9orf24", "PIFO", "MEG3", "IRX2"],
    }[csv_name]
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
        celltype_l2="Basal_Lineage",
        tissue1="nose",
        tissue2="respiratory airway",
        csv_name="basal_lineage_respiratory_airway_vs_nose_DESeq2_results.csv",
        out_name="basal_lineage_nose_vs_respiratory_airway_gene_props.tsv",
    )
    compute_one(
        adata,
        celltype_l2="Ciliated_Lineage",
        tissue1="sinus",
        tissue2="respiratory airway",
        csv_name="ciliated_lineage_sinus_vs_respiratory_airway_DESeq2_results.csv",
        out_name="ciliated_lineage_sinus_vs_respiratory_airway_gene_props.tsv",
    )
    compute_one(
        adata,
        celltype_l2="Secretory_Lineage",
        tissue1="sinus",
        tissue2="nose",
        csv_name="secretory_lineage_sinus_vs_nose_DESeq2_results.csv",
        out_name="secretory_lineage_sinus_vs_nose_gene_props.tsv",
    )


if __name__ == "__main__":
    main()
