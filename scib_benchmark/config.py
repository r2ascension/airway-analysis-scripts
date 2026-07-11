"""Configuration for scIB integration benchmark."""
from pathlib import Path

# ── Output paths ─────────────────────────────────────────────────
OUTPUT_ROOT = Path("/home/h2048/data/py/20260609/scib_benchmark")
PROCESSED_DIR = OUTPUT_ROOT / "adata_processed"
RESULTS_DIR = OUTPUT_ROOT / "results"
SUMMARY_DIR = OUTPUT_ROOT / "summary"
EMBEDDINGS_DIR = OUTPUT_ROOT / "embeddings"

# ── Dataset definitions ──────────────────────────────────────────
DATASETS = {
    "bcell": {
        "path": "/home/h2048/data/coredata0524/bcell_tissue_comparison_final_fullgene.h5ad",
        "label_col": "L3_scanvi_pred",
        "batch_col": "tissue",
        "n_hvg": 2000,
        "scvi_epochs": None,  # use scib default (calculated from n_cells)
    },
    "tnk": {
        "path": "/home/h2048/data/coredata0524/tnk_tissue_comparison_final_fullgene.h5ad",
        "label_col": "ann_level_2",  # 20 types, filter ~28% Unknown
        "batch_col": "tissue",
        "n_hvg": 2000,
        "scvi_epochs": None,
    },
    "myeloid": {
        "path": "/home/h2048/data/coredata0524/myeloid_tissue_comparison_final_fullgene.h5ad",
        "label_col": "ann_level_3",  # 32 types, filter ~14% Unknown
        "batch_col": "tissue",
        "n_hvg": 2000,
        "scvi_epochs": None,
    },
    "epithelial": {
        "path": "/home/h2048/data/coredata0524/epithelial_tissue_comparison_final_fullgene_cleaned_l3refined_20260531.h5ad",
        "label_col": "cell_type_scanvi_pred",  # 21 clean types
        "batch_col": "tissue",
        "n_hvg": 2000,  # reduced from default due to size
        "scvi_epochs": 200,  # fewer epochs for 272K cells
    },
    "stromal_endo": {
        "path": "/home/h2048/data/coredata0524/stromal_endothelial_tissue_comparison_final_fullgene.h5ad",
        "label_col": "cell_type_scanvi_pred",  # 7 clean types
        "batch_col": "tissue",
        "n_hvg": 2000,
        "scvi_epochs": None,
    },
    "stromal_fibro": {
        "path": "/home/h2048/data/coredata0524/stromal_fibroblast_tissue_comparison_final_fullgene.h5ad",
        "label_col": "cell_type_scanvi_pred",  # 5 clean types
        "batch_col": "tissue",
        "n_hvg": 2000,
        "scvi_epochs": None,
    },
    "stromal_smc": {
        "path": "/home/h2048/data/coredata0524/stromal_smc_tissue_comparison_final_fullgene.h5ad",
        "label_col": "cell_type_scanvi_pred",  # 6 clean types
        "batch_col": "tissue",
        "n_hvg": 2000,
        "scvi_epochs": None,
    },
    "allcells_L1": {
        "path": "/home/h2048/data/py/20260319/allcells_combined_scanvi/allcells_combined_20260319_v1_10_L1.h5ad",
        "label_col": "cell_type_L1",  # broad L1 types (B, T, Myeloid, etc.)
        "batch_col": "tissue",
        "n_hvg": 2000,  # already 6000-gene input, subselect 2000
        "scvi_epochs": None,
    },
}

# ── Integration methods ──────────────────────────────────────────
METHODS = [
    "pca",
    "harmony_v1",
    "harmony_v2",
    "bbknn",
    "scvi",
    "scanvi",
]

# ── scIB metrics parameters ──────────────────────────────────────
METRICS_KWARGS = {
    "organism": "human",
    "embed": "X_emb",
    "cluster_key": "cluster",
    "si_metric": "euclidean",
    "subsample": 0.5,
    "type_": "full",
}

# For large datasets, reduce subsample for LISI/kBET
METRICS_KWARGS_LARGE = {
    **METRICS_KWARGS,
    "subsample": 0.3,
}

# ── PCA parameters ───────────────────────────────────────────────
PCA_N_COMPS = 50

# ── Which datasets to consider "large" (use reduced params) ──────
LARGE_DATASETS = {"epithelial", "allcells_L1"}

# ── Misc ─────────────────────────────────────────────────────────
RANDOM_SEED = 42
N_CORES = 8
