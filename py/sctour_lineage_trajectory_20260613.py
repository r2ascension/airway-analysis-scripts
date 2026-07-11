#!/usr/bin/env python3
"""
scTour generic lineage trajectory inference pipeline (2026-06-13)
================================================================
One script, run for any lineage by changing the config below.

Usage:
  python sctour_lineage_trajectory_20260613.py

Config overrides via environment:
  SCTOUR_INPUT, SCTOUR_OUTPUT, SCTOUR_CT_KEY, SCTOUR_BATCH_KEY, etc.
"""

import scanpy as sc
import sctour as sct
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pathlib
import json
import time
import os
import sys

# =============================================================================
# CONFIG (override via env vars or edit inline)
# =============================================================================
INPUT_H5AD = os.environ.get(
    "SCTOUR_INPUT",
    "/home/h2048/data/R/0508/tnk_tissue_comparison_v2_6_4_rm_choir23_28_31_41_ofa41_66_20260508/tnk_tissue_comparison_final.h5ad"
)
OUTPUT_DIR = os.environ.get(
    "SCTOUR_OUTPUT",
    "/home/h2048/data/py/20260613/sctour_tnk"
)
CELL_TYPE_KEY = os.environ.get("SCTOUR_CT_KEY", "cell_type_L4")
BATCH_KEY = os.environ.get("SCTOUR_BATCH_KEY", "tissue")
LINEAGE_NAME = os.environ.get("SCTOUR_LINEAGE", "TNK")

# scTour params
COUNT_LAYER = os.environ.get("SCTOUR_COUNT_LAYER", "counts")  # set to "" if X is counts
N_HVG = int(os.environ.get("SCTOUR_N_HVG", "2000"))
N_NEIGHBORS = int(os.environ.get("SCTOUR_N_NEIGHBORS", "15"))
PERCENT_TRAIN = float(os.environ.get("SCTOUR_PERCENT_TRAIN", "0.3"))
N_EPOCHS = int(os.environ.get("SCTOUR_N_EPOCHS", "400"))
# For dataset > 100K cells, default percent becomes 0.2
# and we may want more HVG for larger datasets
ALPHA_RECON_LEC = float(os.environ.get("SCTOUR_ALPHA_LEC", "0.5"))
ALPHA_RECON_LODE = float(os.environ.get("SCTOUR_ALPHA_LODE", "0.5"))
ALPHA_Z = float(os.environ.get("SCTOUR_ALPHA_Z", "0.5"))
ALPHA_PREDZ = float(os.environ.get("SCTOUR_ALPHA_PREDZ", "0.5"))
RANDOM_SEED = int(os.environ.get("SCTOUR_RANDOM_SEED", "42"))
BATCH_SIZE = int(os.environ.get("SCTOUR_BATCH_SIZE", "1024"))
USE_GPU = os.environ.get("SCTOUR_USE_GPU", "1") == "1"
PYTHON_BIN = os.environ.get("SCTOUR_PYTHON", "/home/h2048/miniconda3/envs/scvi_env/bin/python")
SKIP_ROBUSTNESS = os.environ.get("SCTOUR_SKIP_ROBUSTNESS", "1") == "1"

pathlib.Path(OUTPUT_DIR).mkdir(parents=True, exist_ok=True)

# =============================================================================
# LOGGING
# =============================================================================
def log(msg):
    ts = pd.Timestamp.now().strftime("%H:%M:%S")
    print(f"[{ts}] {msg}", flush=True)

log(f"=== scTour {LINEAGE_NAME} Trajectory Inference ===")
log(f"Input:  {INPUT_H5AD}")
log(f"Output: {OUTPUT_DIR}")
log(f"Config: HVG={N_HVG}, epochs={N_EPOCHS}, train%={PERCENT_TRAIN}, "
    f"alpha_le={ALPHA_RECON_LEC}, alpha_lo={ALPHA_RECON_LODE}")
log(f"GPU: {USE_GPU}")

# =============================================================================
# LOAD & PREPARE
# =============================================================================
t0 = time.time()
log("Loading data...")
adata = sc.read_h5ad(INPUT_H5AD)
log(f"Loaded: {adata.n_obs:,} cells × {adata.n_vars:,} genes")

# Determine counts source - keep reference before HVG
if COUNT_LAYER and COUNT_LAYER in adata.layers:
    log(f"Using layer '{COUNT_LAYER}' as counts (max={adata.layers[COUNT_LAYER].max() if hasattr(adata.layers[COUNT_LAYER],'max') else adata.layers[COUNT_LAYER].data.max():.0f})")
    # Work on a copy to avoid modifying original
    adata.X = adata.layers[COUNT_LAYER].copy()
    # If there's a raw attribute with full genes, preserve it
    if hasattr(adata, 'raw') and adata.raw is not None:
        log("  (raw attribute detected, preserving)")
elif not COUNT_LAYER:
    log(f"Using .X as counts (max={adata.X.max() if hasattr(adata.X,'max') else adata.X.data.max():.0f})")
else:
    log(f"WARNING: layer '{COUNT_LAYER}' not found, using .X")
    COUNT_LAYER = ""

# Validate cell type key
if CELL_TYPE_KEY not in adata.obs:
    # fallback: try common alternatives
    for alt in ['cell_type_L3', 'cell_type', 'celltype', 'seurat_clusters']:
        if alt in adata.obs:
            log(f"Falling back to cell type key: '{alt}'")
            CELL_TYPE_KEY = alt
            break
    else:
        log(f"ERROR: No cell type key found. Available obs: {list(adata.obs.columns)[:20]}")
        sys.exit(1)

# QC metrics
log("Computing QC metrics...")
sc.pp.calculate_qc_metrics(adata, percent_top=None, log1p=False, inplace=True)

# HVG selection
log(f"Selecting top {N_HVG} HVG...")
adata_hvg = adata.copy()
try:
    if BATCH_KEY in adata_hvg.obs and adata_hvg.obs[BATCH_KEY].nunique() > 1:
        sc.pp.highly_variable_genes(adata_hvg, flavor='seurat_v3', n_top_genes=N_HVG, 
                                     subset=True, batch_key=BATCH_KEY)
    else:
        sc.pp.highly_variable_genes(adata_hvg, flavor='seurat_v3', n_top_genes=N_HVG, subset=True)
except (ImportError, ValueError) as e:
    log(f"  seurat_v3 failed ({e}), falling back to seurat flavor")
    sc.pp.highly_variable_genes(adata_hvg, flavor='seurat', n_top_genes=N_HVG, subset=True)

# Re-ensure X contains raw counts AFTER HVG subset
# (copy + HVG operations can sometimes modify X state)
if COUNT_LAYER and COUNT_LAYER in adata.layers:
    hvg_genes = list(adata_hvg.var_names)
    adata_hvg.X = adata[:, hvg_genes].layers[COUNT_LAYER].copy()
elif COUNT_LAYER and COUNT_LAYER not in adata.layers and adata_hvg.X.max() < 100:
    log(f"  WARNING: X max={adata_hvg.X.max():.1f}, may be log-normalized without count layer")

# scTour validation requires integer counts, and model expects float32
if hasattr(adata_hvg.X, 'data'):
    adata_hvg.X.data = np.round(adata_hvg.X.data).astype(np.float32)
else:
    adata_hvg.X = np.round(adata_hvg.X).astype(np.float32)

# Convert sparse X to dense for GPU compatibility (SciPy 1.15+ removed .A)
if hasattr(adata_hvg.X, 'toarray'):
    log("Converting sparse X → dense for GPU...")
    adata_hvg.X = adata_hvg.X.toarray().astype(np.float32)

log(f"After HVG: {adata_hvg.n_obs:,} cells × {adata_hvg.n_vars} genes (X max={adata_hvg.X.max():.1f})")

# Summary of cell types
cell_types = sorted(adata_hvg.obs[CELL_TYPE_KEY].unique())
n_ct = len(cell_types)
log(f"Cell types: {n_ct}")
for ct in cell_types:
    n = (adata_hvg.obs[CELL_TYPE_KEY] == ct).sum()
    if n >= 10:  # only print substantive groups
        log(f"  {ct}: {n:,}")

# Auto-adjust percent for large datasets
if adata_hvg.n_obs > 100000 and PERCENT_TRAIN == 0.3:
    PERCENT_TRAIN = 0.15
    log(f"Large dataset detected, auto-adjusted percent to {PERCENT_TRAIN}")

# =============================================================================
# TRAIN
# =============================================================================
log(f"Training scTour ({N_EPOCHS} epochs, {PERCENT_TRAIN*100:.0f}% cells)...")
tnode = sct.train.Trainer(
    adata_hvg,
    loss_mode='nb',
    percent=PERCENT_TRAIN,
    alpha_recon_lec=ALPHA_RECON_LEC,
    alpha_recon_lode=ALPHA_RECON_LODE,
    nepoch=N_EPOCHS,
    batch_size=BATCH_SIZE,
    random_state=RANDOM_SEED,
    use_gpu=USE_GPU
)

train_start = time.time()
tnode.train()
train_elapsed = time.time() - train_start
log(f"Training done in {train_elapsed:.0f}s ({train_elapsed/60:.1f} min)")

# =============================================================================
# INFER
# =============================================================================
log("Inferring pseudotime...")
adata_hvg.obs['sctour_ptime'] = tnode.get_time()
log(f"  range: [{adata_hvg.obs['sctour_ptime'].min():.4f}, {adata_hvg.obs['sctour_ptime'].max():.4f}]")

log("Inferring latent space...")
mix_zs, zs, pred_zs = tnode.get_latentsp(alpha_z=ALPHA_Z, alpha_predz=ALPHA_PREDZ)
adata_hvg.obsm['X_sctour'] = mix_zs
adata_hvg.obsm['X_sctour_z'] = zs
adata_hvg.obsm['X_sctour_predz'] = pred_zs

log("Inferring vector field...")
adata_hvg.obsm['X_sctour_VF'] = tnode.get_vector_field(
    adata_hvg.obs['sctour_ptime'].values,
    adata_hvg.obsm['X_sctour']
)

# =============================================================================
# SAVE MODEL (for cross-dataset prediction later)
# =============================================================================
model_dir = pathlib.Path(OUTPUT_DIR) / "sctour_model"
model_dir.mkdir(parents=True, exist_ok=True)
tnode.save_model(str(model_dir), f"sctour_{LINEAGE_NAME.lower()}")
log(f"Model saved to {model_dir}")

# =============================================================================
# UMAP + VISUALIZATION
# =============================================================================
log("Computing UMAP from scTour latent...")
adata_hvg_sorted = adata_hvg[np.argsort(adata_hvg.obs['sctour_ptime'].values), :]
sc.pp.neighbors(adata_hvg_sorted, use_rep='X_sctour', n_neighbors=N_NEIGHBORS, random_state=42)
sc.tl.umap(adata_hvg_sorted, min_dist=0.1, random_state=42)

fig_dir = pathlib.Path(OUTPUT_DIR) / "figures"
fig_dir.mkdir(exist_ok=True)

# --- Panel A: Overview UMAP ---
log("Plotting overview...")
fig, axs = plt.subplots(2, 2, figsize=(18, 16))

sc.pl.umap(adata_hvg_sorted, color=CELL_TYPE_KEY, ax=axs[0, 0],
           legend_loc='right margin', show=False, frameon=False,
           title=f'{LINEAGE_NAME}: Cell Types', palette='tab20')

sc.pl.umap(adata_hvg_sorted, color='sctour_ptime', ax=axs[0, 1],
           show=False, frameon=False, cmap='viridis',
           title='scTour Pseudotime')

if BATCH_KEY in adata_hvg_sorted.obs:
    sc.pl.umap(adata_hvg_sorted, color=BATCH_KEY, ax=axs[1, 0],
               show=False, frameon=False, title='Batch/Tissue')
else:
    axs[1, 0].text(0.5, 0.5, 'No batch key', ha='center', va='center',
                   transform=axs[1, 0].transAxes)

sct.vf.plot_vector_field(adata_hvg_sorted, zs_key='X_sctour', vf_key='X_sctour_VF',
                          use_rep_neigh='X_sctour', color=CELL_TYPE_KEY,
                          show=False, ax=axs[1, 1], legend_loc='none',
                          frameon=False, size=100, alpha=0.2)
axs[1, 1].set_title('scTour Vector Field')

fig.tight_layout()
fig.savefig(fig_dir / 'sctour_umap_overview.png', dpi=150, bbox_inches='tight')
plt.close(fig)

# --- Panel B: Pseudotime by cell type ---
log("Plotting pseudotime by cell type...")
fig, ax = plt.subplots(figsize=(max(12, n_ct * 0.35), 6))
order = adata_hvg.obs.groupby(CELL_TYPE_KEY)['sctour_ptime'].median().sort_values().index
adata_hvg.obs[CELL_TYPE_KEY] = pd.Categorical(
    adata_hvg.obs[CELL_TYPE_KEY], categories=order, ordered=True
)
colors = plt.cm.tab20(np.linspace(0, 1, min(n_ct, 20)))
bp = adata_hvg.obs.boxplot(column='sctour_ptime', by=CELL_TYPE_KEY, ax=ax,
                           rot=45, fontsize=7, grid=False, patch_artist=True,
                           return_type='dict')
if 'sctour_ptime' in bp:
    boxes = bp['sctour_ptime']['boxes']
    for patch, color in zip(boxes, 
                             colors * (len(boxes) // len(colors) + 1)):
        if hasattr(patch, 'set_facecolor'):
            patch.set_facecolor(color[:3] if len(color) > 3 else color)
            patch.set_alpha(0.7)
ax.set_title(f'{LINEAGE_NAME}: scTour Pseudotime by Cell Type')
ax.set_xlabel('')
ax.set_ylabel('Pseudotime')
fig.suptitle('')
fig.tight_layout()
fig.savefig(fig_dir / 'sctour_pseudotime_by_celltype.png', dpi=150, bbox_inches='tight')
plt.close(fig)

# --- Panel C: Pseudotime by batch ---
if BATCH_KEY in adata_hvg.obs:
    log("Plotting pseudotime by batch...")
    fig, ax = plt.subplots(figsize=(10, 5))
    for batch in sorted(adata_hvg.obs[BATCH_KEY].dropna().unique()):
        subset = adata_hvg.obs[adata_hvg.obs[BATCH_KEY] == batch]['sctour_ptime']
        if len(subset) > 50:
            ax.hist(subset.dropna(), bins=50, alpha=0.5, density=True,
                    label=f"{batch} (n={len(subset):,})")
    ax.set_xlabel('scTour Pseudotime')
    ax.set_ylabel('Density')
    ax.set_title(f'{LINEAGE_NAME}: Pseudotime by {BATCH_KEY}')
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(fig_dir / 'sctour_pseudotime_by_batch.png', dpi=150, bbox_inches='tight')
    plt.close(fig)

# =============================================================================
# SUMMARY STATS
# =============================================================================
log("Computing summary stats...")
summary_rows = []
for ct in adata_hvg.obs[CELL_TYPE_KEY].unique():
    subset = adata_hvg.obs[adata_hvg.obs[CELL_TYPE_KEY] == ct]['sctour_ptime']
    summary_rows.append({
        'cell_type': ct,
        'n_cells': len(subset),
        'mean_ptime': round(subset.mean(), 6),
        'median_ptime': round(subset.median(), 6),
        'std_ptime': round(subset.std(), 6),
    })
summary_df = pd.DataFrame(summary_rows).sort_values('median_ptime')
summary_df.to_csv(pathlib.Path(OUTPUT_DIR) / 'pseudotime_by_celltype.csv', index=False)

log(f"\nTop 5 earliest cell types (by median ptime):")
for _, row in summary_df.head(5).iterrows():
    log(f"  {row['cell_type']:<40s} median={row['median_ptime']:.4f}  n={row['n_cells']:,}")
log(f"\nTop 5 latest cell types:")
for _, row in summary_df.tail(5).iterrows():
    log(f"  {row['cell_type']:<40s} median={row['median_ptime']:.4f}  n={row['n_cells']:,}")

# Per-batch pseudotime stats
if BATCH_KEY in adata_hvg.obs:
    batch_summary = []
    for batch in adata_hvg.obs[BATCH_KEY].dropna().unique():
        subset = adata_hvg.obs[adata_hvg.obs[BATCH_KEY] == batch]['sctour_ptime']
        batch_summary.append({
            'batch': batch,
            'n_cells': int(len(subset)),
            'mean_ptime': round(subset.mean(), 6),
            'median_ptime': round(subset.median(), 6),
            'std_ptime': round(subset.std(), 6),
        })
    pd.DataFrame(batch_summary).to_csv(
        pathlib.Path(OUTPUT_DIR) / 'pseudotime_by_batch.csv', index=False
    )

# =============================================================================
# SAVE
# =============================================================================
log("Saving results...")
adata_hvg.write_h5ad(pathlib.Path(OUTPUT_DIR) / f'{LINEAGE_NAME.lower()}_sctour_results.h5ad', 
                     compression='gzip')

total_time = time.time() - t0
manifest = {
    'lineage': LINEAGE_NAME,
    'input_h5ad': INPUT_H5AD,
    'output_dir': OUTPUT_DIR,
    'n_cells': int(adata_hvg.n_obs),
    'n_genes_hvg': int(adata_hvg.n_vars),
    'cell_type_key': CELL_TYPE_KEY,
    'batch_key': BATCH_KEY,
    'count_layer': COUNT_LAYER,
    'percent_train': PERCENT_TRAIN,
    'n_epochs': N_EPOCHS,
    'random_seed': RANDOM_SEED,
    'train_time_min': round(train_elapsed / 60, 1),
    'total_time_min': round(total_time / 60, 1),
    'pseudotime_range': [float(adata_hvg.obs['sctour_ptime'].min()),
                          float(adata_hvg.obs['sctour_ptime'].max())],
    'cell_types': cell_types,
}
with open(pathlib.Path(OUTPUT_DIR) / 'manifest.json', 'w') as f:
    json.dump(manifest, f, indent=2, ensure_ascii=False)

log(f"\nDone! Total: {total_time/60:.1f} min | Train: {train_elapsed/60:.1f} min")
log(f"Results: {OUTPUT_DIR}")
log(f"Key outputs:")
log(f"  - {OUTPUT_DIR}/{LINEAGE_NAME.lower()}_sctour_results.h5ad")
log(f"  - {OUTPUT_DIR}/pseudotime_by_celltype.csv")
log(f"  - {OUTPUT_DIR}/figures/")
