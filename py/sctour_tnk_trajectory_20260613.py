#!/usr/bin/env python3
"""
scTour TNK trajectory inference pipeline (2026-06-13)
=====================================================
Runs scTour pseudotime, latent space, and vector field inference on the
cleaned TNK tissue comparison dataset.

Compares/validates against:
- Cell type biology (NK resting → cytotoxic → exhausted; CD4/CD8 naive → memory → effector)
- Existing Monocle3 trajectory results
- Tissue-level batch effects

Outputs:
- Pseudotime per cell (.obs['sctour_ptime'])
- Latent space (.obsm['X_sctour'])
- Vector field (.obsm['X_sctour_VF'])
- UMAP visualizations
- Summary metrics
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
import sys

# =============================================================================
# CONFIG
# =============================================================================
INPUT_H5AD = "/home/h2048/data/R/0508/tnk_tissue_comparison_v2_6_4_rm_choir23_28_31_41_ofa41_66_20260508/tnk_tissue_comparison_final.h5ad"
OUTPUT_DIR = "/home/h2048/data/py/20260613/sctour_tnk"
CELL_TYPE_KEY = "cell_type_L4"
BATCH_KEY = "tissue"
N_HVG = 2000
N_NEIGHBORS = 15
PERCENT_TRAIN = 0.3  # 30% for training ~9K cells
N_EPOCHS = 400
ALPHA_RECON_LEC = 0.5
ALPHA_RECON_LODE = 0.5
ALPHA_Z = 0.5
ALPHA_PREDZ = 0.5
RANDOM_SEEDS = [42, 123, 456]  # For robustness check

pathlib.Path(OUTPUT_DIR).mkdir(parents=True, exist_ok=True)

# =============================================================================
# LOAD & PREPARE
# =============================================================================
t0 = time.time()
print("=" * 70)
print("scTour TNK Trajectory Inference Pipeline")
print(f"Started: {pd.Timestamp.now()}")
print(f"Output: {OUTPUT_DIR}")
print("=" * 70)

adata = sc.read_h5ad(INPUT_H5AD)
print(f"\nLoaded: {adata.n_obs} cells × {adata.n_vars} genes")

# scTour expects raw UMI counts in .X for loss_mode='nb'
adata.X = adata.layers['counts'].copy()
print(f"X set to raw counts (max={adata.X.max() if hasattr(adata.X,'max') else adata.X.data.max():.0f})")

# QC metrics required by scTour
sc.pp.calculate_qc_metrics(adata, percent_top=None, log1p=False, inplace=True)
print(f"QC metrics added")

# Select HVG (subset to top genes for speed)
print(f"\nSelecting top {N_HVG} HVG...")
adata_hvg = adata.copy()
try:
    sc.pp.highly_variable_genes(adata_hvg, flavor='seurat_v3', n_top_genes=N_HVG, subset=True, batch_key=BATCH_KEY)
except (ImportError, ValueError) as e:
    print(f"  seurat_v3 failed ({e}), falling back to seurat flavor without batch_key")
    sc.pp.highly_variable_genes(adata_hvg, flavor='seurat', n_top_genes=N_HVG, subset=True)
print(f"After HVG: {adata_hvg.n_obs} cells × {adata_hvg.n_vars} genes")

# Store cell type colors for reuse
cell_types = sorted(adata_hvg.obs[CELL_TYPE_KEY].unique())
n_ct = len(cell_types)
print(f"\nCell types ({n_ct}):")
for ct in cell_types:
    n = (adata_hvg.obs[CELL_TYPE_KEY] == ct).sum()
    print(f"  {ct}: {n}")

# =============================================================================
# TRAIN sctour MODEL
# =============================================================================
print("\n" + "=" * 70)
print("TRAINING scTour MODEL")
print("=" * 70)

tnode = sct.train.Trainer(
    adata_hvg,
    loss_mode='nb',
    percent=PERCENT_TRAIN,
    alpha_recon_lec=ALPHA_RECON_LEC,
    alpha_recon_lode=ALPHA_RECON_LODE,
    nepoch=N_EPOCHS,
    random_state=RANDOM_SEEDS[0]
)

train_start = time.time()
tnode.train()
train_elapsed = time.time() - train_start
print(f"Training completed in {train_elapsed:.0f}s ({train_elapsed/60:.1f} min)")

# =============================================================================
# INFER CELLULAR DYNAMICS
# =============================================================================
print("\n" + "=" * 70)
print("INFERRING CELLULAR DYNAMICS")
print("=" * 70)

# 1) Pseudotime
adata_hvg.obs['sctour_ptime'] = tnode.get_time()
print(f"Pseudotime range: [{adata_hvg.obs['sctour_ptime'].min():.4f}, {adata_hvg.obs['sctour_ptime'].max():.4f}]")

# 2) Latent space
mix_zs, zs, pred_zs = tnode.get_latentsp(alpha_z=ALPHA_Z, alpha_predz=ALPHA_PREDZ)
adata_hvg.obsm['X_sctour'] = mix_zs
adata_hvg.obsm['X_sctour_z'] = zs
adata_hvg.obsm['X_sctour_predz'] = pred_zs
print(f"Latent space shape: {mix_zs.shape}")

# 3) Vector field
adata_hvg.obsm['X_sctour_VF'] = tnode.get_vector_field(
    adata_hvg.obs['sctour_ptime'].values,
    adata_hvg.obsm['X_sctour']
)
print(f"Vector field shape: {adata_hvg.obsm['X_sctour_VF'].shape}")

# =============================================================================
# UMAP + VISUALIZATION
# =============================================================================
print("\n" + "=" * 70)
print("VISUALIZATION")
print("=" * 70)

# Sort by pseudotime for better UMAP trajectory
adata_hvg = adata_hvg[np.argsort(adata_hvg.obs['sctour_ptime'].values), :]

# Compute UMAP from scTour latent space
sc.pp.neighbors(adata_hvg, use_rep='X_sctour', n_neighbors=N_NEIGHBORS, random_state=42)
sc.tl.umap(adata_hvg, min_dist=0.1, random_state=42)

# Also use existing refined UMAP for comparison
# (need to transfer since HVG subset changed obs names)
if 'X_umap_refined' in adata.obsm:
    existing_umap = pd.DataFrame(
        adata.obsm['X_umap_refined'],
        index=adata.obs_names,
        columns=['UMAP1_ref', 'UMAP2_ref']
    )
    # Transfer to HVG subset
    common = adata_hvg.obs_names.intersection(existing_umap.index)
    umap_ref = existing_umap.loc[common].values
    adata_hvg = adata_hvg[common].copy()
    adata_hvg.obsm['X_umap_refined'] = umap_ref
    print(f"Transferred X_umap_refined for {len(common)} cells")

fig_dir = pathlib.Path(OUTPUT_DIR) / "figures"
fig_dir.mkdir(exist_ok=True)

# --- Panel A: scTour UMAP - cell type + pseudotime ---
fig, axs = plt.subplots(1, 3, figsize=(24, 7))

sc.pl.umap(adata_hvg, color=CELL_TYPE_KEY, ax=axs[0], 
           legend_loc='right margin', show=False, frameon=False,
           title='Cell Type (L4)', palette='tab20')

sc.pl.umap(adata_hvg, color='sctour_ptime', ax=axs[1],
           show=False, frameon=False, cmap='viridis',
           title='scTour Pseudotime')

sc.pl.umap(adata_hvg, color=BATCH_KEY, ax=axs[2],
           show=False, frameon=False,
           title='Tissue (Batch)', palette='Set1')

fig.tight_layout()
fig.savefig(fig_dir / 'sctour_umap_overview.png', dpi=150, bbox_inches='tight')
plt.close(fig)
print("Saved: sctour_umap_overview.png")

# --- Panel B: Vector field ---
fig, axs = plt.subplots(1, 2, figsize=(16, 7))

sc.pl.umap(adata_hvg, color=CELL_TYPE_KEY, ax=axs[0],
           legend_loc='right margin', show=False, frameon=False,
           title='Cell Types', palette='tab20')

sct.vf.plot_vector_field(adata_hvg, zs_key='X_sctour', vf_key='X_sctour_VF',
                          use_rep_neigh='X_sctour', color=CELL_TYPE_KEY, 
                          show=False, ax=axs[1], legend_loc='none',
                          frameon=False, size=80, alpha=0.25)
axs[1].set_title('scTour Vector Field')

fig.tight_layout()
fig.savefig(fig_dir / 'sctour_vector_field.png', dpi=150, bbox_inches='tight')
plt.close(fig)
print("Saved: sctour_vector_field.png")

# --- Panel C: Pseudotime by cell type (boxplot) ---
fig, ax = plt.subplots(figsize=(16, 6))
order = adata_hvg.obs.groupby(CELL_TYPE_KEY)['sctour_ptime'].median().sort_values().index
adata_hvg.obs[CELL_TYPE_KEY] = pd.Categorical(adata_hvg.obs[CELL_TYPE_KEY], categories=order, ordered=True)

colors = plt.cm.tab20(np.linspace(0, 1, n_ct))
bp = adata_hvg.obs.boxplot(column='sctour_ptime', by=CELL_TYPE_KEY, ax=ax,
                           rot=45, fontsize=7, grid=False, patch_artist=True,
                           return_type='dict')
for patch, color in zip(bp['sctour_ptime']['boxes'], colors):
    patch.set_facecolor(color)
    patch.set_alpha(0.7)
ax.set_title('scTour Pseudotime Distribution by Cell Type')
ax.set_xlabel('')
ax.set_ylabel('Pseudotime')
fig.suptitle('')
fig.tight_layout()
fig.savefig(fig_dir / 'sctour_pseudotime_by_celltype.png', dpi=150, bbox_inches='tight')
plt.close(fig)
print("Saved: sctour_pseudotime_by_celltype.png")

# --- Panel D: Pseudotime by tissue ---
if BATCH_KEY in adata_hvg.obs:
    fig, ax = plt.subplots(figsize=(10, 5))
    for tissue in adata_hvg.obs[BATCH_KEY].unique():
        subset = adata_hvg.obs[adata_hvg.obs[BATCH_KEY] == tissue]['sctour_ptime']
        ax.hist(subset, bins=50, alpha=0.5, label=f"{tissue} (n={len(subset)})", density=True)
    ax.set_xlabel('scTour Pseudotime')
    ax.set_ylabel('Density')
    ax.set_title('Pseudotime Distribution by Tissue')
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(fig_dir / 'sctour_pseudotime_by_tissue.png', dpi=150, bbox_inches='tight')
    plt.close(fig)
    print("Saved: sctour_pseudotime_by_tissue.png")

# --- Panel E: Combined pseudotime + vector field on existing UMAP ---
if 'X_umap_refined' in adata_hvg.obsm:
    fig, axs = plt.subplots(1, 3, figsize=(24, 7))
    
    sc.pl.embedding(adata_hvg, basis='umap_refined', color=CELL_TYPE_KEY, 
                    ax=axs[0], legend_loc='right margin', show=False, frameon=False,
                    title='Cell Type (Refined UMAP)', palette='tab20')
    
    sc.pl.embedding(adata_hvg, basis='umap_refined', color='sctour_ptime',
                    ax=axs[1], show=False, frameon=False, cmap='viridis',
                    title='scTour Pseudotime (Refined UMAP)')
    
    sct.vf.plot_vector_field(adata_hvg, zs_key='X_sctour', vf_key='X_sctour_VF',
                              use_rep_neigh='X_sctour', color=CELL_TYPE_KEY,
                              show=False, ax=axs[2], legend_loc='none',
                              frameon=False, size=80, alpha=0.25, 
                              basis='umap_refined')
    axs[2].set_title('Vector Field (Refined UMAP)')
    
    fig.tight_layout()
    fig.savefig(fig_dir / 'sctour_refined_umap_overview.png', dpi=150, bbox_inches='tight')
    plt.close(fig)
    print("Saved: sctour_refined_umap_overview.png")

# =============================================================================
# ROBUSTNESS CHECK
# =============================================================================
print("\n" + "=" * 70)
print("ROBUSTNESS CHECK (multiple random seeds)")
print("=" * 70)

pseudotime_corrs = {}
for seed in RANDOM_SEEDS[1:]:
    print(f"\nTraining with random_state={seed}...")
    try:
        adata_test = adata.copy()
        sc.pp.highly_variable_genes(adata_test, flavor='seurat_v3', n_top_genes=N_HVG, 
                                     subset=True, batch_key=BATCH_KEY)
        tnode2 = sct.train.Trainer(adata_test, loss_mode='nb', percent=PERCENT_TRAIN,
                                   alpha_recon_lec=ALPHA_RECON_LEC,
                                   alpha_recon_lode=ALPHA_RECON_LODE,
                                   nepoch=N_EPOCHS,
                                   random_state=seed)
        tnode2.train()
        ptime2 = tnode2.get_time()
        
        # Align cells and compute correlation
        common_cells = adata_hvg.obs_names.intersection(adata_test.obs_names)
        p1 = adata_hvg[common_cells].obs['sctour_ptime'].values
        p2 = adata_test[common_cells].obs['sctour_ptime'] = ptime2[
            [list(adata_test.obs_names).index(c) for c in common_cells]
        ]
        
        # Spearman correlation
        corr = np.corrcoef(p1, p2)[0, 1]
        pseudotime_corrs[f'seed_{seed}_vs_seed_{RANDOM_SEEDS[0]}'] = float(corr)
        print(f"  Pearson r = {corr:.4f}")
    except Exception as e:
        print(f"  FAILED: {e}")

# =============================================================================
# SUMMARY STATS
# =============================================================================
print("\n" + "=" * 70)
print("SUMMARY")
print("=" * 70)

# Per-cell-type pseudotime stats
summary_rows = []
for ct in adata_hvg.obs[CELL_TYPE_KEY].unique():
    subset = adata_hvg.obs[adata_hvg.obs[CELL_TYPE_KEY] == ct]['sctour_ptime']
    summary_rows.append({
        'cell_type': ct,
        'n_cells': len(subset),
        'mean_ptime': subset.mean(),
        'median_ptime': subset.median(),
        'std_ptime': subset.std(),
    })
summary_df = pd.DataFrame(summary_rows).sort_values('median_ptime')
summary_df.to_csv(pathlib.Path(OUTPUT_DIR) / 'pseudotime_by_celltype.csv', index=False)
print("\nTop 10 earliest (by median pseudotime):")
print(summary_df.head(10)[['cell_type', 'median_ptime', 'n_cells']].to_string(index=False))
print("\nTop 10 latest (by median pseudotime):")
print(summary_df.tail(10)[['cell_type', 'median_ptime', 'n_cells']].to_string(index=False))

# Save results
print(f"\nSaving results to {OUTPUT_DIR}...")

# Save obs+obsm to the HVG adata
adata_hvg.write_h5ad(pathlib.Path(OUTPUT_DIR) / 'tnk_sctour_results.h5ad', compression='gzip')

# Save manifest
manifest = {
    'input_h5ad': INPUT_H5AD,
    'output_dir': OUTPUT_DIR,
    'n_cells': int(adata_hvg.n_obs),
    'n_genes_hvg': int(adata_hvg.n_vars),
    'cell_type_key': CELL_TYPE_KEY,
    'batch_key': BATCH_KEY,
    'percent_train': PERCENT_TRAIN,
    'n_epochs': N_EPOCHS,
    'random_seed': RANDOM_SEEDS[0],
    'loss_mode': 'nb',
    'alpha_recon_lec': ALPHA_RECON_LEC,
    'alpha_recon_lode': ALPHA_RECON_LODE,
    'alpha_z': ALPHA_Z,
    'alpha_predz': ALPHA_PREDZ,
    'train_time_seconds': round(train_elapsed, 1),
    'total_time_seconds': round(time.time() - t0, 1),
    'pseudotime_range': [float(adata_hvg.obs['sctour_ptime'].min()), 
                          float(adata_hvg.obs['sctour_ptime'].max())],
    'robustness_correlations': pseudotime_corrs,
    'cell_types': cell_types,
}
with open(pathlib.Path(OUTPUT_DIR) / 'manifest.json', 'w') as f:
    json.dump(manifest, f, indent=2, ensure_ascii=False)

print(f"\nDone! Total time: {(time.time() - t0) / 60:.1f} min")
print(f"Results: {OUTPUT_DIR}")
