#!/usr/bin/env python3
"""
scTour 7×5 可视化报告 — generate per-run + per-lineage + global summary plots.
====================================================================
Input:  data/py/20260614/sctour_7lineage/{lineage}/{tissue}/*_sctour.h5ad
Output: data/py/20260614/sctour_7lineage/viz/
"""

import scanpy as sc, numpy as np, pandas as pd, json, pathlib, time, sys
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

BASE = pathlib.Path('/home/h2048/data/py/20260614/sctour_7lineage')
VIZ_DIR = BASE / 'viz'
VIZ_DIR.mkdir(parents=True, exist_ok=True)

TISSUES = ['nose', 'sinus', 'respiratory airway', 'lung parenchyma', 'all']
TISSUE_SHORT = {'nose': 'Nose', 'sinus': 'Sinus',
                'respiratory airway': 'Airway', 'lung parenchyma': 'Lung',
                'all': 'All'}
LINEAGES = ['bcell', 'endothelial', 'epithelial', 'fibroblast', 'myeloid', 'smc', 'tnk']
LINEAGE_LABEL = {'bcell': 'B Cell', 'endothelial': 'Endothelial', 'epithelial': 'Epithelial',
                 'fibroblast': 'Fibroblast', 'myeloid': 'Myeloid', 'smc': 'SMC/Pericyte',
                 'tnk': 'T/NK Cell'}

MIN_CELLS_UMAP = 100

def find_ct_key(adata):
    for k in ['cell_type_L4', 'cell_type_L3', 'cell_type_L2', 'celltype']:
        if k in adata.obs: return k
    return adata.obs.columns[0]

def safe_load(path):
    """Load h5ad path, return None on failure."""
    try:
        return sc.read_h5ad(str(path))
    except Exception as e:
        print(f'  WARN: {path.name}: {e}', file=sys.stderr)
        return None

# ===========================================================================
# 1. PER-RUN: pseudotime UMAP + celltype boxplot
# ===========================================================================
print("=" * 60)
print("PHASE 1: Per-run UMAP + boxplot")
print("=" * 60)

for lineage in LINEAGES:
    ld = VIZ_DIR / lineage
    ld.mkdir(parents=True, exist_ok=True)
    
    for tissue in TISSUES:
        h5 = BASE / lineage / tissue / f'{lineage}_{tissue.replace(" ","_")}_sctour.h5ad'
        if not h5.exists(): continue
        
        adata = safe_load(h5)
        if adata is None or adata.n_obs < MIN_CELLS_UMAP: continue
        
        ct_key = find_ct_key(adata)
        tlabel = TISSUE_SHORT.get(tissue, tissue)
        name = f'{lineage}/{tissue}'
        print(f'  {name}: {adata.n_obs} cells, CT={ct_key}')
        
        # --- UMAP from scTour latent ---
        if 'X_sctour' in adata.obsm and adata.n_obs >= 200:
            try:
                sc.pp.neighbors(adata, use_rep='X_sctour', n_neighbors=min(15, adata.n_obs-1), random_state=42)
                sc.tl.umap(adata, min_dist=0.3, random_state=42)
                has_umap = True
            except Exception:
                has_umap = False
        else:
            has_umap = False
        
        # --- Figure ---
        ncol = 2 if has_umap else 1
        fig, axs = plt.subplots(1, ncol, figsize=(7 * ncol, 5.5))
        if ncol == 1: axs = [axs]
        fig.suptitle(f'{LINEAGE_LABEL[lineage]} — {tlabel}\n(n={adata.n_obs:,})', fontsize=11, weight='bold')
        
        if has_umap:
            sc.pl.umap(adata, color='sctour_ptime', ax=axs[0], show=False, frameon=False,
                       cmap='viridis', title=f'scTour Pseudotime [{adata.obs.sctour_ptime.min():.2f},{adata.obs.sctour_ptime.max():.2f}]')
        
        # Boxplot
        ax = axs[1] if has_umap else axs[0]
        order = adata.obs.groupby(ct_key, observed=False)['sctour_ptime'].median().sort_values().index
        adata.obs[ct_key] = pd.Categorical(adata.obs[ct_key], categories=order, ordered=True)
        adata.obs.boxplot(column='sctour_ptime', by=ct_key, ax=ax, rot=45, fontsize=5.5,
                          grid=False, patch_artist=True, return_type='dict')
        ax.set_title('Pseudotime by Cell Type'); ax.set_xlabel('')
        fig.suptitle('')
        
        plt.tight_layout()
        fig.savefig(str(ld / f'{tissue.replace(" ","_")}_umap_boxplot.png'), dpi=120, bbox_inches='tight')
        plt.close(fig)

# ===========================================================================
# 2. PER-LINEAGE: cross-tissue pseudotime comparison
# ===========================================================================
print("\n" + "=" * 60)
print("PHASE 2: Per-lineage cross-tissue comparison")
print("=" * 60)

for lineage in LINEAGES:
    # Collect all-tissue data for each tissue
    tissues_data = {}
    for tissue in TISSUES:
        h5 = BASE / lineage / tissue / f'{lineage}_{tissue.replace(" ","_")}_sctour.h5ad'
        if not h5.exists(): continue
        adata = safe_load(h5)
        if adata is None: continue
        tissues_data[tissue] = adata
    
    if len(tissues_data) < 2: continue
    print(f'  {lineage}: {len(tissues_data)} tissues')
    
    # --- Figure A: histogram overlay ---
    fig, ax = plt.subplots(figsize=(10, 5))
    colors = plt.cm.Set2(np.linspace(0, 1, len(tissues_data)))
    for (tissue, adata), c in zip(tissues_data.items(), colors):
        ax.hist(adata.obs['sctour_ptime'].values, bins=40, alpha=0.4, density=True,
                color=c, label=f'{TISSUE_SHORT[tissue]} (n={adata.n_obs:,})')
    ax.set_xlabel('scTour Pseudotime'); ax.set_ylabel('Density')
    ax.set_title(f'{LINEAGE_LABEL[lineage]}: Pseudotime Distribution by Tissue')
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(str(VIZ_DIR / lineage / 'pseudotime_hist_by_tissue.png'), dpi=120, bbox_inches='tight')
    plt.close(fig)
    
    # --- Figure B: median ptime heatmap (cell types × tissues) ---
    all_cts = set()
    ct_medians = {}
    for tissue, adata in tissues_data.items():
        ct_key = find_ct_key(adata)
        med = adata.obs.groupby(ct_key, observed=False)['sctour_ptime'].median()
        ct_medians[tissue] = med
        all_cts.update(med.index)
    
    all_cts = sorted(all_cts, key=lambda ct: np.mean([ct_medians[t].get(ct, np.nan) for t in tissues_data]), reverse=True)
    tissue_list = [t for t in TISSUES if t in tissues_data]
    
    mat = np.full((len(all_cts), len(tissue_list)), np.nan)
    for j, tissue in enumerate(tissue_list):
        for i, ct in enumerate(all_cts):
            mat[i, j] = ct_medians[tissue].get(ct, np.nan)
    
    fig, ax = plt.subplots(figsize=(max(6, len(tissue_list)*1.5), max(6, len(all_cts)*0.35)))
    im = ax.imshow(mat, aspect='auto', cmap='RdYlBu_r', vmin=0, vmax=1)
    ax.set_xticks(range(len(tissue_list))); ax.set_xticklabels([TISSUE_SHORT[t] for t in tissue_list], rotation=45, ha='right')
    ax.set_yticks(range(len(all_cts))); ax.set_yticklabels([c[:35] for c in all_cts], fontsize=6)
    plt.colorbar(im, ax=ax, label='Median Pseudotime')
    ax.set_title(f'{LINEAGE_LABEL[lineage]}: Pseudotime Heatmap')
    # Annotate
    for i in range(len(all_cts)):
        for j in range(len(tissue_list)):
            if not np.isnan(mat[i,j]):
                ax.text(j, i, f'{mat[i,j]:.2f}', ha='center', va='center', fontsize=5,
                        color='white' if mat[i,j] < 0.3 or mat[i,j] > 0.7 else 'black')
    fig.tight_layout()
    fig.savefig(str(VIZ_DIR / lineage / 'pseudotime_heatmap_cross_tissue.png'), dpi=150, bbox_inches='tight')
    plt.close(fig)

# ===========================================================================
# 3. GLOBAL SUMMARY
# ===========================================================================
print("\n" + "=" * 60)
print("PHASE 3: Global summary")
print("=" * 60)

# --- 3A: All-lineage, all-tissue median ptime summary ---
summary_rows = []
for lineage in LINEAGES:
    for tissue in TISSUES:
        h5 = BASE / lineage / tissue / f'{lineage}_{tissue.replace(" ","_")}_sctour.h5ad'
        if not h5.exists(): continue
        adata = safe_load(h5)
        if adata is None: continue
        ct_key = find_ct_key(adata)
        for ct in adata.obs[ct_key].unique():
            s = adata.obs[adata.obs[ct_key] == ct]['sctour_ptime']
            summary_rows.append({
                'lineage': lineage, 'tissue': tissue,
                'cell_type': str(ct), 'n': int(len(s)),
                'median_ptime': round(float(s.median()), 4),
                'mean_ptime': round(float(s.mean()), 4),
            })
df = pd.DataFrame(summary_rows)
df.to_csv(VIZ_DIR / 'global_pseudotime_summary.csv', index=False)
print(f'  Saved: global_pseudotime_summary.csv ({len(df)} rows)')

# --- 3B: lineage-level average ptime per tissue ---
fig, ax = plt.subplots(figsize=(12, 5))
lineage_means = df.groupby(['lineage', 'tissue'])['mean_ptime'].mean().unstack()
lineage_means = lineage_means.reindex(index=LINEAGES, columns=[t for t in TISSUES if t in lineage_means.columns])
lineage_means.plot(kind='bar', ax=ax, colormap='Set2')
ax.set_xlabel('Lineage'); ax.set_ylabel('Mean Pseudotime')
ax.set_title('Global: Mean scTour Pseudotime by Lineage × Tissue')
ax.legend(fontsize=7, title='Tissue'); ax.tick_params(axis='x', rotation=45)
fig.tight_layout()
fig.savefig(str(VIZ_DIR / 'global_mean_ptime_by_lineage_tissue.png'), dpi=120, bbox_inches='tight')
plt.close(fig)

# --- 3C: heatmap of mean ptime (lineage × tissue) ---
fig, ax = plt.subplots(figsize=(8, 5))
mat2 = lineage_means.values
im = ax.imshow(mat2, aspect='auto', cmap='RdYlBu_r', vmin=0, vmax=1)
ax.set_xticks(range(len(lineage_means.columns)))
ax.set_xticklabels([TISSUE_SHORT.get(c, c) for c in lineage_means.columns], rotation=45, ha='right')
ax.set_yticks(range(len(lineage_means.index)))
ax.set_yticklabels([LINEAGE_LABEL[l] for l in lineage_means.index])
for i in range(len(lineage_means.index)):
    for j in range(len(lineage_means.columns)):
        v = mat2[i, j]
        if not np.isnan(v):
            ax.text(j, i, f'{v:.2f}', ha='center', va='center', fontsize=9,
                    color='white' if v < 0.3 or v > 0.7 else 'black')
plt.colorbar(im, ax=ax, label='Mean Pseudotime')
ax.set_title('Global: Lineage × Tissue Mean Pseudotime')
fig.tight_layout()
fig.savefig(str(VIZ_DIR / 'global_heatmap_mean_ptime.png'), dpi=150, bbox_inches='tight')
plt.close(fig)

# --- 3D: cell count table ---
count_df = df.pivot_table(index='lineage', columns='tissue', values='n', aggfunc='sum', fill_value=0)
count_df = count_df.reindex(index=LINEAGES, columns=[t for t in TISSUES if t in count_df.columns], fill_value=0)
count_df.to_csv(VIZ_DIR / 'global_cell_counts.csv')
print(f'  Saved: global_cell_counts.csv')

print(f"\nDONE — all figures in {VIZ_DIR}")
