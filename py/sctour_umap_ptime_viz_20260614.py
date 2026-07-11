#!/usr/bin/env python3
"""scTour UMAP + pseudotime overlays — uses pre-existing X_umap — fast."""
import scanpy as sc, numpy as np, pathlib, time
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASE = pathlib.Path('/home/h2048/data/py/20260614/sctour_7lineage')
TS = {'nose':'Nose','sinus':'Sinus','respiratory airway':'Airway',
      'lung parenchyma':'Lung','all':'All'}
LL = {'bcell':'B','endothelial':'Endo','epithelial':'Epi',
      'fibroblast':'Fibro','myeloid':'Myel','smc':'SMC','tnk':'TNK'}
TISSUES = list(TS.keys()); L7 = list(LL.keys())

t0 = time.time(); done = 0

for L in L7:
    # ── per‑tissue UMAP with pseudotime ──
    for T in TISSUES:
        png = BASE/'viz'/L/f'{T.replace(" ","_")}_umap_ptime.png'
        if png.exists(): done += 1; continue

        h5 = BASE/L/T/f'{L}_{T.replace(" ","_")}_sctour.h5ad'
        if not h5.exists(): continue
        try: ad = sc.read_h5ad(str(h5))
        except: continue
        if ad.n_obs < 30: continue

        fig, axs = plt.subplots(1, 2, figsize=(13, 5))
        b = 'X_umap' if 'X_umap' in ad.obsm else 'umap'

        if b in ad.obsm:
            sc.pl.embedding(ad, basis=b, color='sctour_ptime', ax=axs[0],
                           show=False, frameon=False, cmap='viridis',
                           title=f'{LL[L]} {TS[T]} — scTour Pseudotime')
        ct = next((k for k in ['cell_type_L4','cell_type_L3','cell_type_L2']
                   if k in ad.obs), None)
        if ct and b in ad.obsm:
            sc.pl.embedding(ad, basis=b, color=ct, ax=axs[1],
                           show=False, frameon=False, legend_loc='right margin',
                           title=f'Cell Types ({ct})')

        fig.tight_layout(); fig.savefig(str(png), dpi=120, bbox_inches='tight')
        plt.close(fig); done += 1

    # ── cross‑tissue panel: 5-columns UMAP all with pseudotime ──
    cross_png = BASE/'viz'/L/'umap_pseudotime_cross_tissue.png'
    if not cross_png.exists():
        fig, axs = plt.subplots(1, 5, figsize=(28, 5.5))
        for i, T in enumerate(TISSUES):
            h5 = BASE/L/T/f'{L}_{T.replace(" ","_")}_sctour.h5ad'
            if not h5.exists():
                axs[i].text(.5,.5,'N/A',ha='center',va='center',transform=axs[i].transAxes); continue
            try: ad = sc.read_h5ad(str(h5))
            except: continue
            b = 'X_umap' if 'X_umap' in ad.obsm else 'umap'
            if b in ad.obsm:
                sc.pl.embedding(ad, basis=b, color='sctour_ptime', ax=axs[i],
                               show=False, frameon=False, cmap='viridis',
                               title=f'{TS[T]} (n={ad.n_obs:,})')
        fig.suptitle(f'{L.upper()} — scTour Pseudotime Across Tissues', fontsize=14, weight='bold')
        fig.tight_layout(); fig.savefig(str(cross_png), dpi=150, bbox_inches='tight')
        plt.close(fig); done += 1

    print(f'  {L}: {done} plots in {time.time()-t0:.0f}s', flush=True)

print(f'DONE: {done} plots in {time.time()-t0:.0f}s')
print(f'Output: {BASE}/viz/*/')
