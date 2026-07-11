#!/usr/bin/env python3
"""scTour checkpoint recovery — use scvi_env GPU to produce missing outputs."""
import scanpy as sc, sctour as sct, numpy as np, pandas as pd, json, pathlib, time, matplotlib, torch
matplotlib.use('Agg'); import matplotlib.pyplot as plt
import scipy.sparse

# Monkey-patch: SciPy 1.15+ removed .A — use .toarray() instead
_sctour_get_time = sct.train.Trainer._get_time
_sctour_get_latentsp = sct.train.Trainer._get_latentsp

@staticmethod
@torch.no_grad()
def _patched_get_time(model, X):
    """Patched to use .toarray() instead of deprecated .A"""
    model.eval()
    if sparse.issparse(X):
        X = X.toarray()
    X = torch.tensor(X).to(model.device)
    ts, _, _ = model.encoder(X)
    ts = ts.ravel()
    return ts

@staticmethod
@torch.no_grad()
def _patched_get_latentsp(model, X, alpha_z=.5, alpha_predz=.5, step_size=None, step_wise=False, batch_size=None):
    """Patched to use .toarray() instead of deprecated .A"""
    model.eval()
    if sparse.issparse(X):
        X = X.toarray()
    # Move X to GPU
    X_tensor = torch.tensor(X).to(model.device)
    zs, pred_zs, mix_zs = model.get_latentsp(X_tensor, alpha_z, alpha_predz, step_size, step_wise, batch_size)
    return mix_zs.detach().cpu().numpy(), zs.detach().cpu().numpy(), pred_zs.detach().cpu().numpy()

sct.train.Trainer._get_time = _patched_get_time
sct.train.Trainer._get_latentsp = _patched_get_latentsp

LINEAGES = {
    'tnk': pathlib.Path('/home/h2048/data/py/20260613/sctour_tnk'),
    'epithelial': pathlib.Path('/home/h2048/data/py/20260613/sctour_epithelial'),
}

for name, out in LINEAGES.items():
    ckpt_path = out / 'sctour_model' / f'sctour_{name}.pth'
    if not ckpt_path.exists():
        print(f"{name}: NO CHECKPOINT, skipping")
        continue
    
    t0 = time.time()
    print(f"\n{'='*60}\n{name.upper()} RECOVERY\n{'='*60}")
    
    ckpt = torch.load(str(ckpt_path), map_location='cuda')
    adata_hvg = ckpt['adata']
    print(f"Loaded {adata_hvg.n_obs:,} cells x {adata_hvg.n_vars} genes", flush=True)
    
    # Rebuild trainer from checkpoint metadata
    tnode = sct.train.Trainer(
        adata_hvg, loss_mode='nb', percent=ckpt['percent'], nepoch=ckpt['nepoch'],
        batch_size=ckpt['batch_size'], random_state=ckpt['random_state'],
        drop_last=ckpt['drop_last'], lr=ckpt['lr'], wt_decay=ckpt['wt_decay'],
        eps=ckpt['eps'], val_frac=ckpt['val_frac'], use_gpu=ckpt.get('use_gpu', False))
    tnode.model.load_state_dict(ckpt['model_state_dict'])
    # Move to GPU
    tnode.model.cuda()
    print("Model restored → GPU", flush=True)
    
    # Infer
    adata_hvg.obs['sctour_ptime'] = tnode.get_time()
    print(f"Pseudotime: [{adata_hvg.obs.sctour_ptime.min():.4f}, {adata_hvg.obs.sctour_ptime.max():.4f}]", flush=True)
    
    mix_zs, zs, pred_zs = tnode.get_latentsp(alpha_z=0.5, alpha_predz=0.5)
    adata_hvg.obsm['X_sctour'] = mix_zs
    adata_hvg.obsm['X_sctour_VF'] = tnode.get_vector_field(
        adata_hvg.obs.sctour_ptime.values, mix_zs)
    
    # Determine best cell type key
    CT = None
    for k in ['cell_type_L4', 'cell_type_L3', 'celltype']:
        if k in adata_hvg.obs:
            CT = k; break
    if CT is None: CT = adata_hvg.obs.columns[0]
    
    # Pseudotime per cell type
    summary = []
    for ct in adata_hvg.obs[CT].unique():
        s = adata_hvg.obs[adata_hvg.obs[CT] == ct]['sctour_ptime']
        summary.append({'cell_type': ct, 'n': len(s), 'median': round(s.median(), 6),
                        'mean': round(s.mean(), 6), 'std': round(s.std(), 6)})
    pd.DataFrame(summary).sort_values('median').to_csv(out / 'pseudotime_by_celltype.csv', index=False)
    
    # Per-batch
    BATCH = None
    for k in ['tissue', 'batch']:
        if k in adata_hvg.obs: BATCH = k; break
    if BATCH:
        bs = []
        for b in adata_hvg.obs[BATCH].dropna().unique():
            s = adata_hvg.obs[adata_hvg.obs[BATCH] == b]['sctour_ptime']
            bs.append({'batch': b, 'n': int(len(s)), 'median': round(s.median(), 6),
                       'mean': round(s.mean(), 6)})
        if bs: pd.DataFrame(bs).to_csv(out / 'pseudotime_by_batch.csv', index=False)
    
    # Boxplot — fixed RGBA
    n_ct = adata_hvg.obs[CT].nunique()
    fig, ax = plt.subplots(figsize=(max(12, n_ct * 0.35), 6))
    order = adata_hvg.obs.groupby(CT, observed=False)['sctour_ptime'].median().sort_values().index
    adata_hvg.obs[CT] = pd.Categorical(adata_hvg.obs[CT], categories=order, ordered=True)
    bp = adata_hvg.obs.boxplot(column='sctour_ptime', by=CT, ax=ax, rot=45, fontsize=7,
                                grid=False, patch_artist=True, return_type='dict')
    cmap = plt.cm.tab20
    for i, patch in enumerate(bp['sctour_ptime']['boxes']):
        patch.set_facecolor(cmap(i % 20))
        patch.set_alpha(0.7)
    ax.set_title(f'{name.upper()}: scTour Pseudotime by Cell Type')
    ax.set_xlabel(''); fig.suptitle('')
    fig.tight_layout()
    fig.savefig(str(out / 'figures' / 'sctour_pseudotime_by_celltype.png'), dpi=150, bbox_inches='tight')
    plt.close(fig)
    
    # Save results
    adata_hvg.write_h5ad(str(out / f'{name}_sctour_results.h5ad'), compression='gzip')
    
    m = {'lineage': name, 'n_cells': int(adata_hvg.n_obs), 'n_hvg': int(adata_hvg.n_vars),
         'ptime_range': [float(adata_hvg.obs.sctour_ptime.min()), float(adata_hvg.obs.sctour_ptime.max())],
         'recovery_time_s': round(time.time() - t0)}
    json.dump(m, (out / 'manifest.json').open('w'), indent=2)
    
    sd = pd.DataFrame(summary).sort_values('median')
    print(f"\nTop 5 earliest:")
    for _, r in sd.head(5).iterrows():
        print(f"  {r.cell_type:<50s} n={r.n:>7d}  median={r.median:.4f}")
    print(f"Top 5 latest:")
    for _, r in sd.tail(5).iterrows():
        print(f"  {r.cell_type:<50s} n={r.n:>7d}  median={r.median:.4f}")
    print(f"Done in {time.time() - t0:.0f}s | vram used: {torch.cuda.max_memory_allocated()/1e9:.1f}GB")
    torch.cuda.empty_cache()

print("\n=== ALL RECOVERIES COMPLETE ===")
