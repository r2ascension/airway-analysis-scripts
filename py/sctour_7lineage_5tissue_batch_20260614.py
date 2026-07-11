#!/usr/bin/env python3
"""
scTour 7-lineage × 5-tissue (4 tissues + all) batch runner — GPU (scvi_env)
=======================================================================
Each run: scTour train + inference → h5ad + CSV + checkpoint.
Output: data/py/20260614/sctour_{lineage}/{tissue}/
"""

import scanpy as sc, sctour as sct, numpy as np, pandas as pd, json, pathlib, time, torch, sys, os, traceback

# ── Config ──────────────────────────────────────────────────────────
LINEAGES = {
    'bcell': {
        'input': '/home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/bcell_tissue_comparison_final.h5ad',
        'ct_key': 'cell_type_L3',
        'tissue_key': 'tissue',
        'count_layer': 'counts',
    },
    'endothelial': {
        'input': '/home/h2048/data/py/0508/stromal_branch_rerun_rm_endothelial6_52_20260508/endothelial/adata_endothelial_reference_v1_5_branchwise.h5ad',
        'ct_key': 'cell_type_L3',
        'tissue_key': 'tissue',
        'count_layer': 'counts',
    },
    'epithelial': {
        'input': '/home/h2048/data/R/0508/epithelial_tissue_comparison_v1_3_3_rm_leiden14_17_20260508/epithelial_tissue_comparison_final.h5ad',
        'ct_key': 'cell_type_L3',
        'tissue_key': 'tissue',
        'count_layer': 'counts',
    },
    'fibroblast': {
        'input': '/home/h2048/data/py/0508/stromal_branch_rerun_rm_endothelial6_52_20260508/fibroblast/adata_fibroblast_reference_v1_5_branchwise.h5ad',
        'ct_key': 'cell_type_L3',
        'tissue_key': 'tissue',
        'count_layer': 'counts',
    },
    'myeloid': {
        'input': '/home/h2048/data/R/0416/myeloid_tissue_comparison_v1_2_3_20260416/myeloid_tissue_comparison_final.h5ad',
        'ct_key': 'cell_type_L3',
        'tissue_key': 'tissue',
        'count_layer': 'counts',
    },
    'smc': {
        'input': '/home/h2048/data/py/0508/stromal_branch_rerun_rm_endothelial6_52_20260508/smc/adata_smc_reference_v1_5_branchwise.h5ad',
        'ct_key': 'cell_type_L3',
        'tissue_key': 'tissue',
        'count_layer': 'counts',
    },
    'tnk': {
        'input': '/home/h2048/data/R/0508/tnk_tissue_comparison_v2_6_4_rm_choir23_28_31_41_ofa41_66_20260508/tnk_tissue_comparison_final.h5ad',
        'ct_key': 'cell_type_L4',
        'tissue_key': 'tissue',
        'count_layer': 'counts',
    },
}

OUT_BASE = pathlib.Path('/home/h2048/data/py/20260614/sctour_7lineage')
TISSUES = ['nose', 'sinus', 'respiratory airway', 'lung parenchyma']
MIN_CELLS_PER_TISSUE = 50  # skip tissues with fewer cells

LOG_DIR = pathlib.Path('/home/h2048/logs/20260614')
LOG_DIR.mkdir(parents=True, exist_ok=True)

# scTour auto-params based on cell count
def auto_params(n_cells):
    if n_cells < 500:
        return dict(percent=0.8, n_hvg=1000, batch_size=256, nepoch=200)
    elif n_cells < 2000:
        return dict(percent=0.5, n_hvg=1500, batch_size=512, nepoch=200)
    elif n_cells < 10000:
        return dict(percent=0.3, n_hvg=2000, batch_size=1024, nepoch=150)
    elif n_cells < 50000:
        return dict(percent=0.15, n_hvg=2000, batch_size=2048, nepoch=150)
    else:
        return dict(percent=0.08, n_hvg=2000, batch_size=2048, nepoch=150)


def log(msg):
    ts = time.strftime('%H:%M:%S')
    print(f'[{ts}] {msg}', flush=True)


def run_one(adata, out_dir, name):
    """Train scTour on adata, save all outputs. Returns True on success."""
    out = pathlib.Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    
    # Prepare counts
    adata.X = adata.layers['counts'].copy() if 'counts' in adata.layers else adata.X.copy()
    sc.pp.calculate_qc_metrics(adata, percent_top=None, log1p=False, inplace=True)
    
    # HVG
    params = auto_params(adata.n_obs)
    adata_hvg = adata.copy()
    try:
        sc.pp.highly_variable_genes(adata_hvg, flavor='seurat_v3', n_top_genes=params['n_hvg'], subset=True)
    except Exception:
        sc.pp.highly_variable_genes(adata_hvg, flavor='seurat', n_top_genes=params['n_hvg'], subset=True)
    
    # Ensure counts survive HVG subset
    hvg_genes = list(adata_hvg.var_names)
    if 'counts' in adata.layers:
        adata_hvg.X = adata[:, hvg_genes].layers['counts'].copy()
    
    # Round & sparse→dense for GPU
    if hasattr(adata_hvg.X, 'data'):
        adata_hvg.X.data = np.round(adata_hvg.X.data).astype(np.float32)
    if hasattr(adata_hvg.X, 'toarray'):
        adata_hvg.X = adata_hvg.X.toarray().astype(np.float32)
    else:
        adata_hvg.X = np.round(adata_hvg.X).astype(np.float32)
    
    # Train
    log(f'{name}: training ({adata_hvg.n_obs} cells, {params["n_hvg"]} HVG, %={params["percent"]}, ep={params["nepoch"]})')
    tnode = sct.train.Trainer(adata_hvg, loss_mode='nb', percent=params['percent'],
        nepoch=params['nepoch'], batch_size=params['batch_size'],
        random_state=42, use_gpu=True)
    train_t0 = time.time()
    tnode.train()
    log(f'{name}: trained in {time.time() - train_t0:.0f}s')
    
    # Save checkpoint
    (out / 'model').mkdir(exist_ok=True)
    tnode.save_model(str(out / 'model'), 'sctour_model')
    
    # Infer
    adata_hvg.obs['sctour_ptime'] = tnode.get_time()
    mix_zs, _, _ = tnode.get_latentsp(0.5, 0.5)
    adata_hvg.obsm['X_sctour'] = mix_zs
    
    # Summary CSV
    cfg = LINEAGES[name.split('/')[0]]
    ct_key = cfg['ct_key'] if '/' not in name else next(
        (k for k in ['cell_type_L4', 'cell_type_L3', 'cell_type_L2'] if k in adata_hvg.obs), adata_hvg.obs.columns[0])
    
    rows = []
    for ct in adata_hvg.obs[ct_key].unique():
        s = adata_hvg.obs[adata_hvg.obs[ct_key] == ct]['sctour_ptime']
        rows.append({'cell_type': str(ct), 'n': int(len(s)), 'median': round(float(s.median()), 6)})
    pd.DataFrame(rows).sort_values('median').to_csv(out / 'pseudotime_by_celltype.csv', index=False)
    
    # Save
    fname = name.replace('/', '_')
    adata_hvg.write_h5ad(str(out / f'{fname}_sctour.h5ad'), compression='gzip')
    
    m = {'name': name, 'n_cells': int(adata_hvg.n_obs), 'n_hvg': params['n_hvg'],
         'train_params': params, 'total_time_s': round(time.time() - t0),
         'ptime_range': [float(adata_hvg.obs.sctour_ptime.min()), float(adata_hvg.obs.sctour_ptime.max())]}
    json.dump(m, (out / 'manifest.json').open('w'), indent=2)
    
    sd = pd.DataFrame(rows).sort_values('median')
    if len(sd) >= 2:
        early = sd['cell_type'].iloc[0][:25]; late = sd['cell_type'].iloc[-1][:25]
        log(f'{name}: ptime [{m["ptime_range"][0]:.3f},{m["ptime_range"][1]:.3f}] earliest={early}({sd.iloc[0]["median"]:.3f}) latest={late}({sd.iloc[-1]["median"]:.3f})')
    
    torch.cuda.empty_cache()
    return True


# ── Main ─────────────────────────────────────────────────────────────
def main():
    # Allow filtering: python script.py bcell nose
    target_lineage = sys.argv[1] if len(sys.argv) > 1 else None
    target_tissue = sys.argv[2] if len(sys.argv) > 2 else None
    
    total = 0; success = 0; failed = []
    
    for lname, cfg in LINEAGES.items():
        if target_lineage and lname != target_lineage: continue
        
        log(f'=== Loading {lname} ===')
        adata = sc.read_h5ad(cfg['input'])
        tk = cfg['tissue_key']
        
        # Ensure .X is counts
        if cfg['count_layer'] and cfg['count_layer'] in adata.layers:
            adata.X = adata.layers[cfg['count_layer']].copy()
        
        # Run per tissue
        for tissue in TISSUES:
            if target_tissue and tissue != target_tissue: continue
            sub = adata[adata.obs[tk] == tissue]
            if sub.n_obs < MIN_CELLS_PER_TISSUE:
                log(f'  {lname}/{tissue}: SKIP ({sub.n_obs} cells < {MIN_CELLS_PER_TISSUE})')
                continue
            name = f'{lname}/{tissue}'
            out_dir = OUT_BASE / lname / tissue
            total += 1
            try:
                if run_one(sub.copy(), str(out_dir), name):
                    success += 1
            except Exception as e:
                log(f'  {name}: FAILED - {e}')
                traceback.print_exc()
                failed.append(name)
        
        # Run all tissues combined
        name = f'{lname}/all'
        if not target_tissue or target_tissue == 'all':
            out_dir = OUT_BASE / lname / 'all'
            total += 1
            try:
                if run_one(adata.copy(), str(out_dir), name):
                    success += 1
            except Exception as e:
                log(f'  {name}: FAILED - {e}')
                traceback.print_exc()
                failed.append(name)
    
    log(f'\n{"="*60}')
    log(f'DONE: {success}/{total} succeeded')
    if failed:
        log(f'FAILED: {failed}')
    log(f'Output: {OUT_BASE}')


if __name__ == '__main__':
    main()
