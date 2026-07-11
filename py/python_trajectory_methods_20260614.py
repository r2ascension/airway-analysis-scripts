#!/usr/bin/env python3
"""
Python trajectory methods — DPT + Palantir + PHATE on scTour h5ad files.
Runs on all 7 lineages × 5 tissues (35 h5ad files).
Previously blocked by Seurat v5 GetAssayData deprecation;
now bypasses R entirely using pre-computed scTour h5ad files.
"""
import scanpy as sc
import numpy as np
import pandas as pd
import pathlib
import sys
import time
import json
import warnings
warnings.filterwarnings('ignore')

# ── Config ──
BASE = pathlib.Path('/home/h2048/data/py/20260614/sctour_7lineage')
OUT = pathlib.Path('/home/h2048/data/py/20260614/python_trajectory')
OUT.mkdir(parents=True, exist_ok=True)

TISSUES = ['nose', 'sinus', 'respiratory airway', 'lung parenchyma']
LINEAGES = ['bcell', 'endothelial', 'epithelial', 'fibroblast', 'myeloid', 'smc', 'tnk']

# Per-method toggles (packages checked below)
RUN_DPT = True
RUN_PHATE = False    # disabled: graphtools dep chain not resolved in scvi_env
RUN_PALANTIR = False  # disabled: same, needs palantir + graphtools

# ── PHATE ──
try:
    import phate
    HAVE_PHATE = True
except ImportError:
    HAVE_PHATE = False
    print("PHATE not available, skipping")

# ── Palantir ──
try:
    import palantir
    HAVE_PALANTIR = True
except ImportError:
    HAVE_PALANTIR = False
    print("Palantir not available, skipping")

# ── Summary log ──
results = []


def find_ct_col(adata):
    """Find best cell type column."""
    for k in ['cell_type_L3', 'cell_type_L2', 'cell_type_scanvi_filt',
              'ann_level_3', 'CellType', 'cell_type']:
        if k in adata.obs.columns:
            return k
    return None


def run_dpt(adata, lineage, tissue):
    """Diffusion Pseudotime (scanpy built-in).

    Fixes for 2026-06-14 re-run:
    - scanpy 1.11.5 requires adata.uns['iroot'] before dpt() produces 'dpt_pseudotime'
    - Some scTour h5ad files lack X_pca (tnk lineage) → fallback to X_sctour
    - Recompute neighbors with available rep to avoid stale-graph issues
    """
    t0 = time.time()
    try:
        # Pick the right representation for neighbors
        avail_reps = list(adata.obsm.keys())
        if 'X_pca' in avail_reps:
            use_rep = 'X_pca'
        elif 'X_sctour' in avail_reps:
            use_rep = 'X_sctour'
        elif 'X_scvi' in avail_reps:
            use_rep = 'X_scvi'
        else:
            # Compute PCA from scratch
            sc.pp.pca(adata, n_comps=50)
            use_rep = 'X_pca'

        # Always recompute neighbors on the chosen rep (scTour neighbors may be stale)
        sc.pp.neighbors(adata, use_rep=use_rep)
        sc.tl.diffmap(adata)

        # Set root cell: use DC1-extreme cell as root (standard heuristic)
        dc1 = adata.obsm['X_diffmap'][:, 0]
        iroot = int(np.argmin(dc1))  # minimum DC1 = least differentiated
        adata.uns['iroot'] = iroot

        sc.tl.dpt(adata)
        adata.obs['dpt_pseudotime'] = adata.obs['dpt_pseudotime'].astype(float)
        elapsed = time.time() - t0
        return {'method': 'DPT', 'lineage': lineage, 'tissue': tissue,
                'n_cells': adata.n_obs, 'time_s': round(elapsed, 1),
                'status': 'OK', 'root': f'cell_{iroot}'}
    except Exception as e:
        elapsed = time.time() - t0
        return {'method': 'DPT', 'lineage': lineage, 'tissue': tissue,
                'n_cells': adata.n_obs, 'time_s': round(elapsed, 1),
                'status': f'FAIL: {str(e)[:120]}', 'root': 'auto'}


def run_phate(adata, lineage, tissue):
    """PHATE dimensionality reduction."""
    if not HAVE_PHATE or not RUN_PHATE:
        return None
    t0 = time.time()
    try:
        phate_op = phate.PHATE(n_jobs=-2, random_state=42)
        X_phate = phate_op.fit_transform(adata.X)
        adata.obsm['X_phate'] = X_phate
        elapsed = time.time() - t0
        return {'method': 'PHATE', 'lineage': lineage, 'tissue': tissue,
                'n_cells': adata.n_obs, 'time_s': round(elapsed, 1),
                'status': 'OK'}
    except Exception as e:
        elapsed = time.time() - t0
        return {'method': 'PHATE', 'lineage': lineage, 'tissue': tissue,
                'n_cells': adata.n_obs, 'time_s': round(elapsed, 1),
                'status': f'FAIL: {str(e)[:120]}'}


def run_palantir(adata, lineage, tissue):
    """Palantir trajectory inference."""
    if not HAVE_PALANTIR or not RUN_PALANTIR:
        return None
    t0 = time.time()
    try:
        # Palantir needs diffusion maps first
        if 'X_diffmap' not in adata.obsm:
            if 'neighbors' not in adata.uns:
                sc.pp.neighbors(adata, use_rep='X_pca')
            sc.tl.diffmap(adata)

        dm_res = adata.obsm['X_diffmap']
        n_comps = min(10, dm_res.shape[1] - 1)

        # Run Palantir
        pr_res = palantir.utils.run_diffusion_maps(adata, n_components=n_comps)
        ms_data = palantir.utils.determine_multiscale_space(adata)

        # Impute
        imputed = palantir.utils.run_magic_imputation(adata)

        # Compute pseudotime — use first diffusion component as root guess
        root_idx = np.argmin(dm_res[:, 0])
        root_cell = adata.obs_names[root_idx]

        pr_res = palantir.core.run_palantir(
            ms_data, early_cell=root_cell,
            num_waypoints=min(500, adata.n_obs // 4),
            n_jobs=-2
        )

        adata.obs['palantir_pseudotime'] = pr_res.pseudotime.values
        adata.obs['palantir_entropy'] = pr_res.entropy.values
        adata.obsm['X_palantir_branch_probs'] = pr_res.branch_probs.values \
            if hasattr(pr_res, 'branch_probs') else np.zeros((adata.n_obs, 1))

        elapsed = time.time() - t0
        return {'method': 'Palantir', 'lineage': lineage, 'tissue': tissue,
                'n_cells': adata.n_obs, 'time_s': round(elapsed, 1),
                'status': 'OK',
                'n_branches': pr_res.branch_probs.shape[1] if hasattr(pr_res, 'branch_probs') else 1}
    except Exception as e:
        elapsed = time.time() - t0
        return {'method': 'Palantir', 'lineage': lineage, 'tissue': tissue,
                'n_cells': adata.n_obs, 'time_s': round(elapsed, 1),
                'status': f'FAIL: {str(e)[:120]}'}


# ═══ MAIN ═══
total = len(LINEAGES) * len(TISSUES)
done = 0

for L in LINEAGES:
    for T in TISSUES:
        h5 = BASE / L / T / f'{L}_{T}_sctour.h5ad'
        if not h5.exists():
            print(f"  SKIP (missing): {L}/{T}")
            continue

        done += 1
        print(f"[{done}/{total}] {L}/{T}", flush=True)

        try:
            adata = sc.read_h5ad(str(h5))
            ct_col = find_ct_col(adata)
            if ct_col:
                n_ct = adata.obs[ct_col].nunique()
                print(f"  {adata.n_obs} cells, {n_ct} cell types, CT={ct_col}", flush=True)
            else:
                print(f"  {adata.n_obs} cells, no CT column found!", flush=True)

            # DPT
            if RUN_DPT:
                r = run_dpt(adata, L, T)
                results.append(r)
                print(f"  DPT: {r['status']} ({r['time_s']}s)", flush=True)

            # PHATE
            if RUN_PHATE and HAVE_PHATE:
                r = run_phate(adata, L, T)
                if r:
                    results.append(r)
                    print(f"  PHATE: {r['status']} ({r['time_s']}s)", flush=True)

            # Palantir
            if RUN_PALANTIR and HAVE_PALANTIR:
                r = run_palantir(adata, L, T)
                if r:
                    results.append(r)
                    print(f"  Palantir: {r['status']} ({r['time_s']}s)", flush=True)

            # Save updated h5ad
            out_dir = OUT / L / T
            out_dir.mkdir(parents=True, exist_ok=True)
            out_path = out_dir / f'{L}_{T.replace(" ","_")}_python_traj.h5ad'
            adata.write_h5ad(str(out_path))
            print(f"  Saved: {out_path}", flush=True)

        except Exception as e:
            results.append({'method': 'LOAD', 'lineage': L, 'tissue': T,
                           'status': f'FAIL: {str(e)[:120]}'})
            print(f"  LOAD ERROR: {e}", flush=True)

# ── Save summary ──
df = pd.DataFrame(results)
summary_path = OUT / 'python_trajectory_summary.tsv'
df.to_csv(summary_path, sep='\t', index=False)
print(f"\n=== DONE: {len(df)} results → {summary_path} ===")
print(df.groupby(['method', 'status']).size().to_string())
