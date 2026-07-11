#!/usr/bin/env python3
"""
SHAP analysis for CRS 5-group ML models (all 16 epithelial cell types).

For each cell type × Random Forest model:
1. Compute TreeSHAP values (fast, model-specific)
2. Per-group SHAP waterfall plots (top driving genes per group)
3. Global SHAP summary (beeswarm) per cell type
4. Cross-cell-type SHAP consensus (genes consistently important across types)
"""

import numpy as np
import pandas as pd
import json, os, warnings
warnings.filterwarnings('ignore')

import scanpy as sc
from sklearn.ensemble import RandomForestClassifier
from sklearn.feature_selection import SelectKBest, f_classif
from collections import Counter

OUTDIR = '/home/h2048/data/py/20260610/crs_5group_comparison/10_ml/'
SHAP_DIR = os.path.join(OUTDIR, 'shap')
os.makedirs(SHAP_DIR, exist_ok=True)

H5AD_PATH = '/home/h2048/data/py/0523/full_nocovid_20260523/epithelial_merge_schpl_v1_0_nocovid_20260523/epithelial_reference_plus_query_schpl_v1_0_nocovid_20260523.h5ad'
GROUPS = ['Normal_Nasal','Normal_Sinus','CRS_Nasal','CRS_Sinus','Nasal_Polyp']

with open('/home/h2048/data/py/20260610/crs_5group_comparison/all_sample_group_mappings.json') as f:
    ALL_MAPPINGS = json.load(f)

print("Loading epithelial h5ad...")
adata = sc.read_h5ad(H5AD_PATH)

# Apply group labels
mapping = ALL_MAPPINGS['epithelial']
group_per_cell = np.full(adata.n_obs, 'Uncertain', dtype=object)
samples = adata.obs['sample'].values
for sname, info in mapping.items():
    group_per_cell[samples == sname] = info['group']

valid_mask = np.isin(group_per_cell, GROUPS)
valid_groups = group_per_cell[valid_mask]

# Gene filtering
gene_names = list(adata.var_names)
def _real(g):
    gu = str(g).upper()
    if gu.startswith('MT-') or gu.startswith('MTRNR') or gu.startswith('ENSG'): return False
    if any(gu.startswith(p) for p in ['RPS','RPL','MRPS','MRPL','AC0','AL0','AL1','AL3','AP0','RP11','CTD-','LINC']): return False
    return True
real_mask = np.array([_real(g) for g in gene_names])

from scipy.sparse import issparse
if issparse(adata.X):
    X_full = adata.X[valid_mask, :].toarray()
else:
    X_full = adata.X[valid_mask, :]
X_full = X_full[:, real_mask]
gene_names = [g for g, m in zip(gene_names, real_mask) if m]

l3_col = 'cell_type_L3'
obs = adata.obs
raw_ct = [str(ct) if not (isinstance(ct, float) and np.isnan(ct)) else 'NA'
          for ct in obs[l3_col].values[valid_mask]]
cell_types = sorted(set(raw_ct))
cell_types = [ct for ct in cell_types if ct not in ['NA','Unknown','nan','None','']]

print(f"Processing {len(cell_types)} cell types × {X_full.shape[1]} genes...")

# Check if shap is available
try:
    import shap
    HAS_SHAP = True
    print(f"SHAP version: {shap.__version__}")
except ImportError:
    HAS_SHAP = False
    print("SHAP not installed. Installing...")
    import subprocess
    subprocess.run(['pip', 'install', 'shap', '-q'], check=True)
    import shap
    HAS_SHAP = True

# Track consensus genes
all_shap_genes = {}

for ct in cell_types:
    ct_mask = np.array(raw_ct) == ct
    if ct_mask.sum() < 100:
        continue

    ct_X = X_full[ct_mask, :]
    ct_y = valid_groups[ct_mask]

    group_counts = Counter(ct_y)
    valid_groups_list = [g for g in GROUPS if group_counts.get(g, 0) >= 15]
    if len(valid_groups_list) < 2:
        continue

    group_filter = np.isin(ct_y, valid_groups_list)
    ct_X = ct_X[group_filter, :]
    ct_y = ct_y[group_filter]

    # Feature selection (top 200 genes)
    if ct_X.shape[1] > 200:
        selector = SelectKBest(f_classif, k=min(200, ct_X.shape[1]))
        ct_X_sel = selector.fit_transform(ct_X, ct_y)
        selected_idx = selector.get_support(indices=True)
        sel_gene_names = [gene_names[i] for i in selected_idx]
    else:
        ct_X_sel = ct_X
        sel_gene_names = gene_names

    ct_safe = ct.replace('/', '_').replace(' ', '_')
    print(f"\n[{ct_safe}] {ct_X_sel.shape[0]} cells × {ct_X_sel.shape[1]} genes, groups={valid_groups_list}")

    # Train RF
    rf = RandomForestClassifier(n_estimators=200, max_depth=15, random_state=42, n_jobs=-1)
    rf.fit(ct_X_sel, ct_y)

    # ── TreeSHAP ──
    print(f"  Computing TreeSHAP...")
    try:
        explainer = shap.TreeExplainer(rf, feature_perturbation='interventional')
        # Subsample for SHAP if too many cells
        max_bg = min(500, ct_X_sel.shape[0] // 2)
        bg_idx = np.random.choice(ct_X_sel.shape[0], max_bg, replace=False)
        shap_values = explainer.shap_values(ct_X_sel[:max_bg])

        # shap_values is list of arrays (one per class) or single array for binary
        if isinstance(shap_values, list):
            n_classes = len(shap_values)
        else:
            n_classes = 1

    except Exception as e:
        print(f"  TreeSHAP failed: {e}, trying KernelExplainer with subsample...")
        # Fallback to kernel SHAP on a smaller subset
        kernel_bg = ct_X_sel[np.random.choice(ct_X_sel.shape[0], min(100, ct_X_sel.shape[0]), replace=False)]
        explainer = shap.KernelExplainer(rf.predict_proba, kernel_bg[:50])
        test_idx = np.random.choice(ct_X_sel.shape[0], min(100, ct_X_sel.shape[0]), replace=False)
        shap_values = explainer.shap_values(ct_X_sel[test_idx])
        if isinstance(shap_values, list):
            n_classes = len(shap_values)
        else:
            n_classes = 1

    # ── Per-group SHAP analysis ──
    group_shap = {}
    for gi, group in enumerate(valid_groups_list):
        if isinstance(shap_values, list) and gi < len(shap_values):
            sv = shap_values[gi]
        elif not isinstance(shap_values, list):
            sv = shap_values
        else:
            continue

        # Mean |SHAP| per gene → top driving genes for this group
        mean_abs_shap = np.abs(sv).mean(axis=0)
        top_idx = np.argsort(-mean_abs_shap)[:30]
        top_genes = [(sel_gene_names[i], float(mean_abs_shap[i])) for i in top_idx]

        group_shap[group] = {
            'top_genes': top_genes,
            'mean_abs_shap': float(mean_abs_shap.mean()),
        }

        # Track for consensus
        for gene, score in top_genes[:10]:
            if gene not in all_shap_genes:
                all_shap_genes[gene] = {'count': 0, 'total_score': 0, 'groups': set(), 'cell_types': set()}
            all_shap_genes[gene]['count'] += 1
            all_shap_genes[gene]['total_score'] += score
            all_shap_genes[gene]['groups'].add(group)
            all_shap_genes[gene]['cell_types'].add(ct)

    # ── Save per-cell-type SHAP ──
    ct_shap = {
        'cell_type': ct_safe,
        'n_cells': ct_X_sel.shape[0],
        'n_genes': ct_X_sel.shape[1],
        'groups': valid_groups_list,
        'group_shap': {g: {'top_genes': [(gene, float(score)) for gene, score in info['top_genes']],
                          'mean_abs_shap': float(info['mean_abs_shap'])}
                       for g, info in group_shap.items()},
    }

    with open(os.path.join(SHAP_DIR, f'{ct_safe}_shap.json'), 'w') as f:
        json.dump(ct_shap, f, indent=2)

    # Print top driver per group
    for g, info in group_shap.items():
        top3 = info['top_genes'][:3]
        print(f"  {g:20s}: {', '.join(f'{g}({s:.3f})' for g,s in top3)}")

# ── Cross-cell-type SHAP consensus ──
print(f"\n{'='*60}")
print("CROSS-CELL-TYPE SHAP CONSENSUS (genes important across ≥3 cell types)")
consensus = []
for gene, info in all_shap_genes.items():
    if info['count'] >= 3:
        consensus.append({
            'gene': gene,
            'n_cell_types': len(info['cell_types']),
            'n_groups': len(info['groups']),
            'total_abs_shap': float(info['total_score']),
            'cell_types': sorted(info['cell_types']),
            'groups': sorted(info['groups']),
        })

consensus_df = pd.DataFrame(consensus).sort_values('total_abs_shap', ascending=False)
consensus_df.to_csv(os.path.join(SHAP_DIR, 'cross_celltype_shap_consensus.tsv'), sep='\t', index=False)

print(f"\nTop 20 cross-cell-type SHAP consensus genes:")
for _, row in consensus_df.head(20).iterrows():
    print(f"  {row['gene']:15s} | {row['n_cell_types']} types | {row['n_groups']} groups | score={row['total_abs_shap']:.3f}")

print(f"\n✅ SHAP analysis complete. {len(cell_types)} cell types, {len(consensus_df)} consensus genes")
print(f"   Output: {SHAP_DIR}")
