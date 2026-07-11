#!/usr/bin/env python3
"""
计算7种主要细胞类型（Annotation lineage）在L2和L3水平上，4个组织间的OR值。
仅包含 tissue_sampling_method 为 donor_lung 或 biopsy 的样本。

方法：
1. 使用 L2→lineage 的多数映射确定每个L2/L3类型所属的lineage
2. 对每个 lineage 内的 L2/L3 子类型，使用 Fisher's exact test 计算组织间 OR
3. FDR 多重检验校正

输出目录: data/py/20260614/
"""

import h5py
import numpy as np
import pandas as pd
from collections import Counter, defaultdict
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests
import os, sys, warnings
warnings.filterwarnings('ignore')

# ── Config ──────────────────────────────────────────────
H5AD_PATH = '/home/h2048/data/coredata0524/coredata0524_allcells_scanvi_l1_20260524.h5ad'
OUTPUT_DIR = '/home/h2048/data/py/20260614'
ALLOWED_SAMPLING = {'donor_lung', 'biopsy'}
TISSUES = ['nose', 'lung parenchyma', 'sinus', 'respiratory airway']

# L2 -> lineage mapping (majority rule from cross-tab)
L2_TO_LINEAGE = {
    'Alveolar': 'Epithelial',
    'Alveolar macrophages': 'Myeloid',
    'Atypical_Memory_B': 'B',
    'Basal_Lineage': 'Epithelial',
    'CD4 T cells': 'T',
    'CD8 T cells': 'T',
    'Ciliated_Lineage': 'Epithelial',
    'Classical monocytes': 'Myeloid',
    'DC': 'Myeloid',
    'DC2': 'Myeloid',
    'Endothelial': 'Endothelial',
    'Fibroblast': 'Fibroblast',
    'Interstitial macrophages': 'Myeloid',
    'Intestinal macrophages': 'Myeloid',
    'Macrophages': 'Myeloid',
    'Mast cells': 'Myeloid',
    'Memory_B': 'B',
    'NK cells': 'T',
    'Naive_B': 'B',
    'Non-classical monocytes': 'Myeloid',
    'Pericyte': 'SMC',
    'Plasma': 'B',
    'Rare_Specialized': 'Epithelial',
    'SMG': 'Epithelial',
    'Secretory_Lineage': 'Epithelial',
    'Smooth_Muscle': 'SMC',
    'pDC': 'B',
}

MAJOR_TYPES = ['Epithelial', 'Endothelial', 'Myeloid', 'Fibroblast', 'T', 'SMC', 'B']

os.makedirs(OUTPUT_DIR, exist_ok=True)

# ── Helper ──────────────────────────────────────────────
def read_cat(f, col):
    cat = f['obs'][col]
    codes = cat['codes'][:]
    categories = cat['categories'][:]
    cats = [c.decode('utf-8') if isinstance(c, bytes) else str(c) for c in categories]
    return np.array([cats[c] if c >= 0 else 'NA' for c in codes])

# ── Load metadata ───────────────────────────────────────
print("Loading metadata from h5ad...")
f = h5py.File(H5AD_PATH, 'r')

tissue = read_cat(f, 'tissue')
sampling = read_cat(f, 'tissue_sampling_method')
l2 = read_cat(f, 'cell_type_L2')
l3 = read_cat(f, 'cell_type_L3')
sample = read_cat(f, 'sample')
n_total = len(tissue)

# Filter to donor_lung or biopsy
keep_mask = np.isin(sampling, list(ALLOWED_SAMPLING))
print(f"Total cells: {n_total}")
print(f"After filtering to donor_lung|biopsy: {keep_mask.sum()} ({keep_mask.sum()/n_total*100:.1f}%)")

tissue_f = tissue[keep_mask]
l2_f = l2[keep_mask]
l3_f = l3[keep_mask]
sample_f = sample[keep_mask]

# Build L3 -> L2 mapping (majority rule)
l3_to_l2 = {}
for l2v, l3v in zip(l2_f, l3_f):
    if l3v not in l3_to_l2:
        l3_to_l2[l3v] = defaultdict(int)
    l3_to_l2[l3v][l2v] += 1

l3_to_l2_final = {}
for l3v, l2_counts in l3_to_l2.items():
    l3_to_l2_final[l3v] = max(l2_counts, key=l2_counts.get)

# Print lineage composition
print("\nLineage composition:")
for lin in MAJOR_TYPES:
    l2_types = sorted([k for k, v in L2_TO_LINEAGE.items() if v == lin])
    l3_types = sorted([k for k, v in l3_to_l2_final.items() 
                       if v in L2_TO_LINEAGE and L2_TO_LINEAGE[v] == lin])
    print(f"  {lin}: {len(l2_types)} L2 types, {len(l3_types)} L3 types")

f.close()

# ── OR computation ──────────────────────────────────────
def compute_pairwise_or(tissue_arr, celltype_arr, cell_types_of_interest):
    """Fisher OR between all tissue pairs for given cell types."""
    results = []
    df = pd.DataFrame({'tissue': tissue_arr, 'cell_type': celltype_arr})
    tissue_counts = df.groupby(['tissue', 'cell_type']).size().unstack(fill_value=0)
    for t in TISSUES:
        if t not in tissue_counts.index:
            tissue_counts.loc[t] = 0
    tissue_totals = tissue_counts.sum(axis=1)
    
    for ct in cell_types_of_interest:
        if ct not in tissue_counts.columns:
            continue
        for i, ta in enumerate(TISSUES):
            for j, tb in enumerate(TISSUES):
                if i >= j:
                    continue
                a = int(tissue_counts.loc[ta, ct]) if ct in tissue_counts.columns else 0
                b = int(tissue_totals[ta] - a)
                c = int(tissue_counts.loc[tb, ct]) if ct in tissue_counts.columns else 0
                d = int(tissue_totals[tb] - c)
                if a + c == 0:
                    continue
                table = np.array([[a, b], [c, d]])
                try:
                    odds_ratio, p_value = fisher_exact(table)
                except:
                    continue
                if a > 0 and b > 0 and c > 0 and d > 0:
                    se_log_or = np.sqrt(1/a + 1/b + 1/c + 1/d)
                    ci_lower = np.exp(np.log(max(odds_ratio, 1e-300)) - 1.96 * se_log_or)
                    ci_upper = np.exp(np.log(max(odds_ratio, 1e-300)) + 1.96 * se_log_or)
                else:
                    ci_lower = np.nan
                    ci_upper = np.nan
                prop_a = a / tissue_totals[ta] if tissue_totals[ta] > 0 else 0
                prop_b = c / tissue_totals[tb] if tissue_totals[tb] > 0 else 0
                results.append({
                    'cell_type': ct, 'tissue_A': ta, 'tissue_B': tb,
                    'n_A': a, 'n_B': c, 'total_A': int(tissue_totals[ta]),
                    'total_B': int(tissue_totals[tb]),
                    'prop_A': prop_a, 'prop_B': prop_b,
                    'OR': odds_ratio, 'CI_lower': ci_lower, 'CI_upper': ci_upper,
                    'p_value': p_value
                })
    
    df = pd.DataFrame(results)
    if len(df) > 0:
        _, fdr, _, _ = multipletests(df['p_value'].values, method='fdr_bh')
        df['FDR'] = fdr
        df['significant'] = df['FDR'] < 0.05
        df = df.sort_values(['cell_type', 'p_value'])
    return df

# ── Main computation ────────────────────────────────────
all_l2_results = []
all_l3_results = []

for lineage in MAJOR_TYPES:
    print(f"\n{'='*60}")
    print(f"Processing: {lineage}")
    
    l2_types = sorted([k for k, v in L2_TO_LINEAGE.items() if v == lineage])
    l3_types = sorted([k for k, v in l3_to_l2_final.items() 
                       if v in L2_TO_LINEAGE and L2_TO_LINEAGE[v] == lineage])
    
    # L2 level
    l2_or = compute_pairwise_or(tissue_f, l2_f, l2_types)
    l2_or['lineage'] = lineage
    l2_or['level'] = 'L2'
    all_l2_results.append(l2_or)
    n_sig = l2_or['significant'].sum() if len(l2_or) > 0 else 0
    print(f"  L2: {len(l2_or)} comparisons, {n_sig} sig")
    
    # L3 level
    l3_or = compute_pairwise_or(tissue_f, l3_f, l3_types)
    l3_or['lineage'] = lineage
    l3_or['level'] = 'L3'
    all_l3_results.append(l3_or)
    n_sig = l3_or['significant'].sum() if len(l3_or) > 0 else 0
    print(f"  L3: {len(l3_or)} comparisons, {n_sig} sig")

# ── Combine ─────────────────────────────────────────────
l2_combined = pd.concat(all_l2_results, ignore_index=True).sort_values(['lineage', 'cell_type', 'FDR'])
l3_combined = pd.concat(all_l3_results, ignore_index=True).sort_values(['lineage', 'cell_type', 'FDR'])

l2_path = os.path.join(OUTPUT_DIR, 'celltype_OR_L2_by_lineage_20260614.csv')
l3_path = os.path.join(OUTPUT_DIR, 'celltype_OR_L3_by_lineage_20260614.csv')
l2_combined.to_csv(l2_path, index=False)
l3_combined.to_csv(l3_path, index=False)

print(f"\n{'='*60}")
print("RESULTS")
print(f"L2: {l2_path} ({len(l2_combined)} rows, {l2_combined['significant'].sum()} sig)")
print(f"L3: {l3_path} ({len(l3_combined)} rows, {l3_combined['significant'].sum()} sig)")

# ── Per-lineage top hits ────────────────────────────────
print(f"\n{'='*60}")
print("TOP HITS PER LINEAGE (FDR<0.05, top 3)")
for lineage in MAJOR_TYPES:
    l2_sub = l2_combined[(l2_combined['lineage'] == lineage) & (l2_combined['significant'])]
    l3_sub = l3_combined[(l3_combined['lineage'] == lineage) & (l3_combined['significant'])]
    print(f"\n--- {lineage} ---")
    print(f"  L2 sig: {len(l2_sub)} | L3 sig: {len(l3_sub)}")
    for _, row in l2_sub.head(3).iterrows():
        d = ">" if row['OR'] > 1 else "<"
        print(f"    L2 {row['cell_type']}: {row['tissue_A']} {d} {row['tissue_B']} | OR={row['OR']:.2f} [{row['CI_lower']:.2f}-{row['CI_upper']:.2f}] | FDR={row['FDR']:.1e}")
    for _, row in l3_sub.head(3).iterrows():
        d = ">" if row['OR'] > 1 else "<"
        print(f"    L3 {row['cell_type']}: {row['tissue_A']} {d} {row['tissue_B']} | OR={row['OR']:.2f} [{row['CI_lower']:.2f}-{row['CI_upper']:.2f}] | FDR={row['FDR']:.1e}")

# ── Significant summary CSV ─────────────────────────────
summary_rows = []
for df, level in [(l2_combined, 'L2'), (l3_combined, 'L3')]:
    sig = df[df['significant']].copy()
    if len(sig) == 0:
        continue
    sig['comparison'] = sig['tissue_A'] + ' vs ' + sig['tissue_B']
    sig['direction'] = np.where(sig['OR'] > 1,
                                sig['tissue_A'] + ' > ' + sig['tissue_B'],
                                sig['tissue_A'] + ' < ' + sig['tissue_B'])
    sig['log2_OR'] = np.log2(sig['OR'].clip(lower=1e-300))
    summary_rows.append(sig)

if summary_rows:
    summary = pd.concat(summary_rows, ignore_index=True).sort_values(['lineage', 'level', 'FDR'])
    summary_path = os.path.join(OUTPUT_DIR, 'celltype_OR_summary_significant_20260614.csv')
    summary.to_csv(summary_path, index=False)
    print(f"\nSignificant summary: {summary_path} ({len(summary)} rows)")

print("\nDone!")
