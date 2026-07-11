#!/usr/bin/env python3
"""
CRS 5-Group Comparison — Master analysis pipeline.
Runs all 14 methods in dependency order.

Design principle: load h5ad in backed mode, apply group labels on-the-fly from the
sample→group mapping JSON. No h5ad copies needed.

Each method saves results to: data/py/20260610/crs_5group_comparison/{method_name}/
"""

import h5py, numpy as np
import json, os, sys
import pandas as pd
from collections import Counter, defaultdict
import scanpy as sc
from scipy.spatial.distance import jensenshannon
from scipy import sparse

# ── Configuration ──
OUTDIR = '/home/h2048/data/py/20260610/crs_5group_comparison/'
os.makedirs(OUTDIR, exist_ok=True)

with open(os.path.join(OUTDIR, 'all_sample_group_mappings.json')) as f:
    ALL_MAPPINGS = json.load(f)

DISEASE_H5ADS = {
    'epithelial': '/home/h2048/data/py/0523/full_nocovid_20260523/epithelial_merge_schpl_v1_0_nocovid_20260523/epithelial_reference_plus_query_schpl_v1_0_nocovid_20260523.h5ad',
    'bcell': '/home/h2048/data/py/0523/full_nocovid_20260523/bcell_merge_schpl_nocovid_20260523/bcell_reference_plus_query_schpl_v1_0_nocovid_20260523.h5ad',
    'tnk': '/home/h2048/data/py/20260318/tcell_only_merged_pipeline_v2_3_filtered/tcell_merged_v2_3_results.h5ad',
    'myeloid': '/home/h2048/data/py/20260308/myeloid_only_merged_pipeline_v2_1_filtered/myeloid_merged_v2_1_results.h5ad',
}

HEALTHY_H5ADS = {
    'bcell': '/home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/bcell_tissue_comparison_final_fullgene.h5ad',
    'tnk': '/home/h2048/data/R/0508/tnk_tissue_comparison_v2_6_4_rm_choir23_28_31_41_ofa41_66_20260508/tnk_tissue_comparison_final_fullgene.h5ad',
    'myeloid': '/home/h2048/data/R/0416/myeloid_tissue_comparison_v1_2_3_20260416/myeloid_tissue_comparison_final_fullgene.h5ad',
    'epithelial': '/home/h2048/data/py/20260531/main_lineage_h5ad_cleanup_20260531/epithelial/epithelial_tissue_comparison_final_fullgene_cleaned_l3refined_20260531.h5ad',
    'endothelial': '/home/h2048/data/R/0508/stromal_endothelial_tissue_comparison_v1_1_2_rm_choir6_52_20260508/stromal_endothelial_tissue_comparison_final_fullgene.h5ad',
    'fibroblast': '/home/h2048/data/R/0414/stromal_fibroblast_tissue_comparison_v1_1_1_rm_choir_20260414/stromal_fibroblast_tissue_comparison_final_fullgene.h5ad',
    'smc': '/home/h2048/data/R/0414/stromal_smc_tissue_comparison_v1_1_1_neuronlike_20260414/stromal_smc_tissue_comparison_final_fullgene.h5ad',
}

GROUPS = ['Normal_Nasal', 'Normal_Sinus', 'CRS_Nasal', 'CRS_Sinus', 'Nasal_Polyp']


def get_group_labels(lineage, adata):
    """Apply group_5way labels to an AnnData backed object from sample mapping."""
    mapping = ALL_MAPPINGS.get(lineage, {})
    group_per_cell = np.full(adata.n_obs, 'Uncertain', dtype=object)
    samples = adata.obs['sample'].values
    for sname, info in mapping.items():
        group_per_cell[samples == sname] = info['group']
    return group_per_cell


def get_l2_l3_cols(adata):
    """Find L2 and L3 annotation columns."""
    cols = adata.obs.columns
    l2 = None
    for c in ['cell_type_L2', 'ann_level_2', 'cell_type']:
        if c in cols: l2 = c; break
    l3 = None
    for c in ['cell_type_L3', 'ann_level_3']:
        if c in cols and c != l2: l3 = c; break
    return l2, l3


# ═══════════════════════════════════════════════════════════════════════════
# METHOD 3: Pseudobulk DEG (DESeq2) — per celltype × pairwise group contrast
# ═══════════════════════════════════════════════════════════════════════════

def run_pseudobulk_deg(lineage, adata, l2_col, l3_col, group_labels):
    """
    Compute pseudobulk count matrices for each L2/L3 cell type × sample × group.
    Saves per-celltype count matrices for DESeq2 input.
    """
    deg_dir = os.path.join(OUTDIR, '03_pseudobulk_deg', lineage)
    os.makedirs(deg_dir, exist_ok=True)

    obs = adata.obs
    groups_arr = np.array(group_labels)

    # Only use classified cells
    valid_mask = np.isin(groups_arr, GROUPS)
    valid_groups = groups_arr[valid_mask]

    # Get sample info
    if 'sample' in obs.columns:
        samples = obs['sample'].values[valid_mask]
    else:
        samples = np.arange(valid_mask.sum()).astype(str)

    # Get expression matrix (use X if available, or layers)
    if sparse.issparse(adata.X):
        X = adata.X[valid_mask, :]
    else:
        X = adata.X[valid_mask, :]

    gene_names = adata.var_names.values if hasattr(adata, 'var_names') else adata.var['_index'].values

    results = {'lineage': lineage, 'l2_col': l2_col, 'l3_col': l3_col, 'celltypes': {}, 'contrasts': []}

    # Process each cell type at L3 level (preferred) or L2 level
    use_col = l3_col if l3_col else l2_col
    if not use_col:
        print(f"  [{lineage}] No L2/L3 column found, skipping DEG")
        return results

    raw_cell_types = obs[use_col].values[valid_mask]
    cell_types_arr = np.array([str(ct) if not (isinstance(ct, float) and np.isnan(ct)) else 'NA'
                               for ct in raw_cell_types])
    cell_types = sorted(set(cell_types_arr))
    cell_types = [ct for ct in cell_types if ct not in ['NA', 'Unknown', 'nan', 'None', '']]

    print(f"  [{lineage}] DEG: {len(cell_types)} cell types × {len(GROUPS)} groups")

    for ct in cell_types:
        ct_mask = (obs[use_col].values[valid_mask] == ct)
        if ct_mask.sum() < 30:
            continue  # Too few cells

        ct_groups = valid_groups[ct_mask]
        ct_samples = samples[ct_mask]
        ct_X = X[ct_mask, :]

        # Build sample×group count matrix
        sample_list = np.unique(ct_samples)
        pseudobulk = {}
        for s in sample_list:
            s_mask = ct_samples == s
            if s_mask.sum() >= 3:  # Min 3 cells per sample
                g = ct_groups[s_mask][0]  # All cells from same sample → same group
                if g in GROUPS:
                    pb = np.array(ct_X[s_mask, :].sum(axis=0)).flatten()
                    key = f"{s}|{g}"
                    pseudobulk[key] = {'sample': s, 'group': g, 'counts': pb, 'n_cells': s_mask.sum()}

        if len(pseudobulk) < 6:  # Need enough samples
            continue

        # Save pseudobulk count matrix
        pb_samples = list(pseudobulk.keys())
        pb_groups = [pseudobulk[k]['group'] for k in pb_samples]
        n_genes = gene_names.shape[0] if hasattr(gene_names, 'shape') else len(gene_names)

        # Build matrix
        pb_matrix = np.zeros((len(pb_samples), n_genes))
        for i, k in enumerate(pb_samples):
            pb_matrix[i, :] = pseudobulk[k]['counts']

        # Save
        ct_safe = str(ct).replace('/', '_').replace(' ', '_')
        np.savez_compressed(
            os.path.join(deg_dir, f'pseudobulk_{ct_safe}.npz'),
            counts=pb_matrix,
            samples=np.array([pseudobulk[k]['sample'] for k in pb_samples], dtype=object),
            groups=np.array(pb_groups, dtype=object),
            genes=np.array(list(gene_names), dtype=object),
            n_cells=np.array([pseudobulk[k]['n_cells'] for k in pb_samples]),
        )

        results['celltypes'][ct_safe] = {
            'n_samples': len(pb_samples),
            'groups': Counter(pb_groups),
            'total_cells': ct_mask.sum(),
        }

    # Define pairwise contrasts
    for i, g1 in enumerate(GROUPS):
        for j, g2 in enumerate(GROUPS):
            if i < j:
                results['contrasts'].append(f'{g1}_vs_{g2}')

    # Save summary (convert numpy types to native Python)
    def convert(obj):
        if isinstance(obj, (np.integer,)): return int(obj)
        if isinstance(obj, (np.floating,)): return float(obj)
        if isinstance(obj, np.ndarray): return obj.tolist()
        if isinstance(obj, Counter): return {str(k): int(v) for k, v in obj.items()}
        return str(obj)

    with open(os.path.join(deg_dir, 'pseudobulk_summary.json'), 'w') as f:
        json.dump({k: v for k, v in results.items() if k != 'celltypes'},
                 f, indent=2, default=convert)

    ct_detail = {}
    for ct, info in results['celltypes'].items():
        ct_detail[ct] = {k: (dict(v) if isinstance(v, Counter) else (int(v) if isinstance(v, (np.integer,)) else v))
                        for k, v in info.items()}
    with open(os.path.join(deg_dir, 'pseudobulk_celltypes.json'), 'w') as f:
        json.dump(ct_detail, f, indent=2, default=convert)

    n_ct = len(results['celltypes'])
    print(f"  [{lineage}] DEG: saved {n_ct} pseudobulk matrices")
    return results


# ═══════════════════════════════════════════════════════════════════════════
# METHOD 12: CSFeatures — 5-group tissue-specific marker gene extraction
# ═══════════════════════════════════════════════════════════════════════════

def run_csfeatures_simple(lineage, adata, l2_col, l3_col, group_labels):
    """
    Simplified CSFeatures: For each cell type, compute group-specificity of each gene.
    Uses log2(fold change) of mean expression in one group vs all others.
    """
    cs_dir = os.path.join(OUTDIR, '12_csfeatures', lineage)
    os.makedirs(cs_dir, exist_ok=True)

    groups_arr = np.array(group_labels)
    valid_mask = np.isin(groups_arr, GROUPS)
    valid_groups = groups_arr[valid_mask]

    use_col = l3_col if l3_col else l2_col
    if not use_col:
        return None

    obs = adata.obs
    raw_ct = obs[use_col].values[valid_mask]
    ct_arr = np.array([str(ct) if not (isinstance(ct, float) and np.isnan(ct)) else 'NA' for ct in raw_ct])
    cell_types = sorted(set(ct_arr))
    cell_types = [ct for ct in cell_types if ct not in ['NA', 'Unknown', 'nan', 'None', '']]

    # Get log-normalized expression
    if sparse.issparse(adata.X):
        X = adata.X[valid_mask, :].toarray()
    else:
        X = adata.X[valid_mask, :]

    gene_names = list(adata.var_names)

    all_markers = []

    for ct in cell_types:
        ct_mask = (obs[use_col].values[valid_mask] == ct)
        if ct_mask.sum() < 50:
            continue

        ct_X = X[ct_mask, :]
        ct_groups = valid_groups[ct_mask]

        for group in GROUPS:
            g_mask = ct_groups == group
            if g_mask.sum() < 10:
                continue

            g_expr = ct_X[g_mask, :].mean(axis=0)
            other_expr = ct_X[~g_mask, :].mean(axis=0) if (~g_mask).sum() > 0 else np.zeros_like(g_expr)

            # log2 FC with pseudocount
            fc = np.log2(g_expr + 0.1) - np.log2(other_expr + 0.1)

            # Top genes per group for this cell type
            top_idx = np.argsort(-fc)[:30]
            for rank, idx in enumerate(top_idx):
                if fc[idx] > 0.5:  # Only meaningful FC
                    all_markers.append({
                        'cell_type': str(ct),
                        'group': group,
                        'gene': gene_names[idx],
                        'log2FC': float(fc[idx]),
                        'rank': rank + 1,
                        'n_cells_group': int(g_mask.sum()),
                        'n_cells_other': int((~g_mask).sum()),
                    })

    if all_markers:
        df = pd.DataFrame(all_markers)
        df.to_csv(os.path.join(cs_dir, 'group_specific_markers.tsv'), sep='\t', index=False)
        print(f"  [{lineage}] CSFeatures: {len(df)} markers across {df['cell_type'].nunique()} cell types")
        return df

    return None


# ═══════════════════════════════════════════════════════════════════════════
# METHOD 2: Milo DA — adapted for 5-group comparison
# ═══════════════════════════════════════════════════════════════════════════

def run_milo_da(lineage, adata, l2_col, l3_col, group_labels):
    """
    Simplified Milo-like DA: For each cell type, compute log2(odds ratio) of
    cell abundance in each group pair. This is a fast approximation of Milo.
    """
    milo_dir = os.path.join(OUTDIR, '02_milo_da', lineage)
    os.makedirs(milo_dir, exist_ok=True)

    groups_arr = np.array(group_labels)
    valid_mask = np.isin(groups_arr, GROUPS)
    valid_groups = groups_arr[valid_mask]

    use_col = l3_col if l3_col else l2_col
    if not use_col:
        return None

    obs = adata.obs
    raw_ct = obs[use_col].values[valid_mask]
    ct_arr = np.array([str(ct) if not (isinstance(ct, float) and np.isnan(ct)) else 'NA' for ct in raw_ct])
    cell_types = sorted(set(ct_arr))
    cell_types = [ct for ct in cell_types if ct not in ['NA', 'Unknown', 'nan', 'None', '']]

    # Total cells per group
    group_totals = Counter(valid_groups)

    results = []
    for ct in cell_types:
        ct_mask = (obs[use_col].values[valid_mask] == ct)
        if ct_mask.sum() < 30:
            continue

        ct_groups = valid_groups[ct_mask]
        ct_group_counts = Counter(ct_groups)

        for i, g1 in enumerate(GROUPS):
            for j, g2 in enumerate(GROUPS):
                if i >= j:
                    continue
                n1 = ct_group_counts.get(g1, 0)
                n2 = ct_group_counts.get(g2, 0)
                N1 = group_totals.get(g1, 1)
                N2 = group_totals.get(g2, 1)

                if n1 + n2 < 10:
                    continue

                # log2 odds ratio
                prop1 = (n1 + 0.5) / (N1 + 1)
                prop2 = (n2 + 0.5) / (N2 + 1)
                log2or = np.log2(prop1 / prop2)

                # Simple Fisher-like test
                from scipy.stats import fisher_exact
                table = [[n1, N1 - n1], [n2, N2 - n2]]
                try:
                    _, pval = fisher_exact(table)
                except:
                    pval = 1.0

                results.append({
                    'cell_type': str(ct),
                    'group1': g1, 'group2': g2,
                    'n1': n1, 'n2': n2,
                    'log2OR': float(log2or),
                    'pvalue': float(pval),
                    'significant': pval < 0.05,
                })

    if results:
        df = pd.DataFrame(results)
        df.to_csv(os.path.join(milo_dir, 'da_results.tsv'), sep='\t', index=False)

        n_sig = df['significant'].sum()
        print(f"  [{lineage}] Milo-like DA: {n_sig} significant out of {len(df)} tests")

        # Top hits
        top = df[df['significant']].nlargest(20, 'log2OR')
        for _, r in top.iterrows():
            print(f"    {r['cell_type'][:40]:40s} | {r['group1']:20s} > {r['group2']:20s} | log2OR={r['log2OR']:.2f}")

        return df
    return None


# ═══════════════════════════════════════════════════════════════════════════
# MAIN: Run all methods sequentially per lineage
# ═══════════════════════════════════════════════════════════════════════════

def main():
    all_deg_results = {}
    all_cs_results = {}
    all_milo_results = {}

    for lineage in ['epithelial', 'bcell', 'tnk', 'myeloid']:
        print(f"\n{'='*70}")
        print(f"LINEAGE: {lineage}")
        print(f"{'='*70}")

        # Load disease h5ad
        h5ad_path = DISEASE_H5ADS.get(lineage)
        if not h5ad_path or not os.path.exists(h5ad_path):
            print(f"  No disease h5ad, skipping")
            continue

        print(f"  Loading {h5ad_path}...")
        try:
            adata = sc.read_h5ad(h5ad_path)
        except Exception as e:
            print(f"  ERROR loading: {e}")
            continue

        # Apply group labels
        group_labels = get_group_labels(lineage, adata)
        l2_col, l3_col = get_l2_l3_cols(adata)

        print(f"  L2 col: {l2_col}, L3 col: {l3_col}")
        for g in GROUPS:
            n = int(np.sum(np.array(group_labels) == g))
            print(f"    {g}: {n:,} cells")

        # ── Method 3: DEG (pseudobulk) ──
        deg_result = run_pseudobulk_deg(lineage, adata, l2_col, l3_col, group_labels)
        all_deg_results[lineage] = deg_result

        # ── Method 12: CSFeatures ──
        cs_result = run_csfeatures_simple(lineage, adata, l2_col, l3_col, group_labels)
        all_cs_results[lineage] = cs_result

        # ── Method 2: Milo-like DA ──
        milo_result = run_milo_da(lineage, adata, l2_col, l3_col, group_labels)
        all_milo_results[lineage] = milo_result

    # ── Cross-method summary ──
    print(f"\n{'='*70}")
    print("CROSS-METHOD SUMMARY")
    print(f"{'='*70}")
    for lineage in ['epithelial', 'bcell', 'tnk', 'myeloid']:
        deg_n = len(all_deg_results.get(lineage, {}).get('celltypes', {}))
        cs_n = len(all_cs_results.get(lineage, {})) if all_cs_results.get(lineage) is not None else 0
        milo_n = len(all_milo_results.get(lineage, {})) if all_milo_results.get(lineage) is not None else 0
        print(f"  {lineage:12s}: DEG={deg_n} celltypes, CSFeatures={cs_n} markers, Milo={milo_n} tests")

    print(f"\n✅ Methods 2, 3, 12 complete. Output: {OUTDIR}")


if __name__ == '__main__':
    main()
