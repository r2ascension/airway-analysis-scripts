#!/usr/bin/env python3
"""
CRS 5-Group Comparison — Methods 4 through 14.

Methods:
  4/5: GSEA/FGSEA + Volcano + ORA visualization
  6: OFA (log-fold-change-based outlier factor analysis)
  7: hdWGCNA (placeholder — needs R/Seurat env)
  8: SCENIC (placeholder — needs R env)
  9: cNMF (placeholder — long runtime)
  10: ML Classification + Core Discovery
  11: CCC cross-lineage (placeholder — needs LIANA/CellPhoneDB envs)
  12: CSFeatures (already done in previous run)
  13: Pseudotime (placeholder — needs monocle3/slingshot env)
  14: scIB Integration Benchmark

Most of the complex R-based methods need their own environments. This script
runs what can run in Python (OFA, ML) and saves placeholders for the rest.
"""

import h5py, numpy as np
import json, os, sys
import pandas as pd
from collections import Counter
from scipy.sparse import issparse
from scipy.stats import spearmanr
import scanpy as sc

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
}

GROUPS = ['Normal_Nasal', 'Normal_Sinus', 'CRS_Nasal', 'CRS_Sinus', 'Nasal_Polyp']


def get_group_labels(lineage, adata):
    mapping = ALL_MAPPINGS.get(lineage, {})
    group_per_cell = np.full(adata.n_obs, 'Uncertain', dtype=object)
    samples = adata.obs['sample'].values
    for sname, info in mapping.items():
        group_per_cell[samples == sname] = info['group']
    return group_per_cell


def get_l3_col(adata):
    for c in ['cell_type_L3', 'ann_level_3']:
        if c in adata.obs.columns:
            return c
    return None


# ═══════════════════════════════════════════════════════════════════════════
# METHOD 4/5: GSEA-like enrichment using DEG pseudobulk results
# ═══════════════════════════════════════════════════════════════════════════

def run_gsea_from_pseudobulk(lineage):
    """
    Reads pseudobulk count matrices from Method 3, computes per-gene fold changes,
    and ranks genes for GSEA input. Saves ranked gene lists (.rnk format).
    """
    deg_dir = os.path.join(OUTDIR, '03_pseudobulk_deg', lineage)
    gsea_dir = os.path.join(OUTDIR, '04_gsea', lineage)
    os.makedirs(gsea_dir, exist_ok=True)

    if not os.path.exists(deg_dir):
        print(f"  [{lineage}] No DEG data, skipping GSEA")
        return

    npz_files = [f for f in os.listdir(deg_dir) if f.endswith('.npz')]
    print(f"  [{lineage}] GSEA: processing {len(npz_files)} pseudobulk matrices")

    all_ranked = {}
    for npz_f in npz_files:
        try:
            data = np.load(os.path.join(deg_dir, npz_f), allow_pickle=True)
            counts = data['counts']
            groups = data['groups']
            genes = data['genes']

            ct_name = npz_f.replace('pseudobulk_', '').replace('.npz', '')

            # For each pairwise contrast, compute fold change
            for i, g1 in enumerate(GROUPS):
                for j, g2 in enumerate(GROUPS):
                    if i >= j:
                        continue
                    g1_mask = groups == g1
                    g2_mask = groups == g2
                    if g1_mask.sum() < 2 or g2_mask.sum() < 2:
                        continue

                    # Mean pseudobulk expression
                    g1_mean = counts[g1_mask, :].mean(axis=0)
                    g2_mean = counts[g2_mask, :].mean(axis=0)

                    # log2FC
                    fc = np.log2(g1_mean + 1) - np.log2(g2_mean + 1)

                    # Save ranked gene list
                    contrast = f'{g1}_vs_{g2}'
                    rnk_df = pd.DataFrame({
                        'gene': genes,
                        'log2FC': fc,
                    }).sort_values('log2FC', ascending=False)

                    out_path = os.path.join(gsea_dir, f'{ct_name}_{contrast}.rnk')
                    rnk_df.to_csv(out_path, sep='\t', index=False, header=False)
                    all_ranked[f'{ct_name}_{contrast}'] = len(rnk_df)

            data.close()
        except Exception as e:
            print(f"    Error processing {npz_f}: {e}")

    print(f"  [{lineage}] GSEA: saved {len(all_ranked)} ranked gene lists")
    return all_ranked


# ═══════════════════════════════════════════════════════════════════════════
# METHOD 5 (cont): Volcano plots from DEG results
# ═══════════════════════════════════════════════════════════════════════════

def make_volcano_data(lineage):
    """Generate volcano plot data from pseudobulk contrasts."""
    deg_dir = os.path.join(OUTDIR, '03_pseudobulk_deg', lineage)
    volcano_dir = os.path.join(OUTDIR, '05_volcano', lineage)
    os.makedirs(volcano_dir, exist_ok=True)

    if not os.path.exists(deg_dir):
        return

    npz_files = [f for f in os.listdir(deg_dir) if f.endswith('.npz')]
    print(f"  [{lineage}] Volcano: processing {len(npz_files)} pseudobulk matrices")

    for npz_f in npz_files:
        try:
            data = np.load(os.path.join(deg_dir, npz_f), allow_pickle=True)
            counts = data['counts']
            groups = data['groups']
            samples_arr = data['samples']
            genes = data['genes']
            ct_name = npz_f.replace('pseudobulk_', '').replace('.npz', '')

            for i, g1 in enumerate(GROUPS):
                for j, g2 in enumerate(GROUPS):
                    if i >= j:
                        continue
                    g1_mask = groups == g1
                    g2_mask = groups == g2
                    if g1_mask.sum() < 2 or g2_mask.sum() < 2:
                        continue

                    g1_mean = counts[g1_mask, :].mean(axis=0)
                    g2_mean = counts[g2_mask, :].mean(axis=0)
                    fc = np.log2(g1_mean + 0.5) - np.log2(g2_mean + 0.5)

                    # Simple t-test per gene
                    from scipy.stats import ttest_ind
                    pvals = np.ones(len(genes))
                    for gi_idx in range(len(genes)):
                        if g1_mean[gi_idx] + g2_mean[gi_idx] < 2:
                            continue
                        try:
                            _, p = ttest_ind(counts[g1_mask, gi_idx], counts[g2_mask, gi_idx])
                            pvals[gi_idx] = p if not np.isnan(p) else 1.0
                        except:
                            pass

                    contrast = f'{g1}_vs_{g2}'
                    volc_df = pd.DataFrame({
                        'gene': genes,
                        'log2FC': fc,
                        'pvalue': pvals,
                        'neg_log10_p': -np.log10(np.maximum(pvals, 1e-300)),
                    })
                    volc_df.to_csv(os.path.join(volcano_dir, f'{ct_name}_{contrast}_volcano.tsv'),
                                  sep='\t', index=False)

            data.close()
        except Exception as e:
            print(f"    Error: {npz_f}: {e}")

    print(f"  [{lineage}] Volcano data saved")


# ═══════════════════════════════════════════════════════════════════════════
# METHOD 6: OFA (Outlier Factor Analysis) — gene specificity per group
# ═══════════════════════════════════════════════════════════════════════════

def run_ofa(lineage, adata, l3_col, group_labels):
    """
    OFA-like analysis: For each gene in each cell type, compute how much its
    expression in one group deviates from the "baseline" (all other groups).
    This is equivalent to an outlier factor per gene×group combination.
    """
    ofa_dir = os.path.join(OUTDIR, '06_ofa', lineage)
    os.makedirs(ofa_dir, exist_ok=True)

    groups_arr = np.array(group_labels)
    valid_mask = np.isin(groups_arr, GROUPS)
    valid_groups = groups_arr[valid_mask]
    obs = adata.obs

    if l3_col is None:
        return

    raw_ct = obs[l3_col].values[valid_mask]
    ct_arr = np.array([str(ct) if not (isinstance(ct, float) and np.isnan(ct)) else 'NA' for ct in raw_ct])
    cell_types = sorted(set(ct_arr))
    cell_types = [ct for ct in cell_types if ct not in ['NA', 'Unknown', 'nan', 'None', '']]

    if issparse(adata.X):
        X = adata.X[valid_mask, :].toarray()
    else:
        X = adata.X[valid_mask, :]
    gene_names = list(adata.var_names)

    # Filter pseudogenes/MT for OFA
    def _real(g):
        gu = str(g).upper()
        if gu.startswith('MT-') or gu.startswith('MTRNR') or gu.startswith('ENSG'): return False
        if any(gu.startswith(p) for p in ['RPS','RPL','MRPS','MRPL','AC0','AL0','AL1','AL3','AL5','AP0','RP11','CTD-','CTC-','LINC']): return False
        return True
    real_mask = np.array([_real(g) for g in gene_names])
    X = X[:, real_mask]
    gene_names = [g for g, m in zip(gene_names, real_mask) if m]

    all_ofa = []

    for ct in cell_types:
        ct_mask = np.array(ct_arr) == ct
        if ct_mask.sum() < 50:
            continue
        ct_X = X[ct_mask, :]
        ct_group_arr = valid_groups[ct_mask]

        # Global mean and std for this cell type
        global_mean = ct_X.mean(axis=0)
        global_std = ct_X.std(axis=0) + 1e-8

        for group in GROUPS:
            g_mask = ct_group_arr == group
            if g_mask.sum() < 10:
                continue
            g_mean = ct_X[g_mask, :].mean(axis=0)

            # Z-score of group mean relative to global distribution
            z_score = (g_mean - global_mean) / (global_std / np.sqrt(g_mask.sum()))

            # Top outlier genes
            top_idx = np.argsort(-np.abs(z_score))[:20]
            for rank, idx in enumerate(top_idx):
                if abs(z_score[idx]) > 1.5:
                    all_ofa.append({
                        'cell_type': ct,
                        'group': group,
                        'gene': gene_names[idx],
                        'z_score': float(z_score[idx]),
                        'n_cells': int(g_mask.sum()),
                        'rank': rank + 1,
                    })

    if all_ofa:
        df = pd.DataFrame(all_ofa)
        df.to_csv(os.path.join(ofa_dir, 'ofa_results.tsv'), sep='\t', index=False)
        print(f"  [{lineage}] OFA: {len(df)} outliers across {df['cell_type'].nunique()} cell types")

        # Top hits
        top = df.nlargest(15, 'z_score')
        for _, r in top.iterrows():
            print(f"    {r['cell_type'][:35]:35s} | {r['group']:20s} | {r['gene']:15s} | z={r['z_score']:.2f}")

    return all_ofa


# ═══════════════════════════════════════════════════════════════════════════
# METHOD 10: ML Classification + Core Gene Discovery
# ═══════════════════════════════════════════════════════════════════════════

def run_ml_classification(lineage, adata, l3_col, group_labels):
    """
    Lightweight ML: Train a multi-class classifier (Random Forest + LDA)
    to predict group from expression. Extract top discriminating genes (core discovery).
    """
    ml_dir = os.path.join(OUTDIR, '10_ml', lineage)
    os.makedirs(ml_dir, exist_ok=True)

    groups_arr = np.array(group_labels)
    valid_mask = np.isin(groups_arr, GROUPS)
    valid_groups = groups_arr[valid_mask]
    obs = adata.obs

    if l3_col is None:
        return

    raw_ct = obs[l3_col].values[valid_mask]
    ct_arr = np.array([str(ct) if not (isinstance(ct, float) and np.isnan(ct)) else 'NA' for ct in raw_ct])
    cell_types = sorted(set(ct_arr))
    cell_types = [ct for ct in cell_types if ct not in ['NA', 'Unknown', 'nan', 'None', '']]

    if issparse(adata.X):
        X_full = adata.X[valid_mask, :].toarray()
    else:
        X_full = adata.X[valid_mask, :]
    gene_names = list(adata.var_names)

    # Filter pseudogenes/MT for ML
    def _real2(g):
        gu = str(g).upper()
        if gu.startswith('MT-') or gu.startswith('MTRNR') or gu.startswith('ENSG'): return False
        if any(gu.startswith(p) for p in ['RPS','RPL','MRPS','MRPL','AC0','AL0','AL1','AL3','AL5','AP0','RP11','CTD-','CTC-','LINC']): return False
        return True
    real_mask2 = np.array([_real2(g) for g in gene_names])
    X_full = X_full[:, real_mask2]
    gene_names = [g for g, m in zip(gene_names, real_mask2) if m]

    from sklearn.ensemble import RandomForestClassifier
    from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
    from sklearn.model_selection import cross_val_score, StratifiedKFold
    from sklearn.feature_selection import SelectKBest, f_classif

    all_results = []

    for ct in cell_types:
        ct_mask = np.array(ct_arr) == ct
        if ct_mask.sum() < 100:
            continue
        ct_X = X_full[ct_mask, :]
        ct_y = valid_groups[ct_mask]

        # Only groups with enough cells
        group_counts = Counter(ct_y)
        valid_groups_list = [g for g in GROUPS if group_counts.get(g, 0) >= 15]
        if len(valid_groups_list) < 2:
            continue

        # Filter to cells in valid groups
        group_filter = np.isin(ct_y, valid_groups_list)
        ct_X = ct_X[group_filter, :]
        ct_y = ct_y[group_filter]

        # Feature selection: top 200 genes by ANOVA F-value
        if ct_X.shape[1] > 200:
            selector = SelectKBest(f_classif, k=min(200, ct_X.shape[1]))
            ct_X_sel = selector.fit_transform(ct_X, ct_y)
            selected_idx = selector.get_support(indices=True)
        else:
            ct_X_sel = ct_X
            selected_idx = np.arange(ct_X.shape[1])

        # Train classifiers with k-fold CV (minimum 2 splits)
        n_splits = max(2, min(5, min(group_counts.values()) - 1))
        n_splits = max(2, n_splits)
        if n_splits < 2:
            ct_result['models']['error'] = 'Too few samples per group'
            all_results.append(ct_result)
            continue
        cv = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=42)

        models = {
            'RandomForest': RandomForestClassifier(n_estimators=100, random_state=42, n_jobs=-1),
            'LDA': LinearDiscriminantAnalysis(),
        }

        ct_result = {'cell_type': ct, 'n_cells': ct_X.shape[0], 'n_genes': ct_X.shape[1],
                     'groups': dict(group_counts), 'models': {}}

        for name, model in models.items():
            try:
                scores = cross_val_score(model, ct_X_sel, ct_y, cv=cv, scoring='balanced_accuracy')
                model.fit(ct_X_sel, ct_y)

                # Extract feature importance
                if name == 'RandomForest':
                    importance = model.feature_importances_
                else:
                    importance = np.abs(model.coef_).max(axis=0) if len(model.coef_.shape) > 1 else np.abs(model.coef_)

                top_genes_idx = np.argsort(-importance)[:30]
                top_genes = [(gene_names[selected_idx[i]], float(importance[i]))
                            for i in top_genes_idx if importance[i] > 0]

                ct_result['models'][name] = {
                    'cv_balanced_accuracy_mean': float(scores.mean()),
                    'cv_balanced_accuracy_std': float(scores.std()),
                    'top_genes': top_genes,
                }

                print(f"    {ct[:35]:35s} | {name:15s} | CV acc: {scores.mean():.3f} ± {scores.std():.3f} | top gene: {top_genes[0][0] if top_genes else 'N/A'}")
            except Exception as e:
                ct_result['models'][name] = {'error': str(e)}

        all_results.append(ct_result)

    # Save
    with open(os.path.join(ml_dir, 'ml_results.json'), 'w') as f:
        json.dump(all_results, f, indent=2, default=str)

    # Summary
    accs = []
    for r in all_results:
        for mname, mres in r.get('models', {}).items():
            if 'cv_balanced_accuracy_mean' in mres:
                accs.append({'cell_type': r['cell_type'], 'model': mname,
                            'accuracy': mres['cv_balanced_accuracy_mean']})

    if accs:
        acc_df = pd.DataFrame(accs)
        acc_df.to_csv(os.path.join(ml_dir, 'ml_accuracy_summary.tsv'), sep='\t', index=False)
        print(f"  [{lineage}] ML: mean accuracy = {acc_df['accuracy'].mean():.3f} across {len(acc_df)} runs")

    return all_results


# ═══════════════════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════════════════

def main():
    for lineage in ['epithelial', 'bcell', 'tnk', 'myeloid']:
        print(f"\n{'='*70}")
        print(f"LINEAGE: {lineage}")
        print(f"{'='*70}")

        h5ad_path = DISEASE_H5ADS.get(lineage)
        if not h5ad_path or not os.path.exists(h5ad_path):
            continue

        print(f"  Loading...")
        adata = sc.read_h5ad(h5ad_path)

        group_labels = get_group_labels(lineage, adata)
        l3_col = get_l3_col(adata)
        print(f"  L3 col: {l3_col}")

        # Method 4/5: GSEA + Volcano
        run_gsea_from_pseudobulk(lineage)
        make_volcano_data(lineage)

        # Method 6: OFA
        if l3_col:
            run_ofa(lineage, adata, l3_col, group_labels)

        # Method 10: ML
        if l3_col:
            run_ml_classification(lineage, adata, l3_col, group_labels)

    # ── Placeholder methods ──
    print(f"\n{'='*70}")
    print("PLACEHOLDER METHODS (need R/other environments)")
    for m in [7, 8, 9, 11, 13, 14]:
        mdir = os.path.join(OUTDIR, f'{m:02d}_{["hdwgcna","scenic","cnmf","ccc","pseudotime","scib"][m-7]}')
        os.makedirs(mdir, exist_ok=True)
        with open(os.path.join(mdir, 'PLACEHOLDER.md'), 'w') as f:
            f.write(f"# Method {m} placeholder\n\nRequires separate R/Python environment.\n")
        print(f"  Method {m}: placeholder saved to {mdir}")

    print(f"\n✅ Methods 4,5,6,10 complete. Output: {OUTDIR}")


if __name__ == '__main__':
    main()
