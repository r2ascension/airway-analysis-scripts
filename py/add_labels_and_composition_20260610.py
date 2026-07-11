#!/usr/bin/env python3
"""
Phase 0 + Method 1: Add `group_5way` labels + Cell Composition analysis (h5py-based).
Avoids anndata version compatibility issues.
"""
import h5py, numpy as np
import json, os
from collections import Counter
import pandas as pd
from scipy.spatial.distance import jensenshannon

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

GROUPS_ORDER = ['Normal_Nasal', 'Normal_Sinus', 'CRS_Nasal', 'CRS_Sinus', 'Nasal_Polyp']


def decode_cat(d):
    """Decode h5py categorical: return (categories_list, codes_array)."""
    cats = [x.decode() if isinstance(x, bytes) else str(x) for x in d['categories'][:]]
    codes = d['codes'][:]
    return cats, codes


def read_obs_basic(f, cols_of_interest):
    """Read specified obs columns from open h5py File, returning dict of (cats, codes)."""
    result = {}
    for col in cols_of_interest:
        if col in f['obs']:
            try:
                cats, codes = decode_cat(f['obs'][col])
                result[col] = (cats, codes)
            except Exception:
                pass
    return result


def compute_js(df_l2):
    groups = sorted(df_l2['group'].unique())
    cell_types = sorted(df_l2['cell_type'].unique())
    prop = np.zeros((len(groups), len(cell_types)))
    for gi, g in enumerate(groups):
        gdf = df_l2[df_l2['group'] == g]
        tot = gdf['n_cells'].sum()
        for ci, ct in enumerate(cell_types):
            prop[gi, ci] = gdf[gdf['cell_type'] == ct]['n_cells'].sum() / max(tot, 1)

    results = []
    for gi, g1 in enumerate(groups):
        for gj, g2 in enumerate(groups):
            if gi < gj:
                js = jensenshannon(prop[gi], prop[gj], base=2.0)
                results.append({'group1': g1, 'group2': g2,
                               'js_distance': 0.0 if np.isnan(js) else js})
    return results


def main():
    all_rows = []
    all_js = []

    for lineage in ['epithelial', 'bcell', 'tnk', 'myeloid', 'endothelial', 'fibroblast', 'smc']:
        print(f"\n{'='*60}")
        print(f"[{lineage}]")

        # ── Healthy h5ad ──
        if lineage in HEALTHY_H5ADS and os.path.exists(HEALTHY_H5ADS[lineage]):
            with h5py.File(HEALTHY_H5ADS[lineage], 'r') as f:
                n = f['obs']['_index'].shape[0]
                obs = read_obs_basic(f, ['tissue', 'cell_type_L2', 'cell_type_L3',
                                         'cell_type_scanvi_pred', 'ann_level_2', 'ann_level_3', 'cell_type'])
                tissue_cats, tissue_codes = obs['tissue']

                # Find L2/L3
                l2_col = None
                for c in ['cell_type_L2', 'ann_level_2', 'cell_type']:
                    if c in obs:
                        l2_col = c; break
                l3_col = None
                for c in ['cell_type_L3', 'ann_level_3', 'cell_type_scanvi_pred']:
                    if c in obs and c != l2_col:
                        l3_col = c; break

                for ti, tissue in enumerate(tissue_cats):
                    if tissue == 'nose':
                        group = 'Normal_Nasal'
                    elif tissue == 'sinus':
                        group = 'Normal_Sinus'
                    else:
                        continue

                    mask = tissue_codes == ti
                    n_grp = int(np.sum(mask))
                    all_rows.append({'lineage': lineage, 'level': 'L1', 'group': group,
                                     'cell_type': lineage, 'n_cells': n_grp, 'source': 'healthy'})

                    if l2_col:
                        l2_cats, l2_codes = obs[l2_col]
                        for li in range(len(l2_cats)):
                            cn = int(np.sum(mask & (l2_codes == li)))
                            if cn > 0:
                                all_rows.append({'lineage': lineage, 'level': 'L2', 'group': group,
                                                 'cell_type': str(l2_cats[li]), 'n_cells': cn, 'source': 'healthy'})

                    if l3_col:
                        l3_cats, l3_codes = obs[l3_col]
                        for li in range(len(l3_cats)):
                            cn = int(np.sum(mask & (l3_codes == li)))
                            if cn > 0:
                                all_rows.append({'lineage': lineage, 'level': 'L3', 'group': group,
                                                 'cell_type': str(l3_cats[li]), 'n_cells': cn, 'source': 'healthy'})

                print(f"  Healthy: {n:,} cells → Normal_Nasal + Normal_Sinus (L2={l2_col}, L3={l3_col})")

        # ── Disease h5ad ──
        if lineage in DISEASE_H5ADS and os.path.exists(DISEASE_H5ADS[lineage]):
            mapping = ALL_MAPPINGS.get(lineage, {})
            with h5py.File(DISEASE_H5ADS[lineage], 'r') as f:
                n = f['obs']['_index'].shape[0]
                sample_cats, sample_codes = decode_cat(f['obs']['sample'])

                # Build group per cell
                group_per_cell = np.full(n, 'Uncertain', dtype=object)
                for si, sname in enumerate(sample_cats):
                    if sname in mapping:
                        group_per_cell[sample_codes == si] = mapping[sname]['group']

                # Print summary
                for g in GROUPS_ORDER + ['Uncertain']:
                    cn = int(np.sum(group_per_cell == g))
                    if cn > 0:
                        print(f"  Disease {g}: {cn:,} cells")

                # L2/L3 columns
                obs = read_obs_basic(f, ['cell_type_L2', 'cell_type_L3', 'cell_type_scanvi_pred',
                                         'ann_level_2', 'ann_level_3', 'cell_type'])
                l2_col = None
                for c in ['cell_type_L2', 'ann_level_2', 'cell_type']:
                    if c in obs:
                        l2_col = c; break
                l3_col = None
                for c in ['cell_type_L3', 'ann_level_3']:
                    if c in obs and c != l2_col:
                        l3_col = c; break

                for group in GROUPS_ORDER:
                    mask = group_per_cell == group
                    n_grp = int(np.sum(mask))
                    if n_grp == 0:
                        continue
                    all_rows.append({'lineage': lineage, 'level': 'L1', 'group': group,
                                     'cell_type': lineage, 'n_cells': n_grp, 'source': 'disease'})

                    if l2_col:
                        l2_cats, l2_codes = obs[l2_col]
                        for li in range(len(l2_cats)):
                            cn = int(np.sum(mask & (l2_codes == li)))
                            if cn > 0:
                                all_rows.append({'lineage': lineage, 'level': 'L2', 'group': group,
                                                 'cell_type': str(l2_cats[li]), 'n_cells': cn, 'source': 'disease'})

                    if l3_col:
                        l3_cats, l3_codes = obs[l3_col]
                        for li in range(len(l3_cats)):
                            cn = int(np.sum(mask & (l3_codes == li)))
                            if cn > 0:
                                all_rows.append({'lineage': lineage, 'level': 'L3', 'group': group,
                                                 'cell_type': str(l3_cats[li]), 'n_cells': cn, 'source': 'disease'})

        # ── JS distances ──
        lin_l2 = pd.DataFrame([r for r in all_rows if r['lineage'] == lineage and r['level'] == 'L2'])
        if lin_l2['group'].nunique() >= 2:
            for js in compute_js(lin_l2):
                js['lineage'] = lineage
                all_js.append(js)

    # ── Save ──
    comp_df = pd.DataFrame(all_rows)
    comp_df.to_csv(os.path.join(OUTDIR, 'cell_composition_L1_L2_L3_5group.tsv'), sep='\t', index=False)
    js_df = pd.DataFrame(all_js)
    js_df.to_csv(os.path.join(OUTDIR, 'js_distances_5group.tsv'), sep='\t', index=False)

    # ── Print summaries ──
    print(f"\n{'='*80}")
    print("L1 COMPOSITION (cells per group)")
    l1 = comp_df[comp_df['level'] == 'L1'].groupby(['lineage', 'group'])['n_cells'].sum().unstack(fill_value=0)
    for g in GROUPS_ORDER:
        if g not in l1.columns:
            l1[g] = 0
    print(l1[GROUPS_ORDER].to_string())

    print(f"\n{'='*80}")
    print("JENSEN-SHANNON DISTANCES (L2)")
    for _, row in js_df.iterrows():
        print(f"  {row['lineage']:12s} | {row['group1']:20s} ↔ {row['group2']:20s}: {row['js_distance']:.4f}")

    # ── Top biased L3 cell types (>80% in one group, >200 cells) ──
    print(f"\n{'='*80}")
    print("HIGHLY BIASED L3 CELL TYPES (>80% in one group, >200 total)")
    l3 = comp_df[comp_df['level'] == 'L3']
    for lin in ['epithelial', 'bcell', 'tnk', 'myeloid']:
        lin_l3 = l3[l3['lineage'] == lin]
        ct_totals = lin_l3.groupby('cell_type')['n_cells'].sum()
        for ct in ct_totals[ct_totals > 200].index:
            ct_df = lin_l3[lin_l3['cell_type'] == ct]
            total = ct_df['n_cells'].sum()
            for _, r in ct_df.iterrows():
                pct = r['n_cells'] / total * 100
                if pct > 80:
                    print(f"  {lin:12s} | {ct:45s} | {r['group']:20s} | {pct:.0f}% ({total:,})")
                    break

    print(f"\n✅ Phase 0 + Method 1 complete. Output: {OUTDIR}")


if __name__ == '__main__':
    main()
