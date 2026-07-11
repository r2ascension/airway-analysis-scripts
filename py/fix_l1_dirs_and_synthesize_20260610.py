#!/usr/bin/env python3
"""Fix L1 directory names and re-synthesize L1+L2+L3 results."""
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

BASE = Path("/home/h2048/data/py/20260610/milo_L1_all_lineages")

LINEAGES = {
    "B_cell": "b_cell",
    "Endothelial": "endothelial",
    "Epithelial": "epithelial",
    "Fibroblast": "fibroblast",
    "Myeloid": "myeloid",
    "SMC_Pericyte": "smc_pericyte",
    "TNK": "tnk",
}

EXISTING_L2L3: dict[str, list[str]] = {
    "B_cell": ["/home/h2048/data/R/0415/bcell_tissue_comparison_v2_6_6_c22drop_l3_20260415/pertpy_milo"],
    "Endothelial": ["/home/h2048/data/R/0414/stromal_endothelial_tissue_comparison_v1_1_1_rm_choir_20260414/pertpy_milo"],
    "Epithelial": [
        "/home/h2048/data/py/20260608/epithelial_milopy_rerun_20260608/pertpy_milo",
        "/home/h2048/data/R/0415/epithelial_tissue_comparison_v1_3_2_20260415_full_rerun/pertpy_milo",
    ],
    "Fibroblast": ["/home/h2048/data/R/0414/stromal_fibroblast_tissue_comparison_v1_1_1_rm_choir_20260414/pertpy_milo"],
    "Myeloid": ["/home/h2048/data/R/0416/myeloid_tissue_comparison_v1_2_3_20260416/pertpy_milo"],
    "SMC_Pericyte": ["/home/h2048/data/R/0414/stromal_smc_tissue_comparison_v1_1_1_neuronlike_20260414/pertpy_milo"],
    "TNK": [
        "/home/h2048/data/py/20260608/tnk_milopy_rerun_20260608/pertpy_milo",
        "/home/h2048/data/R/0414/tnk_tissue_comparison_v2_6_3_20260414_relabel_helper/pertpy_milo",
    ],
}


def main():
    # Step 1: Rename CELL_TYPE_L1 -> L1
    for lin_name, lin_dir in LINEAGES.items():
        d = BASE / lin_dir
        old = d / "CELL_TYPE_L1"
        new = d / "L1"
        if old.exists() and not new.exists():
            shutil.move(str(old), str(new))
            print(f"Renamed: {lin_dir}/CELL_TYPE_L1 -> L1")

    # Step 2: Verify and collect L1 results
    all_frames = []
    print("\n=== L1 Results ===")
    for lin_name, lin_dir in LINEAGES.items():
        d = BASE / lin_dir
        results_file = d / "L1" / "all_milo_results.csv"
        if results_file.exists():
            df = pd.read_csv(results_file)
            df['lineage'] = lin_name
            df['level'] = 'L1'
            all_frames.append(df)
            cs = pd.read_csv(d / "L1" / "contrast_level_summary.csv")
            n_sig = int(cs['n_sig_spatialfdr'].sum())
            ct = df['cell_type'].unique()
            print(f"  {lin_name}: {df.shape[0]} rows, CT={list(ct)}, {n_sig} sig")
        else:
            print(f"  {lin_name}: NO RESULTS at {results_file}")

    # Step 3: Collect L2/L3 results
    print("\n=== L2/L3 Results ===")
    for lin_name, search_dirs in EXISTING_L2L3.items():
        for base_dir_str in search_dirs:
            base_dir = Path(base_dir_str)
            if not base_dir.exists():
                continue
            for level in ['L2', 'L3']:
                level_dir = base_dir / level
                results_file = level_dir / 'all_milo_results.csv'
                if results_file.exists():
                    df = pd.read_csv(results_file)
                    df['lineage'] = lin_name
                    df['level'] = level
                    all_frames.append(df)
                    print(f"  {lin_name} {level}: {df.shape[0]} rows from {results_file}")

    # Step 4: Combine and synthesize
    if not all_frames:
        print("No frames collected!")
        return

    combined = pd.concat(all_frames, ignore_index=True)

    # Global BH correction
    if 'PValue' in combined.columns:
        valid = combined['PValue'].notna()
        combined['PValue_BH_global'] = np.nan
        if valid.any():
            combined.loc[valid, 'PValue_BH_global'] = multipletests(
                combined.loc[valid, 'PValue'], method='fdr_bh'
            )[1]
        combined['significant_bh_global'] = combined['PValue_BH_global'].lt(0.10)

    # Write combined
    syn_dir = BASE / "synthesis"
    syn_dir.mkdir(parents=True, exist_ok=True)
    combined.to_csv(syn_dir / "L1_L2_L3_all_contrasts.tsv", sep='\t', index=False)
    print(f"\nWrote {combined.shape[0]} total rows to L1_L2_L3_all_contrasts.tsv")

    # Summary table
    summary_rows = []
    for (lineage, level), grp in combined.groupby(['lineage', 'level'], sort=False):
        n_celltypes = grp['cell_type'].nunique() if 'cell_type' in grp.columns else 0
        n_contrasts = grp.shape[0]
        n_sig_sfdr = int(grp['significant_spatialfdr'].sum()) if 'significant_spatialfdr' in grp.columns else 0
        n_sig_bh = int(grp['significant_bh_global'].sum()) if 'significant_bh_global' in grp.columns else 0
        tissues = set()
        if 'tissue_case' in grp.columns:
            tissues.update(grp['tissue_case'].dropna().unique())
        if 'tissue_control' in grp.columns:
            tissues.update(grp['tissue_control'].dropna().unique())

        summary_rows.append({
            'lineage': lineage,
            'level': level,
            'n_cell_types': n_celltypes,
            'n_contrasts': n_contrasts,
            'n_sig_spatialfdr': n_sig_sfdr,
            'n_sig_bh_global': n_sig_bh,
            'frac_sig': round(n_sig_sfdr / n_contrasts, 3) if n_contrasts > 0 else 0,
            'tissues': ','.join(sorted(tissues)),
        })

    summary = pd.DataFrame(summary_rows).sort_values(['lineage', 'level'])
    summary.to_csv(syn_dir / "L1_L2_L3_summary.tsv", sep='\t', index=False)

    print("\n=== Full Summary (L1+L2+L3) ===")
    print(summary.to_string(index=False))

    # L1-specific highlights
    print("\n=== L1 Highlights ===")
    l1_summary = summary[summary['level'] == 'L1']
    for _, row in l1_summary.iterrows():
        print(f"  {row['lineage']}: {row['n_contrasts']} contrasts, {row['n_sig_spatialfdr']} sig ({row['frac_sig']:.1%})")


if __name__ == "__main__":
    main()
