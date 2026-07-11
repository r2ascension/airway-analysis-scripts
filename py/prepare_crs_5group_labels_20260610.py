#!/usr/bin/env python3
"""
Phase 0: Build sample→5-group mapping and add `group_5way` labels to disease h5ads.

5 groups:
  Normal_Nasal  — healthy nasal cavity (tissue=nose, healthy)
  Normal_Sinus  — healthy sinus (tissue=sinus, healthy)
  CRS_Nasal     — CRS patient nasal cavity (tissue=nose, CRS)
  CRS_Sinus     — CRS patient sinus (tissue=sinus/adjacent, CRS)
  Nasal_Polyp   — nasal polyp tissue (polyp samples)
  Uncertain     — cannot classify reliably → excluded from comparisons

Strategy:
  - Use condition column where reliable
  - Supplement with sample naming patterns
  - For cross-referencing: healthy h5ad cells are ALL Normal_Nasal or Normal_Sinus
"""

import h5py, numpy as np
import json, os, re
from collections import Counter, defaultdict

# ── Paths ──────────────────────────────────────────────────────────────────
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

OUTDIR = '/home/h2048/data/py/20260610/crs_5group_comparison/'
os.makedirs(OUTDIR, exist_ok=True)

# ── Sample Classification Rules ───────────────────────────────────────────
def classify_sample(sample_name, condition, tissue, donor_id=None):
    """
    Classify a sample into one of 5 groups (or Uncertain).
    Returns: group_name (str), confidence (str: 'high'|'medium'|'low')
    """
    s = str(sample_name)
    c = str(condition)
    t = str(tissue)

    # ── Rule 1: Explicit condition labels ──
    if c == 'nasal polyp':
        return 'Nasal_Polyp', 'high'
    if c == 'nasal lavage':
        # Nasal lavage samples — likely CRS but could be control lavage
        if t == 'nose':
            return 'CRS_Nasal', 'medium'

    # ── Rule 2: CRS study samples (Ordovas-Montanes et al.) ──
    # D3XX_Biop_Nas = CRS nasal biopsy, D3XX_Brus_Nas = CRS nasal brushing
    if re.match(r'D\d{3}_Biop_Nas', s) or re.match(r'D\d{3}_Brus_Nas', s):
        return 'CRS_Nasal', 'high'
    # D3XX_Biop_Int = inferior turbinate biopsy (sinus-adjacent in CRS)
    if re.match(r'D\d{3}_Biop_Int', s):
        return 'CRS_Sinus', 'medium'  # Int = inferior turbinate, sinus-adjacent
    # D3XX_Biop_Pro = procedure biopsy (likely polyp in CRS)
    if re.match(r'D\d{3}_Biop_Pro', s):
        return 'CRS_Sinus', 'low'  # Uncertain—could be polyp or sinus

    # ── Rule 3: Nasal polyp samples ──
    # NPxx-NB = Nasal Polyp Nasal Brush
    if re.match(r'NP\d+[-_]NB', s):
        return 'Nasal_Polyp', 'high'
    # Polyp*TOT = polyp total tissue
    if 'Polyp' in s and 'TOT' in s:
        return 'Nasal_Polyp', 'high'
    # Polyp*AEPI/*BEPI/*CEPI = polyp epithelial cells
    if re.match(r'Polyp\d+[A-C]EPI', s):
        return 'Nasal_Polyp', 'high'

    # ── Rule 4: Healthy control samples ──
    if re.match(r'Control[_ ]?\d+', s):
        if t == 'nose':
            return 'Normal_Nasal', 'high'
        elif t == 'sinus':
            return 'Normal_Sinus', 'high'
        elif t == 'respiratory airway':
            return 'Normal_Sinus', 'medium'  # Control samples in airway = likely sinus region
        else:
            return 'Normal_Nasal', 'low'

    # ANxx-NB = likely healthy nasal brush
    if re.match(r'AN\d+[-_]NB', s):
        return 'Normal_Nasal', 'high'

    # ── Rule 5: Healthy tissue from healthy h5ad context ──
    if c == 'Healthy':
        if t == 'nose':
            return 'Normal_Nasal', 'high'
        elif t == 'sinus':
            return 'Normal_Sinus', 'high'
        elif t == 'respiratory airway':
            return 'Normal_Sinus', 'low'  # airway = transitional zone
        elif t == 'lung parenchyma':
            return 'Normal_Sinus', 'low'  # distal lung, not in our comparison scope

    # ── Rule 6: GEO/Public dataset samples — check donor_id prefix ──
    if s.startswith('GSM'):
        # GEO samples — need donor context; many are healthy
        if donor_id and str(donor_id).startswith('AN'):
            return 'Normal_Nasal', 'medium'
        if donor_id and str(donor_id).startswith('NP'):
            return 'Nasal_Polyp', 'medium'
        # Default: uncertain for GEO without clear context
        if t == 'nose':
            return 'CRS_Nasal', 'low'  # many large GEO datasets are disease
        elif t == 'sinus':
            return 'CRS_Sinus', 'low'
        else:
            return 'Uncertain', 'low'

    # ── Rule 7: qry_/ref_ prefix (old disease h5ads: T/NK, Myeloid) ──
    if s.startswith('qry_'):
        # Query = disease samples. Strip prefix and re-classify the actual name.
        actual_name = s[4:]  # Remove 'qry_'
        # Recurse with the actual name
        return classify_sample(actual_name, c, t, donor_id)
    if s.startswith('ref_'):
        # Reference = healthy samples
        actual_name = s[4:]  # Remove 'ref_'
        if 'Control' in actual_name:
            if t == 'nose':
                return 'Normal_Nasal', 'high'
            elif t == 'sinus':
                return 'Normal_Sinus', 'high'
            else:
                return 'Normal_Nasal', 'medium'
        if 'GRO' in actual_name:
            return 'Normal_Nasal', 'high'
        if 'HC' in actual_name or actual_name.startswith('HC'):
            return 'Normal_Nasal', 'medium'  # HC = healthy control
        if actual_name.startswith('SC'):
            return 'Uncertain', 'low'
        if actual_name.startswith('F0'):
            return 'Uncertain', 'low'
        # Default for ref_ samples: likely healthy but tissue-ambiguous
        if t == 'nose':
            return 'Normal_Nasal', 'medium'
        elif t == 'sinus':
            return 'Normal_Sinus', 'medium'
        return 'Uncertain', 'low'

    # ── Rule 8: SC samples ──
    if s.startswith('SC'):
        # Likely from single-cell atlas; may include both healthy/disease
        return 'Uncertain', 'low'

    # ── Rule 9: GRO samples ──
    if 'GRO' in s:
        return 'Normal_Nasal', 'medium'  # GRO = likely healthy volunteer study

    # ── Rule 10: HRR samples ──
    if s.startswith('HRR') or s.startswith('qry_HRR'):
        return 'CRS_Sinus', 'medium'  # HRR = human respiratory research

    # ── Rule 11: HC samples ──
    if s.startswith('HC'):
        return 'Normal_Nasal', 'medium'  # HC = healthy control

    # ── Rule 12: 4951STDY samples ──
    if 'STDY' in s:
        return 'Uncertain', 'low'  # UK Biobank-type, unclear disease status

    # ── Rule 13: F0 samples (e.g., F01692, F02522) ──
    if re.match(r'F\d{5}', s):
        return 'Uncertain', 'low'  # Cannot determine disease status from ID alone

    # ── Default ──
    return 'Uncertain', 'low'


def read_h5ad_obs(h5ad_path):
    """Read obs columns from h5ad as categorical arrays."""
    with h5py.File(h5ad_path, 'r') as f:
        n_cells = f['obs']['_index'].shape[0]
        result = {'n_cells': n_cells}
        for col in ['tissue', 'condition', 'sample', 'donor_id', 'batch', 'cell_type', 'cell_type_L2', 'cell_type_L3']:
            if col in f['obs']:
                d = f['obs'][col]
                if 'categories' in d:
                    cats = [x.decode() if isinstance(x, bytes) else x for x in d['categories'][:]]
                    codes = d['codes'][:]
                    result[col] = {'cats': cats, 'codes': codes}
        return result


def build_sample_mapping(obs_data, lineage_name):
    """Build sample→group mapping for a disease h5ad."""
    samples = obs_data['sample']['cats']
    sample_codes = obs_data['sample']['codes']

    # Get condition and tissue per sample
    if 'condition' in obs_data:
        cond_cats = obs_data['condition']['cats']
        cond_codes = obs_data['condition']['codes']
    else:
        cond_cats = ['Unknown']
        cond_codes = np.zeros(obs_data['n_cells'], dtype=int)

    if 'tissue' in obs_data:
        tiss_cats = obs_data['tissue']['cats']
        tiss_codes = obs_data['tissue']['codes']
    else:
        tiss_cats = ['Unknown']
        tiss_codes = np.zeros(obs_data['n_cells'], dtype=int)

    donor_cats = obs_data.get('donor_id', {}).get('cats', ['Unknown'] * len(samples))
    donor_codes = obs_data.get('donor_id', {}).get('codes', np.zeros(obs_data['n_cells'], dtype=int))

    sample_to_group = {}
    sample_counts = np.bincount(sample_codes, minlength=len(samples))

    for si, sample_name in enumerate(samples):
        if sample_counts[si] == 0:
            continue

        # Get majority condition and tissue for this sample
        mask = sample_codes == si
        maj_cond_idx = np.bincount(cond_codes[mask]).argmax()
        maj_tiss_idx = np.bincount(tiss_codes[mask]).argmax()
        maj_donor_idx = np.bincount(donor_codes[mask]).argmax()

        condition = cond_cats[maj_cond_idx]
        tissue = tiss_cats[maj_tiss_idx]
        donor = donor_cats[maj_donor_idx] if maj_donor_idx < len(donor_cats) else 'Unknown'

        group, confidence = classify_sample(sample_name, condition, tissue, donor)
        n_cells = sample_counts[si]

        sample_to_group[sample_name] = {
            'group': group,
            'confidence': confidence,
            'condition': condition,
            'tissue': tissue,
            'donor_id': donor,
            'n_cells': int(n_cells),
        }

    return sample_to_group


def main():
    all_mappings = {}

    # ── Process disease h5ads ──
    for lineage, path in DISEASE_H5ADS.items():
        if not os.path.exists(path):
            print(f"[SKIP] {lineage}: file not found: {path}")
            continue

        print(f"\n{'='*60}")
        print(f"[{lineage}] Reading {path}...")
        obs = read_h5ad_obs(path)
        print(f"  n_cells: {obs['n_cells']}")
        print(f"  n_samples: {len(obs['sample']['cats'])}")

        mapping = build_sample_mapping(obs, lineage)

        # Summary
        group_counts = Counter()
        group_cells = Counter()
        for s, info in mapping.items():
            group_counts[info['group']] += 1
            group_cells[info['group']] += info['n_cells']

        print(f"\n  Group summary:")
        for g in ['Normal_Nasal', 'Normal_Sinus', 'CRS_Nasal', 'CRS_Sinus', 'Nasal_Polyp', 'Uncertain']:
            print(f"    {g:20s}: {group_counts.get(g, 0):4d} samples, {group_cells.get(g, 0):>10,} cells")

        all_mappings[lineage] = mapping

        # Save per-lineage mapping
        out_tsv = os.path.join(OUTDIR, f'sample_group_mapping_{lineage}.tsv')
        with open(out_tsv, 'w') as f:
            f.write("sample\tgroup\tconfidence\tcondition\ttissue\tdonor_id\tn_cells\n")
            for s in sorted(mapping.keys()):
                info = mapping[s]
                f.write(f"{s}\t{info['group']}\t{info['confidence']}\t{info['condition']}\t{info['tissue']}\t{info['donor_id']}\t{info['n_cells']}\n")
        print(f"  Saved: {out_tsv}")

    # ── Also check healthy h5ads for Normal_Nasal and Normal_Sinus data ──
    print(f"\n{'='*60}")
    print("Checking healthy h5ads for Normal_Nasal / Normal_Sinus...")
    for lineage, path in HEALTHY_H5ADS.items():
        if not os.path.exists(path):
            print(f"  [SKIP] {lineage}: not found")
            continue
        obs = read_h5ad_obs(path)
        if 'tissue' in obs:
            tiss_cats = obs['tissue']['cats']
            tiss_codes = obs['tissue']['codes']
            for ti, tiss in enumerate(tiss_cats):
                n = int(np.sum(tiss_codes == ti))
                if tiss in ('nose', 'sinus'):
                    print(f"  {lineage:15s}: {tiss:10s} → {n:>10,} cells (healthy)")

    # ── Save combined mapping ──
    combined_out = os.path.join(OUTDIR, 'all_sample_group_mappings.json')
    # Convert to serializable format
    serializable = {}
    for lineage, mapping in all_mappings.items():
        serializable[lineage] = {k: dict(v) for k, v in mapping.items()}
    with open(combined_out, 'w') as f:
        json.dump(serializable, f, indent=2)
    print(f"\nSaved combined mappings: {combined_out}")

    # ── Print a quick summary table ──
    print(f"\n{'='*60}")
    print("CROSS-LINEAGE SUMMARY (disease h5ads only)")
    print(f"{'Group':20s} | {'Epithelial':>12s} | {'B cell':>12s} | {'T/NK':>12s} | {'Myeloid':>12s}")
    print("-" * 80)
    for g in ['Normal_Nasal', 'Normal_Sinus', 'CRS_Nasal', 'CRS_Sinus', 'Nasal_Polyp']:
        parts = [g]
        for lineage in ['epithelial', 'bcell', 'tnk', 'myeloid']:
            if lineage in all_mappings:
                cells = sum(info['n_cells'] for info in all_mappings[lineage].values() if info['group'] == g)
                parts.append(f"{cells:>12,}")
            else:
                parts.append(f"{'N/A':>12s}")
        print(' | '.join([f'{parts[0]:20s}'] + parts[1:]))


if __name__ == '__main__':
    main()
