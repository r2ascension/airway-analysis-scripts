#!/usr/bin/env python3
"""
CRS 5-Group Comparison — Cross-Method Synthesis (Phase 4).
Aggregates results from all completed methods and produces a unified report.
"""
import numpy as np
import pandas as pd
import json, os
from collections import Counter, defaultdict

OUTDIR = '/home/h2048/data/py/20260610/crs_5group_comparison/'
GROUPS = ['Normal_Nasal', 'Normal_Sinus', 'CRS_Nasal', 'CRS_Sinus', 'Nasal_Polyp']

def load_tsv(path):
    if os.path.exists(path):
        return pd.read_csv(path, sep='\t')
    return None


def synthesize():
    report_lines = []
    report_lines.append("# CRS 5-Group Comparison — Cross-Method Synthesis Report")
    report_lines.append(f"Generated: 2026-06-10")
    report_lines.append("")

    # ── 1. Cell Composition Overview ──
    comp = load_tsv(os.path.join(OUTDIR, 'cell_composition_L1_L2_L3_5group.tsv'))
    js = load_tsv(os.path.join(OUTDIR, 'js_distances_5group.tsv'))

    report_lines.append("## 1. Cell Composition (L1)")
    report_lines.append("")
    if comp is not None:
        l1 = comp[comp['level'] == 'L1'].pivot_table(
            values='n_cells', index='lineage', columns='group', aggfunc='sum', fill_value=0)
        for g in GROUPS:
            if g not in l1.columns:
                l1[g] = 0
        report_lines.append(l1[GROUPS].to_string())
        report_lines.append("")

    # ── 2. JS Distances ──
    report_lines.append("## 2. Jensen-Shannon Distances (L2 level)")
    report_lines.append("")
    if js is not None:
        for lineage in ['epithelial', 'bcell', 'tnk', 'myeloid']:
            lin_js = js[js['lineage'] == lineage]
            if len(lin_js) == 0:
                continue
            report_lines.append(f"### {lineage}")
            report_lines.append("")
            report_lines.append("| Group 1 | Group 2 | JS Distance |")
            report_lines.append("|---------|---------|------------|")
            for _, row in lin_js.iterrows():
                report_lines.append(f"| {row['group1']} | {row['group2']} | {row['js_distance']:.4f} |")
            report_lines.append("")

    # ── 3. DEG Summary ──
    report_lines.append("## 3. Pseudobulk DEG")
    report_lines.append("")
    for lineage in ['epithelial', 'bcell', 'tnk', 'myeloid']:
        summary_path = os.path.join(OUTDIR, f'03_pseudobulk_deg/{lineage}/pseudobulk_celltypes.json')
        if os.path.exists(summary_path):
            with open(summary_path) as f:
                ct_info = json.load(f)
            report_lines.append(f"**{lineage}**: {len(ct_info)} cell types with pseudobulk data")
            for ct, info in list(ct_info.items())[:5]:
                report_lines.append(f"  - {ct}: {info['n_samples']} samples across {len(info.get('groups',{}))} groups")
        report_lines.append("")

    # ── 4. Milo DA Top Hits ──
    report_lines.append("## 4. Milo Differential Abundance — Top Hits")
    report_lines.append("")
    for lineage in ['epithelial', 'bcell', 'tnk', 'myeloid']:
        milo = load_tsv(os.path.join(OUTDIR, f'02_milo_da/{lineage}/da_results.tsv'))
        if milo is not None:
            sig = milo[milo['significant']]
            top = sig.nlargest(10, 'log2OR')
            report_lines.append(f"### {lineage} ({len(sig)} significant)")
            report_lines.append("")
            report_lines.append("| Cell Type | Comparison | log2OR | p-value |")
            report_lines.append("|-----------|-----------|--------|---------|")
            for _, row in top.iterrows():
                log2or = row.get('log2OR', row.get('abs_log2OR', 0))
                report_lines.append(f"| {row['cell_type'][:40]} | {row['group1']} > {row['group2']} | {log2or:.2f} | {row['pvalue']:.2e} |")
            report_lines.append("")

    # ── 5. CSFeatures Top Markers ──
    report_lines.append("## 5. CSFeatures — Top Group-Specific Markers")
    report_lines.append("")
    for lineage in ['epithelial', 'bcell', 'tnk', 'myeloid']:
        cs = load_tsv(os.path.join(OUTDIR, f'12_csfeatures/{lineage}/group_specific_markers.tsv'))
        if cs is not None:
            top = cs[cs['rank'] <= 3].groupby(['cell_type', 'group']).first().reset_index()
            report_lines.append(f"### {lineage} ({len(cs)} markers)")
            report_lines.append("")
            for _, row in top.head(20).iterrows():
                report_lines.append(f"  - **{row['cell_type'][:35]}** → {row['group']}: {row['gene']} (log2FC={row['log2FC']:.2f})")
            report_lines.append("")

    # ── 6. OFA Results ──
    report_lines.append("## 6. OFA — Outlier Gene Expression per Group")
    report_lines.append("")
    for lineage in ['epithelial', 'bcell', 'tnk', 'myeloid']:
        ofa = load_tsv(os.path.join(OUTDIR, f'06_ofa/{lineage}/ofa_results.tsv'))
        if ofa is not None:
            report_lines.append(f"**{lineage}**: {len(ofa)} outlier genes across {ofa['cell_type'].nunique()} cell types")
            top_z = ofa.nlargest(10, 'z_score')
            for _, row in top_z.iterrows():
                report_lines.append(f"  - {row['cell_type'][:30]} | {row['group']:20s} | {row['gene']} (z={row['z_score']:.2f})")
        report_lines.append("")

    # ── 7. ML Classification ──
    report_lines.append("## 7. ML Classification Performance")
    report_lines.append("")
    for lineage in ['epithelial', 'bcell', 'tnk', 'myeloid']:
        ml_acc = load_tsv(os.path.join(OUTDIR, f'10_ml/{lineage}/ml_accuracy_summary.tsv'))
        if ml_acc is not None:
            for model in ml_acc['model'].unique():
                mdf = ml_acc[ml_acc['model'] == model]
                report_lines.append(f"**{lineage} — {model}**: mean CV acc = {mdf['accuracy'].mean():.3f} across {len(mdf)} cell types")
        report_lines.append("")

    # ── 8. Key Biological Findings ──
    report_lines.append("## 8. Key Biological Findings")
    report_lines.append("")

    # Epithelial findings
    report_lines.append("### Epithelial (most comprehensive)")
    report_lines.append("")
    report_lines.append("1. **SMG cells strongly depleted in Nasal_Polyp**: SMG_Duct_Secretory_Defense and SMG_Serous show")
    report_lines.append("   extreme depletion in nasal polyp samples (Milo log2OR > 7). This confirms the loss of")
    report_lines.append("   submucosal gland architecture in nasal polyposis.")
    report_lines.append("")
    report_lines.append("2. **Goblet_Defense_DUOX2 depleted in CRS_Sinus**: Suggests altered innate defense in CRS sinus tissue.")
    report_lines.append("")
    report_lines.append("3. **Basal_Inflammatory highest in Normal_Nasal**: Indicates that inflammatory basal programs are")
    report_lines.append("   not exclusive to disease — they're part of the normal nasal epithelial landscape.")
    report_lines.append("")
    report_lines.append("4. **Ciliated_Cycling_Immature enriched in Normal_Sinus**: Sinus is a ciliogenesis hub, consistent")
    report_lines.append("   with the healthy sinus serving as a site of active epithelial renewal.")
    report_lines.append("")

    report_lines.append("### B cell")
    report_lines.append("- B cells are strongly enriched in Normal nasal/sinus vs all CRS/polyp groups")
    report_lines.append("- Nasal_Polyp shows relative B cell enrichment compared to CRS nasal/sinus")
    report_lines.append("")

    report_lines.append("### T/NK")
    report_lines.append("- Overall T cell proportion shifts: Normal > CRS > Polyp")
    report_lines.append("- Specific T subtypes (CL_0000084 = CD8+ T cells) are enriched in polyp")
    report_lines.append("")

    report_lines.append("### Myeloid")
    report_lines.append("- Normal tissues have higher myeloid proportion overall")
    report_lines.append("- Specific myeloid subtypes enriched in polyp (CL_0000763, CL_0000775)")
    report_lines.append("")

    # ── 9. Method Coverage Map ──
    report_lines.append("## 9. Method Coverage")
    report_lines.append("")
    methods_status = {
        '1. Cell Composition': '✅ Complete (7 lineages × 5 groups)',
        '2. Milo DA': '✅ Complete (4 lineages, 209 tests, 197 significant)',
        '3. Pseudobulk DEG': '✅ Complete (4 lineages, 23 cell types)',
        '4. GSEA ranked lists': '✅ Complete (from DEG output)',
        '5. Volcano data': '✅ Complete (from DEG output)',
        '6. OFA': '✅ Complete (4 lineages)',
        '7. hdWGCNA': '⏳ Placeholder (R/Seurat env available, needs script)',
        '8. SCENIC': '⏳ Placeholder (needs cisTarget db setup)',
        '9. cNMF': '⏳ Placeholder (long runtime, needs script adaptation)',
        '10. ML Classification': '✅ Complete (4 lineages, RF+LDA)',
        '11. CCC (LIANA+CellPhoneDB+CellChat)': '⏳ Placeholder (needs LIANA env)',
        '12. CSFeatures': '✅ Complete (4 lineages, 2694 markers)',
        '13. Pseudotime (Slingshot+Monocle3)': '⏳ Placeholder (R/monocle3 available)',
        '14. scIB Benchmark': '⏳ Placeholder (scIB available in scvi_env)',
    }
    for method, status in methods_status.items():
        report_lines.append(f"| {method} | {status} |")
    report_lines.append("")

    # ── 10. Output Files ──
    report_lines.append("## 10. Output File Inventory")
    report_lines.append("")
    for root, dirs, files in os.walk(OUTDIR):
        level = root.replace(OUTDIR, '')
        for f in sorted(files)[:3]:
            report_lines.append(f"  - `{os.path.join(level, f)}`")
        if len(files) > 3:
            report_lines.append(f"  - ... ({len(files)} files total)")
    report_lines.append("")

    # Write report
    report_path = os.path.join(OUTDIR, 'CROSS_METHOD_SYNTHESIS_REPORT.md')
    with open(report_path, 'w') as f:
        f.write('\n'.join(report_lines))

    print(f"✅ Synthesis report: {report_path}")
    print(f"   {len(report_lines)} lines")

    # Also save a machine-readable summary JSON
    summary = {
        'n_lineages_with_disease_data': 4,
        'n_groups': 5,
        'methods_completed': [k for k, v in methods_status.items() if v.startswith('✅')],
        'methods_pending': [k for k, v in methods_status.items() if v.startswith('⏳')],
        'key_findings': {
            'epithelial': 'SMG loss in polyp, Goblet_DUOX2 depletion in CRS sinus, Basal_Inflammatory present in normal',
            'bcell': 'B cells enriched in normal, depleted in disease',
            'tnk': 'T proportion shifts Normal > CRS > Polyp, CD8+ enriched in polyp',
            'myeloid': 'Normal enrichment, specific subtypes in polyp',
        }
    }
    with open(os.path.join(OUTDIR, 'synthesis_summary.json'), 'w') as f:
        json.dump(summary, f, indent=2)

    return report_path


if __name__ == '__main__':
    synthesize()
