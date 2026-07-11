#!/usr/bin/env python3
"""
Regenerate hdWGCNA tissue-preservation summary JSON and manifest TSV
from all individual network status files on disk.

Usage: python3 regenerate_summary.py <lineage_dir>
"""
import json, glob, os, sys

def regenerate_lineage(lineage_dir):
    lineage_dir = os.path.abspath(lineage_dir)
    lineage_name = os.path.basename(lineage_dir)

    status_glob = os.path.join(lineage_dir, 'celltypes', '*', 'tissue_networks', '*', 'hdwgcna_tissue_network_status.json')
    status_files = sorted(glob.glob(status_glob))

    if not status_files:
        print(f'No status files found in {lineage_dir}')
        return

    manifest_rows = []
    counts = {'ok': 0, 'skipped': 0, 'no_modules': 0, 'error': 0}

    for sf in status_files:
        s = json.load(open(sf))
        parts = sf.split('/')
        # lineage_dir/celltypes/<ct>/tissue_networks/<tissue>/hdwgcna_tissue_network_status.json
        tissue = parts[-2]
        celltype = parts[-3]

        status = s.get('status', 'error')
        counts[status] = counts.get(status, 0) + 1

        manifest_rows.append({
            'lineage': s.get('lineage', lineage_name),
            'celltype': celltype,
            'tissue': tissue,
            'n_cells': s.get('n_cells', 0),
            'n_samples': s.get('n_samples', 0),
            'status': status,
            'soft_power': s.get('soft_power', ''),
            'n_modules': len(s.get('module_ids', []) or []),
            'output_dir': s.get('output_dir', os.path.dirname(sf)),
            'status_json': sf,
        })

    # Write manifest TSV
    manifest_path = os.path.join(lineage_dir, 'hdwgcna_tissue_network_manifest.tsv')
    with open(manifest_path, 'w') as f:
        cols = ['lineage', 'celltype', 'tissue', 'n_cells', 'n_samples', 'status', 'soft_power', 'n_modules', 'output_dir', 'status_json']
        f.write('\t'.join(cols) + '\n')
        for row in manifest_rows:
            f.write('\t'.join(str(row.get(c, '')) for c in cols) + '\n')
    print(f'  manifest: {manifest_path} ({len(manifest_rows)} rows)')

    # Count preservation/overlap rows from existing TSVs (don't recompute)
    preservation_rows = 0
    pres_path = os.path.join(lineage_dir, 'hdwgcna_tissue_preservation_stats.tsv')
    if os.path.exists(pres_path):
        with open(pres_path) as f:
            preservation_rows = sum(1 for _ in f) - 1  # minus header

    pair_rows = 0
    pair_path = os.path.join(lineage_dir, 'hdwgcna_tissue_preservation_pair_summary.tsv')
    if os.path.exists(pair_path):
        with open(pair_path) as f:
            pair_rows = sum(1 for _ in f) - 1

    overlap_rows = 0
    ov_path = os.path.join(lineage_dir, 'hdwgcna_tissue_module_overlap.tsv')
    if os.path.exists(ov_path):
        with open(ov_path) as f:
            overlap_rows = sum(1 for _ in f) - 1

    hub_overlap_rows = 0
    ho_path = os.path.join(lineage_dir, 'hdwgcna_tissue_hub_overlap.tsv')
    if os.path.exists(ho_path):
        with open(ho_path) as f:
            hub_overlap_rows = sum(1 for _ in f) - 1

    # Read original summary for parameter preservation
    old_summary_path = os.path.join(lineage_dir, 'hdwgcna_tissue_preservation_summary.json')
    parameters = {}
    input_rds = ''
    celltype_col = ''
    tissue_col = ''
    sample_col = ''
    if os.path.exists(old_summary_path):
        old = json.load(open(old_summary_path))
        parameters = old.get('parameters', {})
        input_rds = old.get('input_rds', '')
        celltype_col = old.get('celltype_col', '')
        tissue_col = old.get('tissue_col', '')
        sample_col = old.get('sample_col', '')

    # Write summary JSON
    summary = {
        'lineage_name': lineage_name,
        'input_rds': input_rds,
        'out_dir': os.path.abspath(lineage_dir),
        'celltype_col': celltype_col,
        'tissue_col': tissue_col,
        'sample_col': sample_col,
        'n_celltype_tissue_networks': len(manifest_rows),
        'n_ok_networks': counts.get('ok', 0),
        'n_no_module_networks': counts.get('no_modules', 0),
        'n_skipped_networks': counts.get('skipped', 0),
        'n_error_networks': counts.get('error', 0),
        'n_preservation_rows': preservation_rows,
        'n_pair_summary_rows': pair_rows,
        'n_module_overlap_rows': overlap_rows,
        'n_hub_overlap_rows': hub_overlap_rows,
        'parameters': parameters,
    }

    summary_path = os.path.join(lineage_dir, 'hdwgcna_tissue_preservation_summary.json')
    with open(summary_path, 'w') as f:
        json.dump(summary, f, indent=2)
    print(f'  summary: {summary_path}')
    print(f'  counts: ok={counts.get("ok",0)} skip={counts.get("skipped",0)} no_mod={counts.get("no_modules",0)} err={counts.get("error",0)}')
    print()

if __name__ == '__main__':
    if len(sys.argv) < 2:
        print('Usage: python3 regenerate_summary.py <lineage_dir> [lineage_dir2 ...]')
        sys.exit(1)

    for d in sys.argv[1:]:
        print(f'=== {os.path.basename(d)} ===')
        regenerate_lineage(d)
