#!/usr/bin/env python3
"""Comprehensive cross-lineage L2/L3 CCC visualization.

Reads LIANA + CellPhoneDB consensus, produces publication-quality figures.
"""

from __future__ import annotations
import argparse, sys, json
from collections import defaultdict
from pathlib import Path
import numpy as np
import pandas as pd

# ---- Lineage mapping ----
def map_ct_to_lineage(ct: str) -> str:
    ct_str, ct_lower = str(ct), str(ct).lower()
    if any(x in ct_str for x in ['Basal','Ciliated','Secretory','AT1','AT2','Goblet','Club','Ionocyte','SMG','Squamous','Tuft','Deuterosom','Ciliogen']):
        return 'Epithelial'
    if any(x in ct_str for x in ['Fibro','Myofibroblast','Smooth_Muscle','Pericyte','Muscle_smooth','Muscle_pericyte']):
        return 'Stromal'
    if any(x in ct_str for x in ['Endothelia','Lymphatic','Capillary','Cap_g','Cap_a','venous','arterial']):
        return 'Endothelial'
    if any(x in ct_lower for x in ['macrophage','monocyte','dc','pdc','mast','neutrophil','cdc','langerhans']):
        return 'Myeloid'
    if any(x in ct_str for x in ['CD4','CD8','Treg','Tfh','Tcm','Tem','Teff','Trm','NK','MAIT','gdT','ILC']):
        return 'TNK'
    if any(x in ct_str for x in ['B_cell','Plasma','Memory_B','Naive_B','GC_B','Atypical','Breg']):
        return 'Bcell'
    return 'Other'

LINEAGES = ['Epithelial','Stromal','Endothelial','Myeloid','TNK','Bcell']
COLORS = {'Epithelial':'#1f77b4','Stromal':'#ff7f0e','Endothelial':'#2ca02c','Myeloid':'#d62728','TNK':'#9467bd','Bcell':'#8c564b','Other':'#7f7f7f'}

# ---- Load data ----
def load_consensus(data_dir: Path) -> pd.DataFrame:
    p = data_dir / "consensus" / "sender_receiver_consensus.tsv.gz"
    return pd.read_csv(p, sep="\t") if p.exists() else pd.DataFrame()

def load_all_delta(data_dir: Path) -> pd.DataFrame:
    p = data_dir / "consensus" / "all_method_delta_rows.tsv.gz"
    return pd.read_csv(p, sep="\t") if p.exists() else pd.DataFrame()

# ---- Plot: L2 cross-lineage heatmap ----
def plot_L2_heatmap(consensus: pd.DataFrame, out_dir: Path):
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm

    # Build matrix from L2-level aggregation
    matrix = defaultdict(lambda: defaultdict(float))
    for _, r in consensus.iterrows():
        sl = map_ct_to_lineage(str(r.get('sender','')))
        rl = map_ct_to_lineage(str(r.get('receiver','')))
        if sl in ('Other','') or rl in ('Other','') or sl == rl:
            continue
        matrix[sl][rl] += float(r.get('n_consensus_interactions', 0))

    n = len(LINEAGES)
    data = np.zeros((n, n))
    for i, sl in enumerate(LINEAGES):
        for j, rl in enumerate(LINEAGES):
            data[i, j] = matrix[sl].get(rl, 0)

    row_sums = data.sum(axis=1, keepdims=True)
    row_sums[row_sums == 0] = 1
    data_norm = data / row_sums

    fig, axes = plt.subplots(1, 2, figsize=(18, 7))
    for ax_idx, (mat, title, fmt, cmap_norm) in enumerate([
        (data, 'Total Consensus Interactions\n(LIANA + CellPhoneDB)', '.0f',
         LogNorm(vmin=max(1, data[data>0].min()), vmax=data.max())),
        (data_norm, 'Row-Normalized\n(Fraction of Sender Output)', '.2f', None),
    ]):
        ax = axes[ax_idx]
        im = ax.imshow(mat, cmap='YlOrRd', aspect='auto', norm=cmap_norm)
        ax.set_xticks(range(n)); ax.set_yticks(range(n))
        ax.set_xticklabels(LINEAGES, rotation=45, ha='right', fontsize=10)
        ax.set_yticklabels(LINEAGES, fontsize=10)
        ax.set_title(title, fontsize=12, fontweight='bold')
        for i in range(n):
            for j in range(n):
                if mat[i, j] > 0:
                    c = 'white' if mat[i,j] > mat.max()*0.5 else 'black'
                    ax.text(j, i, f'{mat[i,j]:{fmt}}', ha='center', va='center', fontsize=8, color=c, fontweight='bold')
        ax.set_xlabel('Receiver Lineage', fontsize=11)
        ax.set_ylabel('Sender Lineage', fontsize=11)
        plt.colorbar(im, ax=ax, shrink=0.8)

    plt.tight_layout()
    for ext in ['pdf','png']:
        fig.savefig(out_dir / f'cross_lineage_L2_heatmap.{ext}', dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f"  ✓ L2 heatmap")

# ---- Plot: L3 hub barplot ----
def plot_hub_barplot(consensus: pd.DataFrame, out_dir: Path):
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    N_TOP = 25
    for label, display_name, n_unique_col in [
        ('sender', 'Senders', 'n_unique_receivers' if 'n_unique_receivers' in consensus.columns else 'receiver'),
        ('receiver', 'Receivers', 'n_unique_senders' if 'n_unique_senders' in consensus.columns else 'sender'),
    ]:
        stats = consensus.groupby(label).agg(
            n_interactions=('n_consensus_interactions', 'sum'),
        )
        uniq_counts = consensus.groupby(label)[n_unique_col].nunique()
        stats['n_unique'] = uniq_counts
        stats = stats.sort_values('n_interactions', ascending=False).head(N_TOP)

        fig, ax = plt.subplots(figsize=(12, max(6, len(stats)*0.3)))
        clrs = [COLORS.get(map_ct_to_lineage(ct), '#7f7f7f') for ct in stats.index]
        ax.barh(range(len(stats)), stats['n_interactions'].values, color=clrs, edgecolor='white')
        ax.set_yticks(range(len(stats)))
        ax.set_yticklabels([f"{ct}  [{map_ct_to_lineage(ct)[:4]}]" for ct in stats.index], fontsize=8)
        ax.invert_yaxis()
        ax.set_xlabel('Total Consensus Interactions', fontsize=11)
        ax.set_title(f'Top {N_TOP} Cross-Lineage {display_name} (L3)', fontsize=12, fontweight='bold')
        legend = [Patch(facecolor=COLORS[l], label=l) for l in LINEAGES]
        fig.legend(handles=legend, loc='lower center', ncol=6, fontsize=8, bbox_to_anchor=(0.5,-0.02))
        plt.tight_layout()
        for ext in ['pdf','png']:
            fig.savefig(out_dir / f'cross_lineage_L3_hub_{display_name.lower()}.{ext}', dpi=150, bbox_inches='tight')
        plt.close(fig)
    print(f"  ✓ L3 hub barplots")

# ---- Plot: Method comparison ----
def plot_method_comparison(consensus: pd.DataFrame, out_dir: Path):
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(18, 6))

    # 1. Per-method interaction counts by lineage
    ax = axes[0]
    lineage_method = defaultdict(lambda: defaultdict(int))
    for _, r in consensus.iterrows():
        sl = map_ct_to_lineage(str(r.get('sender','')))
        if sl in ('Other',''): continue
        lineage_method[sl]['pairs'] += 1
        lineage_method[sl]['interactions'] += int(r.get('n_consensus_interactions',0))
    labs = [l for l in LINEAGES if l in lineage_method]
    x = np.arange(len(labs)); w = 0.35
    ax.bar(x-w/2, [lineage_method[l]['pairs'] for l in labs], w, label='SR Pairs', color='steelblue')
    ax2 = ax.twinx()
    ax2.bar(x+w/2, [lineage_method[l]['interactions'] for l in labs], w, label='Interactions', color='darkorange')
    ax.set_xticks(x); ax.set_xticklabels(labs, rotation=45, ha='right', fontsize=9)
    ax.set_ylabel('N Sender-Receiver Pairs', fontsize=10)
    ax2.set_ylabel('N Consensus Interactions', fontsize=10)
    ax.set_title('Cross-Lineage Activity by Lineage', fontsize=12, fontweight='bold')
    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines1+lines2, labels1+labels2, fontsize=8)

    # 2. Cross-lineage fraction pie
    ax = axes[1]
    xl_mask = consensus.apply(lambda r: map_ct_to_lineage(str(r.get('sender',''))) != map_ct_to_lineage(str(r.get('receiver',''))), axis=1)
    n_xl = xl_mask.sum()
    n_total = len(consensus)
    ax.pie([n_xl, n_total-n_xl], labels=['Cross-Lineage','Intra-Lineage'],
           autopct='%1.1f%%', colors=['#2ca02c','#d3d3d3'], startangle=90, explode=(0.03,0))
    ax.set_title(f'Cross-Lineage vs Intra-Lineage\n({n_xl}/{n_total} SR pairs)', fontsize=12, fontweight='bold')

    # 3. Direction consistency
    ax = axes[2]
    if 'n_consistent_direction' in consensus.columns:
        vals = consensus['n_consistent_direction'].value_counts().sort_index()
        ax.bar(vals.index.astype(str), vals.values, color='steelblue')
        ax.set_xlabel('Directional Consistency Score', fontsize=10)
        ax.set_ylabel('N Pairs', fontsize=10)
        ax.set_title('Cross-Method Direction Consistency', fontsize=12, fontweight='bold')

    plt.tight_layout()
    for ext in ['pdf','png']:
        fig.savefig(out_dir / f'cross_lineage_method_comparison.{ext}', dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f"  ✓ Method comparison")

# ---- Summary CSV ----
def write_summary(consensus: pd.DataFrame, out_dir: Path):
    # L2 matrix CSV
    matrix = defaultdict(lambda: defaultdict(float))
    for _, r in consensus.iterrows():
        sl = map_ct_to_lineage(str(r.get('sender','')))
        rl = map_ct_to_lineage(str(r.get('receiver','')))
        if sl in ('Other','') or rl in ('Other',''): continue
        matrix[sl][rl] += float(r.get('n_consensus_interactions', 0))
    rows = []
    for sl in LINEAGES:
        row = {'sender_lineage': sl}
        for rl in LINEAGES:
            row[rl] = int(matrix[sl].get(rl, 0))
        rows.append(row)
    pd.DataFrame(rows).to_csv(out_dir / 'cross_lineage_L2_matrix.csv', index=False)

    # Top 50 cross-lineage L3 pairs
    top = consensus.nlargest(50, 'n_consensus_interactions')
    top['sender_lineage'] = top['sender'].map(map_ct_to_lineage)
    top['receiver_lineage'] = top['receiver'].map(map_ct_to_lineage)
    top[['sender','sender_lineage','receiver','receiver_lineage',
         'n_consensus_interactions','n_two_method',
         'n_consistent_direction']].to_csv(out_dir / 'cross_lineage_top50_L3_pairs.csv', index=False)
    print(f"  ✓ Summary CSVs")

# ---- Main ----
def main():
    p = argparse.ArgumentParser()
    p.add_argument('--data-dir', type=Path, default=Path('/home/h2048/data/py/20260608/cross_lineage_ccc'))
    p.add_argument('--out-dir', type=Path, default=Path('/home/h2048/data/py/20260608/cross_lineage_ccc/figures'))
    args = p.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    print("Loading consensus...")
    c = load_consensus(args.data_dir)
    if c.empty:
        print("ERROR: no consensus data"); sys.exit(1)
    print(f"  {len(c)} SR pairs loaded\n")

    print("Generating figures...")
    plot_L2_heatmap(c, args.out_dir)
    plot_hub_barplot(c, args.out_dir)
    plot_method_comparison(c, args.out_dir)
    write_summary(c, args.out_dir)
    print(f"\nDone. → {args.out_dir}")

if __name__ == '__main__':
    main()
