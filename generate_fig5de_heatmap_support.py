#!/usr/bin/env python3
"""
Fig5D/E Heatmap-First Support Panel Generator (2026-06-16)

Fig5D: TNK background support — balanced heatmap, not a new methods showcase.
Fig5E: B/plasma-centered support — Naive_B → Memory_B → Plasma_IgA → Plasma_IgG.
"""

import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import warnings
warnings.filterwarnings('ignore')

OUT_DIR = "/home/h2048/docs/experiments/airway_postrefresh_20260616/fig5de_heatmap_support"

# =============================================================================
# Fig5E: B/plasma heatmap-first support panel (anchor panel)
# =============================================================================

def generate_fig5e():
    print("=== Generating Fig5E: B/plasma heatmap-first support ===")

    adata = sc.read_h5ad("/home/h2048/data/py/20260614/sctour_7lineage/bcell/all/bcell_all_sctour.h5ad")

    # Target states in narrative order
    target_states = ['Naive_B', 'Memory_B', 'Plasma_IgA', 'Plasma_IgG']

    # Use cell_type_L3 for state annotation (exact match)
    bdata = adata[adata.obs['cell_type_L3'].isin(target_states)].copy()
    print(f"Filtered to {bdata.shape[0]} cells with target B/plasma states")

    # Tissue: focus on airway tissues
    airway_tissues = ['respiratory airway', 'nose', 'sinus']
    bdata = bdata[bdata.obs['tissue'].isin(airway_tissues)].copy()
    print(f"Airway tissues only: {bdata.shape[0]} cells")

    # Sort by state (narrative order) then pseudotime
    state_order = {s: i for i, s in enumerate(target_states)}
    bdata.obs['state_order'] = bdata.obs['cell_type_L3'].map(state_order)
    bdata = bdata[bdata.obs['state_order'].notna()].copy()

    # Sort cells: first by state order, then by pseudotime within each state
    sort_idx = np.lexsort((bdata.obs['sctour_ptime'].values, bdata.obs['state_order'].values))
    bdata = bdata[sort_idx].copy()

    # Define key marker genes for each state
    gene_panels = {
        'Naive_B': ['MS4A1', 'CD19', 'CD79A', 'CD79B', 'TCL1A', 'FCER2', 'IGHD', 'IGHM', 'IL4R', 'CXCR4'],
        'Memory_B': ['CD27', 'TNFRSF13B', 'CD80', 'CD86', 'AIM2', 'ZBTB32', 'FCRL5', 'CD38', 'BACH2', 'PAX5'],
        'Plasma_IgA': ['MZB1', 'XBP1', 'SDC1', 'JCHAIN', 'IGHA1', 'IGHA2', 'SLAMF7', 'PRDM1', 'IRF4', 'DERL3'],
        'Plasma_IgG': ['MZB1', 'XBP1', 'SDC1', 'IGHG1', 'IGHG2', 'IGHG3', 'IGHG4', 'PRDM1', 'IRF4', 'TNFRSF17'],
    }

    # Get available genes from each panel
    all_genes = []
    gene_state_map = {}
    for state, genes in gene_panels.items():
        available = [g for g in genes if g in adata.var['gene_symbol'].values]
        if not available:
            # Try case-insensitive
            gene_to_var = {g.upper(): g for g in adata.var['gene_symbol']}
            available = [gene_to_var.get(g.upper(), None) for g in genes]
            available = [g for g in available if g is not None]
        all_genes.extend(available)
        gene_state_map[state] = available

    # Deduplicate while preserving order
    seen = set()
    all_genes_unique = []
    for g in all_genes:
        if g not in seen:
            seen.add(g)
            all_genes_unique.append(g)

    print(f"Using {len(all_genes_unique)} marker genes across all states")

    # Extract expression matrix (cells x genes)
    gene_to_idx = {g: i for i, g in enumerate(adata.var['gene_symbol'])}
    expr_matrix = np.zeros((bdata.shape[0], len(all_genes_unique)))
    for j, gene in enumerate(all_genes_unique):
        if gene in gene_to_idx:
            expr_matrix[:, j] = bdata.X[:, gene_to_idx[gene]].toarray().flatten() if hasattr(bdata.X, 'toarray') else bdata.X[:, gene_to_idx[gene]]

    # Log-normalize for visualization
    expr_matrix = np.log1p(expr_matrix)

    # Clip at 99th percentile per gene to avoid outliers
    for j in range(expr_matrix.shape[1]):
        clip_val = np.percentile(expr_matrix[:, j], 99)
        expr_matrix[:, j] = np.clip(expr_matrix[:, j], 0, clip_val)

    # Z-score normalize per gene
    for j in range(expr_matrix.shape[1]):
        std = expr_matrix[:, j].std()
        if std > 0:
            expr_matrix[:, j] = (expr_matrix[:, j] - expr_matrix[:, j].mean()) / std

    # Build the figure
    n_states = len(target_states)
    fig = plt.figure(figsize=(20, 14))

    # Main heatmap
    gs = fig.add_gridspec(2, 2, width_ratios=[20, 1], height_ratios=[1, 20],
                          left=0.08, right=0.92, bottom=0.08, top=0.95,
                          hspace=0.02, wspace=0.02)

    ax_heatmap = fig.add_subplot(gs[1, 0])
    ax_cbar = fig.add_subplot(gs[1, 1])
    ax_top = fig.add_subplot(gs[0, 0], sharex=ax_heatmap)

    # Plot heatmap
    im = ax_heatmap.imshow(expr_matrix.T, aspect='auto', cmap='RdBu_r',
                           interpolation='none', vmin=-3, vmax=3)

    # State boundaries
    cell_counts = bdata.obs['cell_type_L3'].value_counts()
    boundary_positions = []
    cumsum = 0
    for state in target_states:
        cumsum += cell_counts.get(state, 0)
        boundary_positions.append(cumsum)

    for bp in boundary_positions[:-1]:
        ax_heatmap.axvline(x=bp-0.5, color='black', linewidth=1.5, linestyle='-')
        ax_top.axvline(x=bp-0.5, color='black', linewidth=1.5, linestyle='-')

    # Color bar for states (top annotation)
    state_colors = {'Naive_B': '#4C72B0', 'Memory_B': '#55A868',
                    'Plasma_IgA': '#C44E52', 'Plasma_IgG': '#8172B2'}

    # State color bar
    state_cmap = np.zeros((1, bdata.shape[0], 3))
    for i, state in enumerate(target_states):
        mask = bdata.obs['cell_type_L3'] == state
        color = matplotlib.colors.to_rgb(state_colors[state])
        state_cmap[0, mask.values, 0] = color[0]
        state_cmap[0, mask.values, 1] = color[1]
        state_cmap[0, mask.values, 2] = color[2]

    ax_top.imshow(state_cmap, aspect='auto')
    ax_top.set_ylabel('State', fontsize=10, fontweight='bold')

    # Add state labels
    cumsum = 0
    for state in target_states:
        count = cell_counts.get(state, 0)
        if count > 0:
            mid = cumsum + count / 2
            ax_top.text(mid, 0, state.replace('_', ' '), ha='center', va='center',
                       fontsize=8, fontweight='bold', rotation=90, color='white',
                       bbox=dict(boxstyle='round,pad=0.3', facecolor='black', alpha=0.5))
        cumsum += count

    ax_top.set_xticks([])
    ax_top.set_yticks([])

    # Gene labels
    y_positions = np.arange(len(all_genes_unique))
    ax_heatmap.set_yticks(y_positions)
    ax_heatmap.set_yticklabels(all_genes_unique, fontsize=7, fontfamily='monospace')

    # Color gene labels by their state affiliation
    gene_to_state_color = {}
    current_pos = 0
    for state in target_states:
        for gene in gene_state_map[state]:
            if gene in all_genes_unique:
                gene_to_state_color[all_genes_unique.index(gene)] = state_colors[state]

    for i, label in enumerate(ax_heatmap.get_yticklabels()):
        if i in gene_to_state_color:
            label.set_color(gene_to_state_color[i])
            label.set_fontweight('bold')

    # Pseudotime annotation at bottom
    ax_heatmap.set_xlabel('Cells (ordered by state → pseudotime)', fontsize=10)
    ax_heatmap.set_xticks([])

    # Colorbar
    plt.colorbar(im, cax=ax_cbar, label='Z-score (log1p expression)')

    # Legend
    legend_elements = [Patch(facecolor=state_colors[s], label=s.replace('_', ' '))
                       for s in target_states]
    fig.legend(handles=legend_elements, loc='upper right', bbox_to_anchor=(0.98, 0.96),
              fontsize=9, title='B/Plasma States', title_fontsize=10, framealpha=0.9)

    # Title
    fig.suptitle('Fig5E: B/Plasma Heatmap-First Support\n'
                 'Naive B → Memory B → Plasma IgA → Plasma IgG',
                 fontsize=13, fontweight='bold', y=0.99)

    # State statistics annotation
    stats_text = "  ".join([f"{s}: n={cell_counts.get(s, 0)}" for s in target_states])
    fig.text(0.5, 0.02, stats_text, ha='center', fontsize=8, fontfamily='monospace', color='gray')

    outpath = f"{OUT_DIR}/figures/Fig5E_bplasma_heatmap_first_support.pdf"
    fig.savefig(outpath, dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print(f"Fig5E saved: {outpath}")


# =============================================================================
# Fig5D: TNK background support panel
# =============================================================================

def generate_fig5d():
    print("\n=== Generating Fig5D: TNK heatmap-first support (background) ===")

    adata = sc.read_h5ad("/home/h2048/data/py/20260614/sctour_7lineage/tnk/all/tnk_all_sctour.h5ad")

    # Use cell_type_L2 for broad T/NK grouping
    # Filter to just the T and NK lineages
    tnk_states = adata.obs['cell_type_L2'].dropna().unique()
    print(f"TNK L2 states: {sorted(tnk_states)}")

    # Use cell_type_L3 for finer resolution
    l3_states = adata.obs['cell_type_L3'].dropna().unique()
    print(f"TNK L3 states: {sorted(l3_states)}")

    # Group into 3 major TNK compartments for the "background" display
    # These correspond to TNK_state_1/2/3 from the state order table
    state_groups = {
        'TNK_state_1 (Naive/TCM)': [s for s in l3_states if 'Naive' in s or 'Tcm' in s or 'TCM' in s],
        'TNK_state_2 (Effector/TRM)': [s for s in l3_states if 'Tem' in s or 'Teff' in s or 'Trm' in s or 'Th1' in s or 'Th17' in s or 'Tfh' in s],
        'TNK_state_3 (NK/Cytotoxic)': [s for s in l3_states if 'NK' in s or 'Temra' in s or 'gdT' in s or 'MAIT' in s or 'ILC' in s],
    }

    # Assign group labels
    group_map = {}
    for group, states in state_groups.items():
        for s in states:
            if s in l3_states:
                group_map[s] = group

    # Filter to cells with valid grouping
    adata.obs['tnk_group'] = adata.obs['cell_type_L3'].map(group_map)
    tdata = adata[adata.obs['tnk_group'].notna()].copy()

    # Focus on airway tissues
    airway_tissues = ['respiratory airway', 'nose', 'sinus']
    tdata = tdata[tdata.obs['tissue'].isin(airway_tissues)].copy()
    print(f"TNK airway cells: {tdata.shape[0]}")

    # Within each group, subsample for balance (max 3000 per group)
    balanced = []
    for group in state_groups:
        group_cells = tdata[tdata.obs['tnk_group'] == group]
        if group_cells.shape[0] > 3000:
            group_cells = sc.pp.subsample(group_cells, n_obs=3000, copy=True)
        balanced.append(group_cells)
    tdata = balanced[0].concatenate(balanced[1:], batch_key=None, index_unique=None)
    print(f"Balanced to {tdata.shape[0]} cells")

    # Sort by group then pseudotime
    group_order = {g: i for i, g in enumerate(state_groups.keys())}
    tdata.obs['group_order'] = tdata.obs['tnk_group'].map(group_order)
    sort_idx = np.lexsort((tdata.obs['sctour_ptime'].values, tdata.obs['group_order'].values))
    tdata = tdata[sort_idx].copy()

    # Key marker genes per TNK group
    gene_panels = {
        'TNK_state_1 (Naive/TCM)': ['CCR7', 'SELL', 'TCF7', 'LEF1', 'IL7R', 'CD27', 'CD28', 'S1PR1', 'KLF2', 'LTB'],
        'TNK_state_2 (Effector/TRM)': ['GZMK', 'GZMA', 'CCL5', 'NKG7', 'CXCR6', 'CD69', 'ITGAE', 'IFNG', 'TNF', 'RGS1'],
        'TNK_state_3 (NK/Cytotoxic)': ['NKG7', 'GNLY', 'PRF1', 'GZMB', 'FGFBP2', 'KLRD1', 'KLRF1', 'FCGR3A', 'CX3CR1', 'TBX21'],
    }

    all_genes = []
    gene_panel_map = {}
    for state, genes in gene_panels.items():
        available = [g for g in genes if g in adata.var['gene_symbol'].values]
        gene_panel_map[state] = available
        all_genes.extend(available)

    seen = set()
    all_genes_unique = [g for g in all_genes if not (g in seen or seen.add(g))]
    print(f"Using {len(all_genes_unique)} marker genes")

    # Expression matrix
    gene_to_idx = {g: i for i, g in enumerate(adata.var['gene_symbol'])}
    expr_matrix = np.zeros((tdata.shape[0], len(all_genes_unique)))
    for j, gene in enumerate(all_genes_unique):
        if gene in gene_to_idx:
            expr_matrix[:, j] = tdata.X[:, gene_to_idx[gene]].toarray().flatten() if hasattr(tdata.X, 'toarray') else tdata.X[:, gene_to_idx[gene]]

    expr_matrix = np.log1p(expr_matrix)
    for j in range(expr_matrix.shape[1]):
        clip_val = np.percentile(expr_matrix[:, j], 99)
        expr_matrix[:, j] = np.clip(expr_matrix[:, j], 0, clip_val)
        std = expr_matrix[:, j].std()
        if std > 0:
            expr_matrix[:, j] = (expr_matrix[:, j] - expr_matrix[:, j].mean()) / std

    # Build figure
    group_names = list(state_groups.keys())
    fig = plt.figure(figsize=(20, 12))

    gs = fig.add_gridspec(2, 2, width_ratios=[20, 1], height_ratios=[1, 20],
                          left=0.08, right=0.92, bottom=0.08, top=0.93,
                          hspace=0.02, wspace=0.02)

    ax_heatmap = fig.add_subplot(gs[1, 0])
    ax_cbar = fig.add_subplot(gs[1, 1])
    ax_top = fig.add_subplot(gs[0, 0], sharex=ax_heatmap)

    im = ax_heatmap.imshow(expr_matrix.T, aspect='auto', cmap='RdBu_r',
                           interpolation='none', vmin=-3, vmax=3)

    # Group boundaries
    cell_counts = tdata.obs['tnk_group'].value_counts()
    cumsum = 0
    for group in group_names[:-1]:
        cumsum += cell_counts.get(group, 0)
        ax_heatmap.axvline(x=cumsum-0.5, color='black', linewidth=1.5, linestyle='-')
        ax_top.axvline(x=cumsum-0.5, color='black', linewidth=1.5, linestyle='-')

    # Group colors
    group_colors = {'TNK_state_1 (Naive/TCM)': '#8DA0CB',
                    'TNK_state_2 (Effector/TRM)': '#FC8D62',
                    'TNK_state_3 (NK/Cytotoxic)': '#66C2A5'}

    state_cmap = np.zeros((1, tdata.shape[0], 3))
    for group in group_names:
        mask = tdata.obs['tnk_group'] == group
        color = matplotlib.colors.to_rgb(group_colors[group])
        state_cmap[0, mask.values, 0] = color[0]
        state_cmap[0, mask.values, 1] = color[1]
        state_cmap[0, mask.values, 2] = color[2]

    ax_top.imshow(state_cmap, aspect='auto')
    ax_top.set_ylabel('Group', fontsize=10, fontweight='bold')

    cumsum = 0
    for group in group_names:
        count = cell_counts.get(group, 0)
        if count > 0:
            mid = cumsum + count / 2
            short_label = group.split(' (')[1].rstrip(')') if ' (' in group else group
            ax_top.text(mid, 0, short_label, ha='center', va='center',
                       fontsize=7, fontweight='bold', rotation=90, color='white',
                       bbox=dict(boxstyle='round,pad=0.3', facecolor='black', alpha=0.5))
        cumsum += count

    ax_top.set_xticks([])
    ax_top.set_yticks([])

    # Gene labels
    ax_heatmap.set_yticks(np.arange(len(all_genes_unique)))
    ax_heatmap.set_yticklabels(all_genes_unique, fontsize=7, fontfamily='monospace')

    # Color gene labels
    for i, gene in enumerate(all_genes_unique):
        for group in group_names:
            if gene in gene_panel_map[group]:
                ax_heatmap.get_yticklabels()[i].set_color(group_colors[group])
                ax_heatmap.get_yticklabels()[i].set_fontweight('bold')
                break

    ax_heatmap.set_xticks([])
    ax_heatmap.set_xlabel('Cells (ordered by group → pseudotime)', fontsize=10)

    plt.colorbar(im, cax=ax_cbar, label='Z-score (log1p expression)')

    legend_elements = [Patch(facecolor=group_colors[g],
                       label=g.split(' (')[1].rstrip(')') if ' (' in g else g)
                       for g in group_names]
    fig.legend(handles=legend_elements, loc='upper right', bbox_to_anchor=(0.98, 0.94),
              fontsize=8, title='TNK Support Groups', title_fontsize=10, framealpha=0.9)

    fig.suptitle('Fig5D: TNK Heatmap-First Support (Background)\n'
                 'Naive/TCM → Effector/TRM → NK/Cytotoxic',
                 fontsize=13, fontweight='bold', y=0.99)

    stats_text = "  ".join([f"{g.split(' (')[0]}: n={cell_counts.get(g, 0)}" for g in group_names])
    fig.text(0.5, 0.02, stats_text, ha='center', fontsize=8, fontfamily='monospace', color='gray')
    fig.text(0.5, 0.005, 'TNK is background support — not a new methods showcase',
             ha='center', fontsize=7, fontstyle='italic', color='gray')

    outpath = f"{OUT_DIR}/figures/Fig5D_tnk_heatmap_first_support.pdf"
    fig.savefig(outpath, dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print(f"Fig5D saved: {outpath}")


if __name__ == '__main__':
    generate_fig5e()
    generate_fig5d()
    print("\n=== Fig5D/E generation complete ===")
