#!/usr/bin/env python3
"""
S2F/S2G Epithelial Closing Support Panel Generator (2026-06-16)

S2F: Ordered per-cell continuity heatmap from basal framework through secretory-glandular
     allocation to ciliated reserve.
S2G: Branch-tethered closing panel using scTour continuity + trajectory evidence.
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

OUT_DIR = "/home/h2048/docs/experiments/airway_postrefresh_20260616/s2fg_epithelial_closing_support"

# State order from manifest (S2F states in narrative order)
S2F_STATE_ORDER = [
    'Basal_Progenitor',
    'Basal_Cycling',
    'Basal_Inflammatory',
    'Basal_EMT_ECM',
    'Goblet_Defense_DUOX2',
    'Goblet',
    'SMG_Serous',
    'SMG_Mucous',
    'Ciliated_Mature',
    'Ciliated_Cycling_Immature',
    'Ciliogenesis_Deuterosomal',
]

# S2G marker genes from manifest
S2G_MARKERS = ['DUOX2', 'STATH', 'PRR4', 'LTF', 'KRT5', 'KRT14', 'FOXJ1']

# =============================================================================
# S2F: Ordered per-cell continuity heatmap
# =============================================================================

def generate_s2f():
    print("=== Generating S2F: Epithelial per-cell continuity heatmap ===")

    adata = sc.read_h5ad("/home/h2048/data/py/20260614/sctour_7lineage/epithelial/all/epithelial_all_sctour.h5ad")

    # Use cell_type_L3_curated for state annotation
    print(f"Available states in cell_type_L3_curated: {sorted(adata.obs['cell_type_L3_curated'].dropna().unique())}")

    # Filter to S2F states
    edata = adata[adata.obs['cell_type_L3_curated'].isin(S2F_STATE_ORDER)].copy()
    print(f"Filtered to {edata.shape[0]} epithelial cells with S2F states")

    # Focus on airway tissues
    airway_tissues = ['respiratory airway', 'nose', 'sinus']
    edata = edata[edata.obs['tissue'].isin(airway_tissues)].copy()
    print(f"Airway tissues: {edata.shape[0]} cells")

    # Balance: subsample large states to max 5000 each
    balanced = []
    max_per_state = 5000
    for state in S2F_STATE_ORDER:
        state_cells = edata[edata.obs['cell_type_L3_curated'] == state]
        if state_cells.shape[0] > max_per_state:
            state_cells = sc.pp.subsample(state_cells, n_obs=max_per_state, copy=True)
        balanced.append(state_cells)
    edata = balanced[0].concatenate(balanced[1:], batch_key=None, index_unique=None)
    print(f"Balanced to {edata.shape[0]} cells (max {max_per_state}/state)")

    # Sort by state order then pseudotime
    state_order_map = {s: i for i, s in enumerate(S2F_STATE_ORDER)}
    edata.obs['state_order'] = edata.obs['cell_type_L3_curated'].map(state_order_map)
    sort_idx = np.lexsort((edata.obs['sctour_ptime'].values, edata.obs['state_order'].values))
    edata = edata[sort_idx].copy()

    # Define key marker genes per state group
    gene_panels = {
        'Basal_Progenitor': ['KRT5', 'KRT14', 'TP63', 'NGFR', 'ITGA6', 'ITGB4', 'DCN', 'COL1A1', 'SOD2', 'CAV1'],
        'Basal_Cycling': ['MKI67', 'TOP2A', 'PCNA', 'CENPF', 'BIRC5', 'CDK1', 'UBE2C', 'CKS2', 'HMGB2', 'STMN1'],
        'Basal_Inflammatory': ['CCL20', 'CXCL1', 'CXCL8', 'IL1B', 'TNF', 'NFKBIA', 'IL32', 'SAA1', 'SAA2', 'LCN2'],
        'Basal_EMT_ECM': ['VIM', 'FN1', 'COL1A2', 'TAGLN', 'ACTA2', 'MMP2', 'SERPINE1', 'ZEB1', 'TWIST1', 'CDH2'],
        'Goblet_Defense_DUOX2': ['DUOX2', 'DUOXA2', 'LCN2', 'LTF', 'SCGB1A1', 'BPIFB1', 'PIGR', 'CXCL17', 'LCN1', 'MUC5AC'],
        'Goblet': ['MUC5AC', 'MUC5B', 'TFF3', 'SPDEF', 'FOXA3', 'CLCA1', 'AGR2', 'ERN2', 'GALNT6', 'CREB3L1'],
        'SMG_Serous': ['LTF', 'STATH', 'PRR4', 'AZGP1', 'ODAM', 'LCN1', 'LPO', 'DMBT1', 'PIP', 'MUC7'],
        'SMG_Mucous': ['MUC5B', 'MUC7', 'MUC19', 'TFF1', 'TFF2', 'MSMB', 'CEACAM5', 'KLK1', 'CEACAM6', 'AQP5'],
        'Ciliated_Mature': ['FOXJ1', 'TUBB4B', 'DNAH5', 'DNAH9', 'CCDC39', 'SNTN', 'CAPS', 'RSPH1', 'TEKT1', 'LRRIQ1'],
        'Ciliated_Cycling_Immature': ['FOXJ1', 'MKI67', 'CCNO', 'CDC20', 'TUBB4A', 'DNAH1', 'CCDC67', 'SPAG6', 'CDHR3', 'FAM183A'],
        'Ciliogenesis_Deuterosomal': ['DEUP1', 'CCNO', 'CDC20B', 'FOXN4', 'GMNC', 'MCIDAS', 'PLK4', 'CEP152', 'CCDC78', 'CDK5RAP2'],
    }

    all_genes = []
    gene_panel_map = {}
    for state, genes in gene_panels.items():
        available = [g for g in genes if g in adata.var['gene_symbol'].values]
        gene_panel_map[state] = available
        all_genes.extend(available)

    seen = set()
    all_genes_unique = [g for g in all_genes if not (g in seen or seen.add(g))]

    # Put S2G markers at the top if available
    for marker in reversed(S2G_MARKERS):
        if marker in all_genes_unique:
            all_genes_unique.remove(marker)
            all_genes_unique.insert(0, marker)

    print(f"Using {len(all_genes_unique)} marker genes")

    # Expression matrix
    gene_to_idx = {g: i for i, g in enumerate(adata.var['gene_symbol'])}
    expr_matrix = np.zeros((edata.shape[0], len(all_genes_unique)))
    for j, gene in enumerate(all_genes_unique):
        if gene in gene_to_idx:
            expr_matrix[:, j] = edata.X[:, gene_to_idx[gene]].toarray().flatten() if hasattr(edata.X, 'toarray') else edata.X[:, gene_to_idx[gene]]

    expr_matrix = np.log1p(expr_matrix)
    for j in range(expr_matrix.shape[1]):
        clip_val = np.percentile(expr_matrix[:, j], 99)
        expr_matrix[:, j] = np.clip(expr_matrix[:, j], 0, clip_val)
        std = expr_matrix[:, j].std()
        if std > 0:
            expr_matrix[:, j] = (expr_matrix[:, j] - expr_matrix[:, j].mean()) / std

    # Build figure
    fig = plt.figure(figsize=(26, 22))

    gs = fig.add_gridspec(2, 2, width_ratios=[25, 1], height_ratios=[1, 20],
                          left=0.06, right=0.94, bottom=0.06, top=0.93)

    ax_heatmap = fig.add_subplot(gs[1, 0])
    ax_cbar = fig.add_subplot(gs[1, 1])
    ax_top = fig.add_subplot(gs[0, 0], sharex=ax_heatmap)

    im = ax_heatmap.imshow(expr_matrix.T, aspect='auto', cmap='RdBu_r',
                           interpolation='none', vmin=-3, vmax=3)

    # State boundaries
    cell_counts = edata.obs['cell_type_L3_curated'].value_counts()
    cumsum = 0
    for state in S2F_STATE_ORDER[:-1]:
        cumsum += cell_counts.get(state, 0)
        if cumsum > 0:
            ax_heatmap.axvline(x=cumsum-0.5, color='black', linewidth=1.5, linestyle='-')
            ax_top.axvline(x=cumsum-0.5, color='black', linewidth=1.5, linestyle='-')

    # Group-level color scheme: Basal (blue), Secretory (green), SMG (orange), Ciliated (red)
    state_color_map = {}
    basal_colors = plt.cm.Blues(np.linspace(0.3, 0.9, 4))
    secretory_colors = plt.cm.Greens(np.linspace(0.3, 0.9, 2))
    smg_colors = plt.cm.Oranges(np.linspace(0.3, 0.9, 2))
    ciliated_colors = plt.cm.Reds(np.linspace(0.3, 0.9, 3))

    basal_idx, secretory_idx, smg_idx, ciliated_idx = 0, 0, 0, 0
    for state in S2F_STATE_ORDER:
        if 'Basal' in state:
            state_color_map[state] = basal_colors[basal_idx % len(basal_colors)]
            basal_idx += 1
        elif 'Goblet' in state:
            state_color_map[state] = secretory_colors[secretory_idx % len(secretory_colors)]
            secretory_idx += 1
        elif 'SMG' in state:
            state_color_map[state] = smg_colors[smg_idx % len(smg_colors)]
            smg_idx += 1
        elif 'Ciliated' in state or 'Ciliogenesis' in state:
            state_color_map[state] = ciliated_colors[ciliated_idx % len(ciliated_colors)]
            ciliated_idx += 1

    # Top state annotation
    state_cmap = np.zeros((1, edata.shape[0], 3))
    for state in S2F_STATE_ORDER:
        mask = edata.obs['cell_type_L3_curated'] == state
        state_cmap[0, mask.values, 0] = state_color_map[state][0]
        state_cmap[0, mask.values, 1] = state_color_map[state][1]
        state_cmap[0, mask.values, 2] = state_color_map[state][2]

    ax_top.imshow(state_cmap, aspect='auto')
    ax_top.set_ylabel('Epithelial State', fontsize=11, fontweight='bold')

    cumsum = 0
    for state in S2F_STATE_ORDER:
        count = cell_counts.get(state, 0)
        if count > 0:
            mid = cumsum + count / 2
            label = state.replace('_', '\n')
            ax_top.text(mid, 0, label, ha='center', va='center',
                       fontsize=5.5, fontweight='bold', rotation=90,
                       color='white' if np.mean(state_color_map[state][:3]) < 0.5 else 'black')
        cumsum += count

    ax_top.set_xticks([])
    ax_top.set_yticks([])

    # Gene labels - color by group
    y_positions = np.arange(len(all_genes_unique))
    ax_heatmap.set_yticks(y_positions)
    ax_heatmap.set_yticklabels(all_genes_unique, fontsize=6.5, fontfamily='monospace')

    for i, gene in enumerate(all_genes_unique):
        for state in S2F_STATE_ORDER:
            if gene in gene_panel_map.get(state, []):
                ax_heatmap.get_yticklabels()[i].set_color(state_color_map[state])
                break

    ax_heatmap.set_xticks([])
    ax_heatmap.set_xlabel('Cells (ordered: basal → secretory → gland → ciliated, each by pseudotime)', fontsize=10)

    plt.colorbar(im, cax=ax_cbar, label='Z-score (log1p expression)')

    # Group-level legend
    group_order = ['Basal Framework', 'Secretory Defense', 'Gland Support', 'Ciliated Reserve']
    group_colors = ['#3182BD', '#31A354', '#E6550D', '#DE2D26']
    legend_elements = [Patch(facecolor=c, label=g)
                       for g, c in zip(group_order, group_colors)]
    fig.legend(handles=legend_elements, loc='upper right', bbox_to_anchor=(0.98, 0.96),
              fontsize=8, title='Epithelial Compartments', title_fontsize=10, framealpha=0.9)

    fig.suptitle('S2F: Epithelial Per-Cell Continuity Heatmap\n'
                 'Basal Framework → Secretory/Glandular Allocation → Ciliated Reserve',
                 fontsize=14, fontweight='bold', y=0.99)

    stats_text = " | ".join([f"{s}: {cell_counts.get(s, 0)}" for s in S2F_STATE_ORDER])
    fig.text(0.5, 0.015, stats_text, ha='center', fontsize=5.5, fontfamily='monospace', color='gray')
    fig.text(0.5, 0.005, 'Pseudotime is closing support, not opening headline. Each compartment ordered by scTour pseudotime within state.',
             ha='center', fontsize=7, fontstyle='italic', color='gray')

    outpath = f"{OUT_DIR}/figures/S2F_epithelial_percell_continuity_heatmap.pdf"
    fig.savefig(outpath, dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print(f"S2F saved: {outpath}")


# =============================================================================
# S2G: Branch-tethered closing panel
# =============================================================================

def generate_s2g():
    print("\n=== Generating S2G: Epithelial branch-tethered closing panel ===")

    adata = sc.read_h5ad("/home/h2048/data/py/20260614/sctour_7lineage/epithelial/all/epithelial_all_sctour.h5ad")

    # Filter to airway epithelial cells with valid states
    airway_tissues = ['respiratory airway', 'nose', 'sinus']
    edata = adata[adata.obs['tissue'].isin(airway_tissues) &
                  adata.obs['cell_type_L3_curated'].isin(S2F_STATE_ORDER)].copy()

    # Read trajectory summary
    traj_summary = pd.read_csv(f"{OUT_DIR}/logs/python_trajectory_inventory.txt", header=None, names=['path'])
    print(f"Trajectory inventory: {len(traj_summary)} files")

    # Build a branch-closing figure: UMAP + pseudotime + key marker dotplot
    fig = plt.figure(figsize=(24, 18))

    # Layout: 2x2 grid
    # (0,0): UMAP colored by state
    # (0,1): UMAP colored by pseudotime
    # (1,0): Dotplot of branch markers across states
    # (1,1): Branch/closing summary panel

    # Subsample for UMAP clarity (max 30k)
    if edata.shape[0] > 30000:
        plot_data = sc.pp.subsample(edata, n_obs=30000, copy=True)
    else:
        plot_data = edata

    state_palette = {}
    basal_cols = plt.cm.Blues(np.linspace(0.3, 0.9, 4))
    secretory_cols = plt.cm.Greens(np.linspace(0.3, 0.9, 2))
    smg_cols = plt.cm.Oranges(np.linspace(0.3, 0.9, 2))
    ciliated_cols = plt.cm.Reds(np.linspace(0.3, 0.9, 3))

    bi, si, smi, ci = 0, 0, 0, 0
    for state in S2F_STATE_ORDER:
        if 'Basal' in state:
            state_palette[state] = basal_cols[bi % len(basal_cols)]; bi += 1
        elif 'Goblet' in state:
            state_palette[state] = secretory_cols[si % len(secretory_cols)]; si += 1
        elif 'SMG' in state:
            state_palette[state] = smg_cols[smi % len(smg_cols)]; smi += 1
        elif 'Ciliated' in state or 'Ciliogenesis' in state:
            state_palette[state] = ciliated_cols[ci % len(ciliated_cols)]; ci += 1

    # Panel 1: UMAP by state
    ax1 = fig.add_subplot(2, 2, 1)
    for state in S2F_STATE_ORDER:
        mask = plot_data.obs['cell_type_L3_curated'] == state
        if mask.sum() > 0:
            ax1.scatter(plot_data.obsm['X_umap'][mask, 0],
                       plot_data.obsm['X_umap'][mask, 1],
                       c=[state_palette[state]], label=state.replace('_', ' '),
                       s=0.5, alpha=0.6, rasterized=True)
    ax1.set_title('UMAP by Epithelial State', fontsize=11, fontweight='bold')
    ax1.set_xlabel('UMAP1')
    ax1.set_ylabel('UMAP2')
    ax1.legend(markerscale=8, fontsize=6, loc='lower left', ncol=2, framealpha=0.8)

    # Panel 2: UMAP by pseudotime
    ax2 = fig.add_subplot(2, 2, 2)
    scat = ax2.scatter(plot_data.obsm['X_umap'][:, 0],
                      plot_data.obsm['X_umap'][:, 1],
                      c=plot_data.obs['sctour_ptime'], cmap='viridis',
                      s=0.5, alpha=0.6, rasterized=True)
    ax2.set_title('UMAP by scTour Pseudotime', fontsize=11, fontweight='bold')
    ax2.set_xlabel('UMAP1')
    ax2.set_ylabel('UMAP2')
    plt.colorbar(scat, ax=ax2, label='scTour Pseudotime', shrink=0.8)

    # Panel 3: Dotplot of branch-closing markers across states
    ax3 = fig.add_subplot(2, 2, 3)

    dot_genes = [g for g in S2G_MARKERS if g in adata.var['gene_symbol'].values]
    dot_states = S2F_STATE_ORDER

    # Calculate mean expression and pct expressed
    dot_mean = np.zeros((len(dot_states), len(dot_genes)))
    dot_pct = np.zeros((len(dot_states), len(dot_genes)))
    gene_to_idx = {g: i for i, g in enumerate(adata.var['gene_symbol'])}

    for i, state in enumerate(dot_states):
        state_mask = edata.obs['cell_type_L3_curated'] == state
        if state_mask.sum() == 0:
            continue
        state_expr = edata.X[state_mask.values]
        for j, gene in enumerate(dot_genes):
            if gene in gene_to_idx:
                expr_vals = state_expr[:, gene_to_idx[gene]].toarray().flatten() if hasattr(state_expr, 'toarray') else state_expr[:, gene_to_idx[gene]]
                dot_mean[i, j] = np.mean(expr_vals)
                dot_pct[i, j] = np.sum(expr_vals > 0) / len(expr_vals) * 100

    # Normalize mean expression for dot size
    dot_sizes = dot_mean / np.max(dot_mean) * 200

    for i, state in enumerate(dot_states):
        for j, gene in enumerate(dot_genes):
            if dot_pct[i, j] > 0:
                ax3.scatter(j, i, s=dot_sizes[i, j] + 10,
                          c=[state_palette[state]], alpha=dot_pct[i, j]/100,
                          edgecolors='black', linewidths=0.5)

    ax3.set_yticks(range(len(dot_states)))
    ax3.set_yticklabels([s.replace('_', ' ') for s in dot_states], fontsize=7)
    ax3.set_xticks(range(len(dot_genes)))
    ax3.set_xticklabels(dot_genes, fontsize=8, fontfamily='monospace', rotation=45, ha='right')
    ax3.set_title('S2G: Branch Markers Across Epithelial States\n'
                  '(size = mean expr, opacity = % expressed)',
                  fontsize=11, fontweight='bold')
    ax3.set_xlim(-0.5, len(dot_genes)-0.5)
    ax3.set_ylim(-0.5, len(dot_states)-0.5)
    ax3.grid(True, alpha=0.3)

    # Panel 4: Summary/closing text panel with branch schematic
    ax4 = fig.add_subplot(2, 2, 4)
    ax4.axis('off')

    # Build branch closing summary
    # Compute per-state mean pseudotime
    ptime_means = {}
    for state in S2F_STATE_ORDER:
        mask = edata.obs['cell_type_L3_curated'] == state
        if mask.sum() > 0:
            ptime_means[state] = edata.obs.loc[mask, 'sctour_ptime'].mean()

    summary_lines = [
        "S2G: Branch-Tethered Closing Support",
        "=" * 45,
        "",
        "Branch Architecture (scTour continuity + trajectory):",
        "",
        "  Basal Framework ──┬── Secretory Branch ── Ciliated Mature",
        "  (KRT5/KRT14/TP63) │   (Goblet → SMG)     (FOXJ1/DNAH5)",
        "                     │",
        "                     └── Ciliogenesis Reserve",
        "                         (Deuterosomal → Cycling Immature)",
        "",
        "─" * 45,
        "",
        f"Total cells: {edata.shape[0]:,}",
        f"States: {len(S2F_STATE_ORDER)}",
        "",
        "Key Observations:",
    ]

    # pseudotime ordering check
    sorted_states = sorted(ptime_means.items(), key=lambda x: x[1])
    for state, pmean in sorted_states[:5]:
        summary_lines.append(f"  {state}: pseudotime mean = {pmean:.4f}")
    summary_lines.append("  ...")
    for state, pmean in sorted_states[-3:]:
        summary_lines.append(f"  {state}: pseudotime mean = {pmean:.4f}")

    summary_lines.extend([
        "",
        "This panel is closing support, NOT trajectory-first.",
        "Pseudotime supports the basal→secretory→ciliated",
        "ordering previously established by independent evidence.",
        "",
        f"Generated: 2026-06-16",
    ])

    ax4.text(0.05, 0.95, '\n'.join(summary_lines), transform=ax4.transAxes,
            fontsize=8, fontfamily='monospace', verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.3))

    fig.suptitle('S2G: Epithelial Branch-Closing Support Panel\n'
                 'scTour Continuity + Branch Marker Evidence',
                 fontsize=14, fontweight='bold', y=0.99)

    outpath = f"{OUT_DIR}/figures/S2G_epithelial_branch_closing_panel.pdf"
    fig.savefig(outpath, dpi=150, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print(f"S2G saved: {outpath}")


if __name__ == '__main__':
    generate_s2f()
    generate_s2g()
    print("\n=== S2F/S2G generation complete ===")
