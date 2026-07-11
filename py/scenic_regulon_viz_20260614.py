#!/usr/bin/env python3
"""SCENIC regulon 可视化 — per-lineage AUC 热图 + RSS 特异性 + tissue 差异.

产出:
  - scenic_regulons_bcell.pdf        B cell 面板
  - scenic_regulons_tnk.pdf          T/NK 面板
  - scenic_regulons_myeloid.pdf      Myeloid 面板
  - scenic_regulons_epithelial.pdf   Epithelial 面板
  - scenic_regulons_stromal.pdf      Stromal (all 3) 面板
  - scenic_regulons_panorama.pdf     跨 lineage 全景
"""
import json, re, os, sys
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import Patch, FancyBboxPatch
from matplotlib.colors import Normalize
import seaborn as sns

# ── 全局配置 ──────────────────────────────────────────────────
OUT_ROOT = Path("/home/h2048/output/program_full_parallel_methods_20260507")
OUTDIR = Path("/home/h2048/data/py/20260614/regulon_viz")
OUTDIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 7,
    "axes.titlesize": 10,
    "axes.labelsize": 8,
    "figure.dpi": 150,
    "savefig.dpi": 200,
    "savefig.bbox": "tight",
    "savefig.facecolor": "white",
})

LINEAGE_COLORS = {
    "bcell": "#1f77b4",
    "tnk": "#ff7f0e",
    "myeloid": "#2ca02c",
    "epithelial": "#d62728",
    "stromal_endothelial": "#9467bd",
    "stromal_fibroblast": "#8c564b",
    "stromal_smc": "#e377c2",
}
LINEAGE_LABELS = {
    "bcell": "B Cell",
    "tnk": "T/NK",
    "myeloid": "Myeloid",
    "epithelial": "Epithelial",
    "stromal_endothelial": "Endothelial",
    "stromal_fibroblast": "Fibroblast",
    "stromal_smc": "SMC/Pericyte",
}
LINEAGE_GROUPS = {
    "bcell": ["bcell"],
    "tnk": ["tnk"],
    "myeloid": ["myeloid"],
    "epithelial": ["epithelial"],
    "stromal": ["stromal_endothelial", "stromal_fibroblast", "stromal_smc"],
}

# ── 数据加载 ──────────────────────────────────────────────────

def load_per_celltype_auc(lineage):
    """Load regulon_mean_auc_by_celltype.csv for all celltypes in a lineage."""
    base = OUT_ROOT / "scenic_by_celltype" / lineage
    if not base.exists():
        # Try lineage_celltype from dual comparisons
        return _load_lineage_celltype_auc(lineage)
    frames = []
    for d in sorted(base.glob("scenic_*")):
        f = d / "tables" / "regulon_mean_auc_by_celltype.csv"
        if f.exists():
            df = pd.read_csv(f)
            # df has columns: feature, celltype_col
            celltype_col = [c for c in df.columns if c != "feature"][0]
            ct_name = d.name.replace("scenic_", "")
            df = df.rename(columns={celltype_col: ct_name})
            frames.append(df.set_index("feature"))
    if frames:
        merged = pd.concat(frames, axis=1)
        merged.index.name = "regulon"
        return merged
    # Try lineage_celltype from dual comparisons
    return _load_lineage_celltype_auc(lineage)

def _load_lineage_celltype_auc(lineage):
    """Load regulon_mean_auc_by_celltype from lineage_celltype dual comparison."""
    # Try multiple paths
    candidates = [
        OUT_ROOT / "scenic_dual_comparisons" / "lineage_celltype" / lineage / f"scenic_{lineage}_cell_type_L3",
        OUT_ROOT / "scenic_epithelial" / "lineage_celltype" / f"scenic_{lineage}_cell_type_L3",
    ]
    for cand in candidates:
        f = cand / "tables" / "regulon_mean_auc_by_celltype.csv"
        if f.exists():
            df = pd.read_csv(f)
            df = df.set_index("feature")
            df.index.name = "regulon"
            return df
    return pd.DataFrame()

def load_per_celltype_rss(lineage):
    """Load regulon_rss_by_celltype.csv for all celltypes in a lineage."""
    base = OUT_ROOT / "scenic_by_celltype" / lineage
    if not base.exists():
        return _load_lineage_celltype_rss(lineage)
    frames = []
    for d in sorted(base.glob("scenic_*")):
        f = d / "tables" / "regulon_rss_by_celltype.csv"
        if f.exists():
            df = pd.read_csv(f)
            celltype_col = [c for c in df.columns if c != "feature"][0]
            ct_name = d.name.replace("scenic_", "")
            df = df.rename(columns={celltype_col: ct_name})
            frames.append(df.set_index("feature"))
    if frames:
        merged = pd.concat(frames, axis=1)
        merged.index.name = "regulon"
        return merged
    return _load_lineage_celltype_rss(lineage)

def _load_lineage_celltype_rss(lineage):
    """Load regulon_rss_by_celltype from lineage_celltype dual comparison."""
    candidates = [
        OUT_ROOT / "scenic_dual_comparisons" / "lineage_celltype" / lineage / f"scenic_{lineage}_cell_type_L3",
        OUT_ROOT / "scenic_epithelial" / "lineage_celltype" / f"scenic_{lineage}_cell_type_L3",
    ]
    for cand in candidates:
        f = cand / "tables" / "regulon_rss_by_celltype.csv"
        if f.exists():
            df = pd.read_csv(f)
            df = df.set_index("feature")
            df.index.name = "regulon"
            return df
    return pd.DataFrame()

def load_dual_celltype_tissue_auc(lineage, celltype):
    """Load tissue-level regulon mean AUC for a specific celltype."""
    ct_dir_name = celltype.replace(" ", "_")
    # Try multiple possible paths
    for base_dir in [OUT_ROOT / "scenic_dual_comparisons" / "celltype_tissue" / lineage,
                     OUT_ROOT / "scenic_epithelial" / "celltype_tissue"]:
        d = base_dir / f"scenic_{ct_dir_name}"
        f = d / "tables" / "regulon_mean_auc_by_celltype.csv"
        if f.exists():
            df = pd.read_csv(f)
            return df.set_index("feature")
    return pd.DataFrame()

def load_dual_group_summary(lineage, celltype):
    """Load comparison group summary."""
    ct_dir_name = celltype.replace(" ", "_")
    for base_dir in [OUT_ROOT / "scenic_dual_comparisons" / "celltype_tissue" / lineage,
                     OUT_ROOT / "scenic_epithelial" / "celltype_tissue"]:
        d = base_dir / f"scenic_{ct_dir_name}"
        f = d / "tables" / "comparison_group_summary.csv"
        if f.exists():
            return pd.read_csv(f)
    return pd.DataFrame()

def load_epithelial_summary():
    """Load epithelial SCENIC summary JSON."""
    f = OUT_ROOT / "scenic_epithelial" / "epithelial_scenic_summary_20260602.json"
    if f.exists():
        with open(f) as fh:
            return json.load(fh)
    return {}

# ── 数据整理 ──────────────────────────────────────────────────

def clean_regulon_name(name):
    """Strip _extended suffix for display."""
    return str(name).replace("_extended", "")

def select_top_regulons(auc_df, rss_df=None, n=25):
    """Select top regulons by max AUC across celltypes."""
    if auc_df.empty:
        return []
    max_auc = auc_df.max(axis=1).sort_values(ascending=False)
    return list(max_auc.head(n).index)

def prep_rss_long(rss_df, auc_df=None):
    """Convert wide RSS to long format with optional AUC for sizing."""
    if rss_df.empty:
        return pd.DataFrame()
    long = rss_df.reset_index().melt(id_vars="regulon", var_name="celltype", value_name="RSS")
    long["regulon_clean"] = long["regulon"].apply(clean_regulon_name)
    if auc_df is not None and not auc_df.empty:
        auc_long = auc_df.reset_index().melt(id_vars="regulon", var_name="celltype", value_name="AUC")
        long = long.merge(auc_long, on=["regulon", "celltype"], how="left")
    return long

# ── 绘图函数 ──────────────────────────────────────────────────

def plot_lineage_panel(lineage_key, lineage_list, auc_data, rss_data, figsize=(14, 10)):
    """Create per-lineage panel: AUC heatmap + RSS dot plot + top regulons."""
    lineage_label = LINEAGE_LABELS.get(lineage_key, lineage_key)
    color = LINEAGE_COLORS.get(lineage_list[0], "#333333")

    # Merge data across sub-lineages
    all_auc = pd.DataFrame()
    all_rss = pd.DataFrame()
    for lin in lineage_list:
        auc = auc_data.get(lin, pd.DataFrame())
        rss = rss_data.get(lin, pd.DataFrame())
        if not auc.empty:
            all_auc = pd.concat([all_auc, auc], axis=1)
        if not rss.empty:
            all_rss = pd.concat([all_rss, rss], axis=1)

    if all_auc.empty:
        print(f"  [SKIP] No AUC data for {lineage_key}")
        return

    # Fill NaN with 0
    all_auc = all_auc.fillna(0)
    all_rss = all_rss.fillna(0)

    # Select top regulons
    top_regulons = select_top_regulons(all_auc, all_rss, n=min(30, len(all_auc)))
    if not top_regulons:
        return
    
    # Filter data
    auc_mat = all_auc.loc[all_auc.index.isin(top_regulons)]
    rss_mat = all_rss.loc[all_rss.index.isin(top_regulons)]

    # Sort celltypes by mean AUC
    ct_order = auc_mat.mean().sort_values(ascending=False).index.tolist()
    auc_mat = auc_mat[ct_order]
    if not rss_mat.empty:
        rss_mat = rss_mat[ct_order]

    # Clean regulon names
    clean_names = [clean_regulon_name(r) for r in auc_mat.index]
    auc_mat.index = clean_names

    n_ct = len(auc_mat.columns)
    n_reg = len(auc_mat.index)

    fig = plt.figure(figsize=figsize)
    gs = fig.add_gridspec(1, 2, width_ratios=[1, 0.6 if n_ct > 1 else 0.4], wspace=0.25)

    # ── Panel A: AUC Heatmap ──
    ax_hm = fig.add_subplot(gs[0, 0])
    
    # Normalize for heatmap - per regulon z-score or raw 0-1
    hm_data = auc_mat.values
    vmin, vmax = 0, min(hm_data.max(), 1.0)
    
    im = ax_hm.imshow(hm_data, cmap="YlOrRd", aspect="auto", vmin=vmin, vmax=vmax)
    
    ax_hm.set_xticks(range(n_ct))
    ax_hm.set_xticklabels(auc_mat.columns, rotation=45, ha="right", fontsize=6)
    ax_hm.set_yticks(range(n_reg))
    ax_hm.set_yticklabels(auc_mat.index, fontsize=5.5, fontfamily="monospace")
    
    # Annotate top values
    for i in range(n_reg):
        for j in range(n_ct):
            val = hm_data[i, j]
            if val > 0.15:  # only annotate significant values
                ax_hm.text(j, i, f"{val:.2f}", ha="center", va="center",
                          fontsize=4, color="white" if val > 0.4 else "black")
    
    ax_hm.set_title(f"{lineage_label} — Regulon Activity (AUC)", fontweight="bold", loc="left")
    cbar = plt.colorbar(im, ax=ax_hm, shrink=0.8)
    cbar.set_label("Mean AUC", fontsize=7)

    # ── Panel B: RSS Specificity Dot Plot ──
    if n_ct > 1 and not rss_mat.empty:
        ax_rss = fig.add_subplot(gs[0, 1])
        
        rss_long = rss_mat.reset_index().melt(id_vars=rss_mat.index.name or "regulon", var_name="celltype", value_name="RSS")
        
        # Only show top RSS per regulon (most specific celltype)
        top_rss_per_regulon = rss_long.loc[rss_long.groupby("regulon")["RSS"].idxmax()]
        
        # Sort by RSS
        top_rss_per_regulon = top_rss_per_regulon.sort_values("RSS", ascending=True)
        
        # Create color mapping for celltypes
        ct_colors = {ct: plt.cm.tab10(i % 10) for i, ct in enumerate(sorted(rss_long["celltype"].unique()))}
        
        y_pos = range(len(top_rss_per_regulon))
        sizes = np.clip(top_rss_per_regulon["RSS"].values * 80, 10, 120)
        
        for i, (_, row) in enumerate(top_rss_per_regulon.iterrows()):
            ax_rss.scatter(row["RSS"], i, s=sizes[i], 
                          color=ct_colors.get(row["celltype"], "gray"),
                          edgecolor="white", linewidth=0.5, alpha=0.85, zorder=3)
        
        ax_rss.set_yticks(y_pos)
        ax_rss.set_yticklabels(top_rss_per_regulon["regulon"].values, fontsize=5, fontfamily="monospace")
        ax_rss.set_xlabel("RSS (Regulon Specificity Score)", fontsize=8)
        ax_rss.set_title("Regulon Specificity", fontweight="bold", loc="left")
        ax_rss.axvline(x=0.5, color="gray", linestyle="--", alpha=0.3)
        
        # Legend
        legend_patches = [Patch(facecolor=ct_colors[ct], label=ct) for ct in sorted(ct_colors)]
        ax_rss.legend(handles=legend_patches, fontsize=4.5, loc="lower right",
                     ncol=2, framealpha=0.9, edgecolor="gray")
    else:
        # Single celltype — just show a text summary
        ax_rss = fig.add_subplot(gs[0, 1])
        ax_rss.axis("off")
        top_5 = auc_mat.iloc[:5, 0].sort_values(ascending=False)
        text = f"Top 5 Regulons\n(in {auc_mat.columns[0]}):\n\n"
        for r, v in top_5.items():
            text += f"  {r}: {v:.3f}\n"
        ax_rss.text(0.5, 0.5, text, transform=ax_rss.transAxes,
                   fontsize=8, fontfamily="monospace", va="center", ha="center",
                   bbox=dict(boxstyle="round,pad=0.5", facecolor="lightyellow", alpha=0.8))

    fig.suptitle(f"{lineage_label} SCENIC Regulon Profile", fontsize=12, fontweight="bold", y=0.98)
    
    outpath = OUTDIR / f"scenic_regulons_{lineage_key}.pdf"
    fig.savefig(outpath, format="pdf")
    plt.close(fig)
    print(f"  [OK] {outpath}")

def plot_tissue_differential_panel(lineage, celltypes, n_regulons=12, figsize=(18, 14)):
    """For key celltypes, plot tissue-differential regulon bar charts."""
    valid_cts = []
    for ct in celltypes:
        df = load_dual_celltype_tissue_auc(lineage, ct)
        if not df.empty and df.shape[1] >= 2:
            valid_cts.append((ct, df))
    
    if not valid_cts:
        print(f"  [SKIP] No tissue-differential data for {lineage}")
        return
    
    # Pick up to 9 celltypes with most regulons
    valid_cts = sorted(valid_cts, key=lambda x: -x[1].shape[0])[:9]
    
    n_cols = min(3, len(valid_cts))
    n_rows = (len(valid_cts) + n_cols - 1) // n_cols
    
    fig, axes = plt.subplots(n_rows, n_cols, figsize=figsize)
    if n_rows * n_cols == 1:
        axes = np.array([axes])
    axes = axes.flatten()
    
    color = LINEAGE_COLORS.get(lineage, "#333333")
    
    for idx, (ct, df) in enumerate(valid_cts):
        ax = axes[idx]
        
        # Calculate tissue-differential: max - min AUC per regulon
        tissue_cols = [c for c in df.columns]
        df["diff"] = df[tissue_cols].max(axis=1) - df[tissue_cols].min(axis=1)
        df["max_tissue"] = df[tissue_cols].idxmax(axis=1)
        
        # Top differential regulons
        top = df.nlargest(n_regulons, "diff")
        
        # Clean names
        names = [clean_regulon_name(r) for r in top.index]
        
        # Plot
        y_pos = range(len(top))
        bars = ax.barh(y_pos, top["diff"].values, 
                      color=[plt.cm.RdYlGn(0.3 + 0.7 * (v / top["diff"].max())) for v in top["diff"].values],
                      height=0.7, edgecolor="white", linewidth=0.3)
        
        ax.set_yticks(y_pos)
        ax.set_yticklabels(names, fontsize=5.5, fontfamily="monospace")
        ax.set_xlabel("ΔAUC (max − min across tissues)", fontsize=7)
        ax.set_title(f"{clean_regulon_name(ct)} ({df.shape[0]} regulons)", fontsize=8, fontweight="bold")
        ax.invert_yaxis()
        
        # Annotate which tissue has max
        for i, (_, row) in enumerate(top.iterrows()):
            ax.text(row["diff"] + 0.01, i, row["max_tissue"][:8], 
                   fontsize=4.5, color="gray", va="center")
    
    # Hide unused axes
    for idx in range(len(valid_cts), len(axes)):
        axes[idx].set_visible(False)
    
    fig.suptitle(f"{LINEAGE_LABELS.get(lineage, lineage)} — Tissue-Differential Regulons", 
                fontsize=12, fontweight="bold", y=0.98)
    
    outpath = OUTDIR / f"scenic_tissue_differential_{lineage}.pdf"
    fig.savefig(outpath, format="pdf")
    plt.close(fig)
    print(f"  [OK] {outpath}")

def plot_panorama(auc_data, rss_data, figsize=(22, 16)):
    """Cross-lineage panorama: combined RSS dot plot + lineage summary."""
    # Collect top specific regulons per lineage
    all_top = []
    
    for lin_key, lin_list in LINEAGE_GROUPS.items():
        for lin in lin_list:
            rss = rss_data.get(lin, pd.DataFrame())
            auc = auc_data.get(lin, pd.DataFrame())
            if rss.empty:
                continue
            
            rss_long = prep_rss_long(rss, auc)
            if rss_long.empty:
                continue
            
            # Top 3 regulons per celltype by RSS
            top_per_ct = rss_long.groupby("celltype", group_keys=False).apply(
                lambda g: g.nlargest(2, "RSS")
            ).reset_index(drop=True)
            
            top_per_ct["lineage"] = lin
            top_per_ct["lineage_group"] = lin_key
            all_top.append(top_per_ct)
    
    if not all_top:
        print("  [SKIP] No panorama data")
        return
    
    combined = pd.concat(all_top, ignore_index=True)
    combined = combined.drop_duplicates(subset=["regulon", "celltype"])
    
    # Keep regulons with RSS > 0.3
    combined = combined[combined["RSS"] > 0.3]
    
    if combined.empty:
        print("  [SKIP] No regulons with RSS > 0.3")
        return
    
    fig, axes = plt.subplots(1, 2, figsize=figsize, gridspec_kw={"width_ratios": [2.5, 1]})
    
    # ── Panel A: Combined RSS Dot Plot ──
    ax = axes[0]
    
    # Sort: by lineage group, then by RSS
    combined["sort_key"] = combined["lineage_group"].map(
        {k: i for i, k in enumerate(LINEAGE_GROUPS.keys())}
    )
    combined = combined.sort_values(["sort_key", "RSS"], ascending=[True, False])
    
    # Unique regulon-celltype pairs
    unique_pairs = combined.drop_duplicates(["regulon_clean", "celltype"])
    
    y_labels = []
    y_colors = []
    y_positions = []
    
    for i, (_, row) in enumerate(unique_pairs.iterrows()):
        label = f"[{LINEAGE_LABELS.get(row['lineage_group'], row['lineage'])}] {row['regulon_clean']}"
        y_labels.append(label)
        y_colors.append(LINEAGE_COLORS.get(row["lineage"], "gray"))
        y_positions.append(i)
    
    sizes = np.clip(unique_pairs["RSS"].values * 100, 15, 150)
    
    ax.scatter(unique_pairs["RSS"].values, y_positions, s=sizes,
              c=y_colors, edgecolor="white", linewidth=0.4, alpha=0.85)
    
    ax.set_yticks(y_positions)
    ax.set_yticklabels(y_labels, fontsize=4.5)
    for i, (tick, c) in enumerate(zip(ax.get_yticklabels(), y_colors)):
        tick.set_color(c)
        tick.set_fontfamily("monospace")
    
    ax.set_xlabel("RSS (Regulon Specificity Score)", fontsize=9)
    ax.axvline(x=0.5, color="gray", linestyle="--", alpha=0.3, linewidth=0.5)
    ax.set_title("Cross-Lineage Regulon Specificity Panorama (RSS > 0.3, top 2/celltype)", 
                fontweight="bold", loc="left")
    
    # Legend
    legend_patches = [Patch(facecolor=LINEAGE_COLORS[lin_list[0]], 
                           label=LINEAGE_LABELS.get(lin_list[0], key)) 
                     for key, lin_list in LINEAGE_GROUPS.items()]
    ax.legend(handles=legend_patches, fontsize=6, loc="lower right",
             framealpha=0.9, edgecolor="gray")
    
    # ── Panel B: Regulon Count per Lineage ──
    ax2 = axes[1]
    
    lineage_counts = {}
    for lin_key, lin_list in LINEAGE_GROUPS.items():
        total = 0
        for lin in lin_list:
            auc = auc_data.get(lin, pd.DataFrame())
            total += len(auc) if not auc.empty else 0
        lineage_counts[lin_key] = total
    
    lin_keys = list(LINEAGE_GROUPS.keys())
    counts = [lineage_counts.get(k, 0) for k in lin_keys]
    colors = [LINEAGE_COLORS[LINEAGE_GROUPS[k][0]] for k in lin_keys]
    
    bars = ax2.barh(range(len(lin_keys)), counts, color=colors, height=0.6, edgecolor="white")
    ax2.set_yticks(range(len(lin_keys)))
    ax2.set_yticklabels([LINEAGE_LABELS.get(LINEAGE_GROUPS[k][0], k) for k in lin_keys], fontsize=8)
    ax2.set_xlabel("Total Regulons", fontsize=8)
    ax2.set_title("Regulon Inventory", fontweight="bold", loc="left")
    ax2.invert_yaxis()
    
    for i, v in enumerate(counts):
        ax2.text(v + 2, i, str(v), va="center", fontsize=8, fontweight="bold")
    
    # ── Add top TF summary text ──
    top_tfs_text = "Top TFs per Lineage:\n\n"
    for lin_key, lin_list in LINEAGE_GROUPS.items():
        tf_counts = defaultdict(int)
        for lin in lin_list:
            auc = auc_data.get(lin, pd.DataFrame())
            if auc.empty:
                continue
            for r in auc.index:
                tf = clean_regulon_name(r)
                tf_counts[tf] += 1
        top3 = sorted(tf_counts.items(), key=lambda x: -x[1])[:3]
        top_tfs_text += f"{LINEAGE_LABELS.get(LINEAGE_GROUPS[lin_key][0], lin_key)}: {', '.join(t[0] for t in top3)}\n"
    
    ax2.text(0.95, 0.98, top_tfs_text, transform=ax2.transAxes,
            fontsize=6, fontfamily="monospace", va="top", ha="right",
            bbox=dict(boxstyle="round,pad=0.5", facecolor="lightyellow", alpha=0.8))
    
    fig.suptitle("SCENIC Regulon Panorama — 7 Lineages × Dual Levels", 
                fontsize=14, fontweight="bold", y=0.98)
    
    outpath = OUTDIR / "scenic_regulons_panorama.pdf"
    fig.savefig(outpath, format="pdf")
    plt.close(fig)
    print(f"  [OK] {outpath}")

# ── 主流程 ──────────────────────────────────────────────────

def main():
    print("=" * 60)
    print("SCENIC Regulon Visualization Pipeline")
    print("=" * 60)
    
    # ── Step 1: Load all data ──
    print("\n[1/4] Loading data...")
    all_lineages = ["bcell", "tnk", "myeloid", "epithelial",
                    "stromal_endothelial", "stromal_fibroblast", "stromal_smc"]
    
    auc_data = {}
    rss_data = {}
    
    for lin in all_lineages:
        auc = load_per_celltype_auc(lin)
        rss = load_per_celltype_rss(lin)
        auc_data[lin] = auc
        rss_data[lin] = rss
        if not auc.empty:
            print(f"  {lin}: {auc.shape[1]} celltypes, {auc.shape[0]} regulons")
    
    # ── Step 2: Per-lineage panels ──
    print("\n[2/4] Generating per-lineage panels...")
    for lin_key, lin_list in LINEAGE_GROUPS.items():
        plot_lineage_panel(lin_key, lin_list, auc_data, rss_data, figsize=(16, 11))
    
    # ── Step 3: Tissue-differential panels ──
    print("\n[3/4] Generating tissue-differential panels...")
    
    # Collect celltypes from dual comparison outputs
    tissue_diff_celltypes = {}
    for lin in ["bcell", "tnk", "myeloid", 
                "stromal_endothelial", "stromal_fibroblast", "stromal_smc"]:
        ctd = OUT_ROOT / "scenic_dual_comparisons" / "celltype_tissue" / lin
        if ctd.exists():
            cts = [d.name.replace("scenic_", "").replace("_", " ") 
                  for d in sorted(ctd.glob("scenic_*"))]
            tissue_diff_celltypes[lin] = cts
    
    # Epithelial from summary
    epi_sum = load_epithelial_summary()
    if "celltype_tissue" in epi_sum:
        tissue_diff_celltypes["epithelial"] = [
            ct["celltype"] for ct in epi_sum["celltype_tissue"] if ct["status"] == "ok"
        ]
    
    for lin, cts in tissue_diff_celltypes.items():
        if cts:
            plot_tissue_differential_panel(lin, cts)
    
    # ── Step 4: Panorama ──
    print("\n[4/4] Generating cross-lineage panorama...")
    plot_panorama(auc_data, rss_data)
    
    print(f"\n[DONE] All outputs in {OUTDIR}")
    for f in sorted(OUTDIR.glob("*.pdf")):
        print(f"  {f.name}")

if __name__ == "__main__":
    main()
