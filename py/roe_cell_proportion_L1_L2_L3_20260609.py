#!/usr/bin/env python3
"""
Ro/e (Observed/Expected Ratio) 细胞比例富集分析 — L1 / L2 / L3 三层级

方法: STARTRAC-dist Ro/e = Observed / Expected
  - Observed: 该 cell type 在该 tissue 的实际细胞数
  - Expected: (该 cell type 总细胞数 × 该 tissue 总细胞数) / 全部细胞总数
  - Ro/e > 1: 在该组织富集 (enriched)
  - Ro/e < 1: 在该组织耗竭 (depleted)

符号系统 (按 STARTRAC 标准):
  +++   Ro/e >= 2.0         强富集
  +     1.2 <= Ro/e < 2.0   中等富集
  +/-    0.8 < Ro/e < 1.2   接近期望值
  -     0.5 <= Ro/e <= 0.8  中等耗竭
  ---   Ro/e < 0.5          强耗竭

输入: cross_lineage_cell_counts_L1_L2_L3.tsv
输出: data/py/20260609/roe_L1_L2_L3/
"""

import json
import logging
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import numpy as np
import pandas as pd
import seaborn as sns

logger = logging.getLogger(__name__)

# =============================================================================
# Configuration
# =============================================================================

INPUT_TSV = "/home/h2048/data/py/20260608/cross_lineage_milopy_synthesis/cross_lineage_cell_counts_L1_L2_L3.tsv"
OUTPUT_DIR = Path("/home/h2048/data/py/20260609/roe_L1_L2_L3")

TISSUE_ORDER = ["nose", "sinus", "respiratory airway", "lung parenchyma"]
TISSUE_LABELS = {
    tissue: tissue.replace("respiratory airway", "resp. airway").replace("lung parenchyma", "lung")
    for tissue in TISSUE_ORDER
}

# Ro/e 符号阈值 (STARTRAC 标准)
ROE_THRESHOLDS = {
    "+++": (2.0, float("inf")),
    "+": (1.2, 2.0),
    "+/-": (0.8, 1.2),
    "-": (0.5, 0.8),
    "---": (0.0, 0.5),
}

# =============================================================================
# Helper Functions
# =============================================================================


def roe_to_symbol(roe_value: float) -> str:
    """将 Ro/e 值转为 STARTRAC 符号"""
    if not np.isfinite(roe_value):
        return "-"
    if roe_value >= 2.0:
        return "+++"
    elif roe_value >= 1.2:
        return "+"
    elif roe_value > 0.8:
        return "+/-"
    elif roe_value >= 0.5:
        return "-"
    else:
        return "---"


def build_contingency(df_level: pd.DataFrame) -> pd.DataFrame:
    """从长格式数据构建 cell_type × tissue 的列联表"""
    ct = pd.crosstab(
        df_level["cell_type"],
        df_level["tissue"],
        values=df_level["n_cells"],
        aggfunc="sum",
    )
    # 确保 tissue 顺序 (补全所有 4 个组织)
    for t in TISSUE_ORDER:
        if t not in ct.columns:
            ct[t] = 0.0
    ct = ct[TISSUE_ORDER]
    # NaN -> 0: 表示该 cell_type 在该 tissue 中不存在
    ct = ct.fillna(0.0).astype(int)
    # 去除全为 0 的行
    ct = ct.loc[ct.sum(axis=1) > 0]
    return ct


def compute_roe(observed: pd.DataFrame) -> dict:
    """计算 Ro/e 及相关统计量"""
    row_sums = observed.sum(axis=1)
    col_sums = observed.sum(axis=0)
    total = observed.values.sum()

    # Expected = outer(row_total, col_total) / grand_total
    expected = pd.DataFrame(
        np.outer(row_sums.values, col_sums.values) / total,
        index=observed.index,
        columns=observed.columns,
    )

    roe = observed / expected
    fraction = observed.div(col_sums, axis=1)
    # Use applymap (pandas <2.1) or map (pandas ≥2.1) for element-wise operation
    _df_apply = getattr(roe, "map", None) or getattr(roe, "applymap")
    symbol = _df_apply(roe_to_symbol)

    # 行百分比 (该 cell type 在各组织的分布)
    row_frac = observed.div(row_sums, axis=0)

    # Summary per cell type
    summary = pd.DataFrame(
        {
            "cell_type": observed.index,
            "total_cells": row_sums.values,
            "dominant_tissue": observed.idxmax(axis=1).values,
            "dominant_tissue_roe": roe.max(axis=1).values,
            "dominant_tissue_fraction": row_frac.max(axis=1).values,
            "max_roe": roe.max(axis=1).values,
            "max_roe_tissue": roe.idxmax(axis=1).values,
            "min_roe": roe.min(axis=1).values,
            "min_roe_tissue": roe.idxmin(axis=1).values,
        }
    )

    # chi-square test per cell
    chi_contrib = (observed - expected) ** 2 / expected

    return {
        "observed": observed,
        "expected": expected,
        "fraction": fraction,
        "row_fraction": row_frac,
        "roe": roe,
        "symbol": symbol,
        "summary": summary,
        "chi_contribution": chi_contrib,
        "grand_total": total,
    }


def plot_roe_heatmap(result: dict, level: str, output_dir: Path):
    """绘制 Ro/e 热力图

    使用离散 5 级 colormap 对应 STARTRAC 分类:
      --- (强耗竭, Ro/e < 0.5)   → 深蓝 #2166AC
      -   (中等耗竭, 0.5-0.8)     → 浅蓝 #92C5DE
      +/- (接近期望, 0.8-1.2)     → 浅灰 #F7F7F7
      +   (中等富集, 1.2-2.0)     → 浅红 #F4A582
      +++ (强富集, Ro/e >= 2.0)   → 深红 #B2182B

    同时对 Ro/e=0 (组织完全缺失该类型) 用独立色块标记。
    """
    roe_df = result["roe"]
    symbol_df = result["symbol"]

    if roe_df.empty:
        return

    arr = roe_df.to_numpy(dtype=float)

    # 构建离散 colormap: 5 个 STARTRAC 级别 + 1 个 zero/absent 级别
    # 使用 ColorBrewer RdBu 的 5 级版本 + 深灰用于 zero
    starcat_colors = [
        "#2166AC",  # ---  deep blue:  strong depletion  Ro/e < 0.5
        "#92C5DE",  # -    light blue: moderate depletion 0.5 <= Ro/e <= 0.8
        "#F7F7F7",  # +/-  light grey: near expected      0.8 < Ro/e < 1.2
        "#F4A582",  # +    light red:  moderate enrichment 1.2 <= Ro/e < 2.0
        "#B2182B",  # +++  deep red:   strong enrichment   Ro/e >= 2.0
    ]
    cmap = mcolors.ListedColormap(starcat_colors, name="starcat_roe")

    # 将 Ro/e 值映射到 0-4 的整数 (对应 5 个级别)
    # Ro/e < 0.5       → 0
    # 0.5 <= Ro/e <= 0.8 → 1
    # 0.8 < Ro/e < 1.2   → 2
    # 1.2 <= Ro/e < 2.0  → 3
    # Ro/e >= 2.0       → 4
    discrete = np.zeros_like(arr, dtype=int)
    discrete[(arr >= 2.0)] = 4
    discrete[(arr >= 1.2) & (arr < 2.0)] = 3
    discrete[(arr > 0.8) & (arr < 1.2)] = 2
    discrete[(arr >= 0.5) & (arr <= 0.8)] = 1
    # arr < 0.5 stays 0 (including arr == 0)

    # 对于 Ro/e=0 (完全缺失)，给特殊处理: 颜色不变但额外标记
    absent_mask = (arr == 0.0)

    norm = mcolors.BoundaryNorm(np.arange(-0.5, 5.5, 1), cmap.N)

    n_rows, n_cols = roe_df.shape
    fig_width = max(6.0, 0.8 * n_cols + 2.5)
    fig_height = max(4.0, 0.35 * n_rows + 2.0)

    fig, ax = plt.subplots(figsize=(fig_width, fig_height))

    image = ax.imshow(discrete, aspect="auto", cmap=cmap, norm=norm, interpolation="nearest")

    ax.set_xticks(np.arange(n_cols))
    ax.set_xticklabels([TISSUE_LABELS.get(c, str(c)) for c in roe_df.columns], rotation=45, ha="right", fontsize=10)
    ax.set_yticks(np.arange(n_rows))
    ax.set_yticklabels(roe_df.index, fontsize=8)
    ax.set_title(f"{level} Ro/e (STARTRAC Classification)", fontsize=13, fontweight="bold")
    ax.set_xlabel("Tissue", fontsize=11)
    ax.set_ylabel("Cell Type", fontsize=11)

    # 标注 Ro/e 数值 + 符号
    if n_rows * n_cols <= 300:
        for i in range(n_rows):
            for j in range(n_cols):
                val = arr[i, j]
                sym = str(symbol_df.iat[i, j])
                if val == 0:
                    label = "0"
                elif val >= 10:
                    label = f"{val:.1f}\n({sym})"
                else:
                    label = f"{val:.2f}\n({sym})"
                # 深色背景 (---深蓝, +++深红) 用白字, 中间用黑字
                cat = discrete[i, j]
                color = "white" if cat in (0, 4) else "black"
                ax.text(j, i, label, ha="center", va="center", fontsize=6.5, color=color, fontweight="bold" if cat in (0, 4) else "normal")

    # Colorbar with STARTRAC labels
    cbar = fig.colorbar(image, ax=ax, shrink=0.85, ticks=[0, 1, 2, 3, 4])
    cbar.ax.set_yticklabels(["---\n(Ro/e<0.5)", "-\n(0.5-0.8)", "+/-\n(0.8-1.2)", "+\n(1.2-2.0)", "+++\n(≥2.0)"], fontsize=8)
    cbar.set_label("STARTRAC Classification", fontsize=10)
    fig.tight_layout()

    for fmt in ["png", "pdf"]:
        path = output_dir / f"{level}_roe_heatmap.{fmt}"
        fig.savefig(path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def plot_fraction_heatmap(result: dict, level: str, output_dir: Path):
    """绘制细胞比例热力图 (每个 cell type 在 tissue 间的分布比例)"""
    frac_df = result["row_fraction"]

    if frac_df.empty:
        return

    values = frac_df.to_numpy(dtype=float)
    masked = np.ma.masked_invalid(values)

    n_rows, n_cols = frac_df.shape
    fig_width = max(6.0, 0.8 * n_cols + 2.5)
    fig_height = max(4.0, 0.35 * n_rows + 2.0)

    fig, ax = plt.subplots(figsize=(fig_width, fig_height))
    image = ax.imshow(masked, aspect="auto", cmap="YlOrRd", interpolation="nearest", vmin=0, vmax=1)
    ax.set_xticks(np.arange(n_cols))
    ax.set_xticklabels([TISSUE_LABELS.get(c, str(c)) for c in frac_df.columns], rotation=45, ha="right", fontsize=10)
    ax.set_yticks(np.arange(n_rows))
    ax.set_yticklabels(frac_df.index, fontsize=8)
    ax.set_title(f"{level} Cell Type Distribution Across Tissues", fontsize=13, fontweight="bold")
    ax.set_xlabel("Tissue", fontsize=11)
    ax.set_ylabel("Cell Type", fontsize=11)

    if n_rows * n_cols <= 300:
        for i in range(n_rows):
            for j in range(n_cols):
                if np.isfinite(values[i, j]):
                    ax.text(j, i, f"{values[i, j]:.2f}", ha="center", va="center", fontsize=7)

    cbar = fig.colorbar(image, ax=ax, shrink=0.85)
    cbar.set_label("Fraction within cell type", fontsize=10)
    fig.tight_layout()

    for fmt in ["png", "pdf"]:
        path = output_dir / f"{level}_fraction_heatmap.{fmt}"
        fig.savefig(path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def generate_summary_markdown(all_results: dict, output_dir: Path) -> str:
    """生成 Ro/e 汇总报告"""
    lines = [
        "# Ro/e (Observed/Expected Ratio) 细胞富集分析报告",
        "",
        f"生成时间: {pd.Timestamp.now().isoformat()}",
        "",
        "## 方法",
        "",
        "**Ro/e (Observed/Expected Ratio, STARTRAC-dist)** 是一种经典的细胞组织富集分析方法。",
        "",
        "### 计算步骤",
        "",
        "1. 构建 cell type × tissue 列联表 (contingency table)",
        "2. 计算期望值: $Expected_{i,j} = (RowTotal_i \\times ColTotal_j) / GrandTotal$",
        "3. 计算 Ro/e: $Ro/e_{i,j} = Observed_{i,j} / Expected_{i,j}$",
        "4. 按 STARTRAC 标准分类:",
        "   - `+++`: Ro/e ≥ 2.0 (强富集)",
        "   - `+`: 1.2 ≤ Ro/e < 2.0 (中等富集)",
        "   - `+/-`: 0.8 < Ro/e < 1.2 (接近期望)",
        "   - `-`: 0.5 ≤ Ro/e ≤ 0.8 (中等耗竭)",
        "   - `---`: Ro/e < 0.5 (强耗竭)",
        "",
        "### 生物学解释",
        "",
        "- Ro/e Q 1: 该 cell type 在该组织的细胞数量与全局期望一致",
        "- Ro/e > 1: 相对于全局组成，该 cell type 在该组织富集",
        "- Ro/e < 1: 相对于全局组成，该 cell type 在该组织耗竭",
        "",
        "**关键区别：**",
        '- `cell proportion` (composition) 回答 "该组织中有多少这种细胞"',
        '- `Ro/e` 回答 "相对于全组织平均，该细胞类型在该组织是富集还是耗竭"',
        '- `Milo DA` 回答 "在 kNN 局部邻域中，同类细胞出现了稳定的 abundance shift 吗"',
        "",
        "---",
    ]

    for level in ["L1", "L2", "L3"]:
        res = all_results[level]
        roe = res["roe"]
        summary = res["summary"]

        lines.append(f"## {level} 层级 Ro/e 分析")
        lines.append("")
        lines.append(f"- 共 {len(roe)} 种 cell types, {len(roe.columns)} 个组织")
        lines.append(f"- 总细胞数: {res['grand_total']:,}")
        lines.append("")

        # Top enriched per tissue
        lines.append(f"### {level} 各组织最富集的 cell types (Top 5)")
        lines.append("")
        for tissue in roe.columns:
            top5 = summary.nlargest(5, "dominant_tissue_roe")
            lines.append(f"**{tissue}:**")
            for _, row in top5.iterrows():
                roe_val = roe.loc[row["cell_type"], tissue]
                sym = roe_to_symbol(roe_val)
                lines.append(f"  - {row['cell_type']}: Ro/e = {roe_val:.2f} ({sym}), n_cells = {res['observed'].loc[row['cell_type'], tissue]}")
            lines.append("")

        # Top depleted per tissue
        lines.append(f"### {level} 各组织最耗竭的 cell types (Bottom 5)")
        lines.append("")
        for tissue in roe.columns:
            roe_col = roe[tissue].dropna()
            bottom5 = roe_col.nsmallest(5)
            lines.append(f"**{tissue}:**")
            for ct, roe_val in bottom5.items():
                sym = roe_to_symbol(roe_val)
                lines.append(f"  - {ct}: Ro/e = {roe_val:.2f} ({sym}), n_cells = {res['observed'].loc[ct, tissue]}")
            lines.append("")

        # Global chi-square
        try:
            from scipy.stats import chi2_contingency
            chi2, p, dof, _ = chi2_contingency(res["observed"].values)
            lines.append("### 全局卡方检验")
            lines.append(f"- χ² = {chi2:.2f}, df = {dof}, p = {p:.2e}")
            lines.append(f"- {'显著' if p < 0.05 else '不显著'} (cell type × tissue 依赖关系)")
            lines.append("")
        except ImportError:
            logger.warning("scipy.stats not available — skipping chi-square test for %s", level)
        except ValueError as e:
            logger.warning("Cannot compute chi-square for %s: %s", level, e)

        lines.append("---")
        lines.append("")

    # 综合结论
    lines.append("## 综合解读：Ro/e 在 L1/L2/L3 层级的意义")
    lines.append("")
    lines.append("### L1 — Major Lineage Enrichment")
    lines.append("")
    lines.append("L1 Ro/e 回答：**哪一大类细胞在什么组织背景下显著富集/耗竭？**")
    lines.append("")
    lines.append("- 这层检验的是全局生态位分层——某个 major lineage 是否在特定组织中不成比例地出现")
    lines.append("- 若某 lineage 在 nose 的 Ro/e > 2，说明 nose 对该 lineage 有强吸引力")
    lines.append("- 与 composition 互补：composition 告诉你 nose 有 70% Epithelial，Ro/e 告诉你这 70% 是多了还是符合期望")
    lines.append("")
    lines.append("### L2 — Within-lineage Major Branch Enrichment")
    lines.append("")
    lines.append("L2 Ro/e 回答：**同一条谱系内部，哪一类大分支在特定组织更常见？**")
    lines.append("")
    lines.append("- 如 stromal 内部 Endothelial / Fibroblast / SMC-Pericyte 的组织偏好")
    lines.append("- Ro/e 去除了 branch 自身大小的影响，使得跨组织比较更公平")
    lines.append("")
    lines.append("### L3 — Cell-state Specific Enrichment")
    lines.append("")
    lines.append("L3 Ro/e 回答：**哪一个更细的 cell state 真正承担了部位差异？**")
    lines.append("")
    lines.append("- 这是最有信息量的一层")
    lines.append("- 即使 L2 层面的 Ro/e 接近 1，L3 层面某些 states 可能在特定组织中极度富集")
    lines.append("- 例如 GC_B 在 nose 强富集 (Ro/e ≫ 2)，而 Plasma 在 sinus 强富集")
    lines.append("")
    lines.append("### Ro/e 与 Milo 的配合")
    lines.append("")
    lines.append("- Ro/e: 基于全局 cell counts 的组织富集/耗竭 (回答 'where are cells over-represented')")
    lines.append("- Milo DA: 基于 kNN 局部邻域的 abundance shift (回答 'do local neighborhoods shift their abundance')")
    lines.append("- 两者互补：Ro/e 在 composition 层面说全局趋势，Milo 在状态层面说局部重分布")
    lines.append("")

    report_path = output_dir / "roe_analysis_report.md"
    report_path.write_text("\n".join(lines))
    return str(report_path)


# =============================================================================
# Main
# =============================================================================


def main():
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    logger.info("=" * 60)
    logger.info("Ro/e Cell Proportion Enrichment Analysis — L1 / L2 / L3")
    logger.info("=" * 60)

    df = pd.read_csv(INPUT_TSV, sep="\t")
    logger.info("Loaded %d rows from %s", len(df), INPUT_TSV)

    all_results = {}

    for level in ["L1", "L2", "L3"]:
        logger.info("─" * 50)
        logger.info("Processing %s...", level)

        df_level = df[df["level"] == level].copy()
        observed = build_contingency(df_level)
        logger.info("  Contingency table: %d cell types × %d tissues", observed.shape[0], observed.shape[1])
        logger.info("  Total cells: %d", observed.values.sum())

        result = compute_roe(observed)
        all_results[level] = result

        # 保存表
        for key in ["observed", "expected", "fraction", "row_fraction", "roe", "symbol", "chi_contribution"]:
            path = OUTPUT_DIR / f"{level}_{key}.tsv"
            result[key].to_csv(path, sep="\t")
            logger.info("  Saved %s: %s", key, path)

        result["summary"].to_csv(OUTPUT_DIR / f"{level}_summary.tsv", sep="\t", index=False)

        # 画图
        plot_roe_heatmap(result, level, OUTPUT_DIR)
        plot_fraction_heatmap(result, level, OUTPUT_DIR)
        logger.info("  Plots saved for %s", level)

        # 简要统计
        roe = result["roe"]
        n_enriched = (roe >= 2.0).sum().sum()
        n_depleted = (roe < 0.5).sum().sum()
        logger.info("  Strong enrichment (Ro/e >= 2): %d cell-tissue pairs", n_enriched)
        logger.info("  Strong depletion (Ro/e < 0.5): %d cell-tissue pairs", n_depleted)

    # 生成报告
    logger.info("─" * 50)
    report_path = generate_summary_markdown(all_results, OUTPUT_DIR)
    logger.info("Report: %s", report_path)

    # Manifest
    manifest = {
        "method": "STARTRAC-dist Ro/e",
        "formula": "Ro/e = Observed / Expected, where Expected_{i,j} = (Row_i * Col_j) / N",
        "levels": ["L1", "L2", "L3"],
        "tissues": TISSUE_ORDER,
        "output_files": {str(p.relative_to(OUTPUT_DIR)): str(p) for p in sorted(OUTPUT_DIR.rglob("*")) if p.is_file()},
    }
    manifest_path = OUTPUT_DIR / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, default=str))
    logger.info("Manifest: %s", manifest_path)

    logger.info("=" * 60)
    logger.info("Done. Output: %s", OUTPUT_DIR)
    logger.info("=" * 60)


if __name__ == "__main__":
    main()
