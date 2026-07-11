#!/usr/bin/env python3
from __future__ import annotations

import html
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path("/home/h2048/docs/experiments/airway_smc_scfair_standardized_remap_20260704")
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"
DOCS = ROOT / "docs"
NOTES = ROOT / "session_notes"
SCRIPT_PATH = Path("/home/h2048/script/py/20260704/run_smc_scfair_standardized_visualization_20260704.py")

BEST_PATH = RESULTS / "scfair_standardized_best_mapping_by_object_20260704.tsv"
MATRIX_PATH = RESULTS / "scfair_standardized_overlap_matrix_20260704.tsv"
SAMPLE_PATH = RESULTS / "scfair_standardized_sample_profiles_20260704.tsv"
MANIFEST_PATH = ROOT / "scfair_standardized_visualization_manifest_20260704.json"
DASHBOARD_PATH = DOCS / "smc_scfair_standardized_visualization_dashboard_20260704.html"

STATUS = "COMPLETED_SCFAIR_STANDARDIZED_VISUALIZATION_FULL"

ROLE_COLORS = {
    "health": "#2f7d4a",
    "disease": "#c75b39",
    "disease_query_subset": "#d4942f",
    "disease_fallback": "#7a4fb4",
}
ACCEPT_COLORS = {True: "#2f7d4a", False: "#9ea4ad"}


def ensure_dirs() -> None:
    for path in [FIGURES, DOCS, NOTES, SCRIPT_PATH.parent]:
        path.mkdir(parents=True, exist_ok=True)


def savefig(path: Path) -> None:
    plt.tight_layout()
    plt.savefig(path, dpi=220, bbox_inches="tight")
    plt.close()


def fmt_fraction(value: float) -> str:
    return f"{float(value) * 100:.2f}%"


def sanitize_label(value: object) -> str:
    text = str(value).strip()
    return text if text else "NA"


def plot_best_mapping(best: pd.DataFrame) -> Path:
    order = best.sort_values(
        ["accepted", "target_fraction", "target_cells_matched"],
        ascending=[True, True, True],
    )
    labels = order["candidate_object"].tolist()
    y = np.arange(len(order))
    fractions = order["target_fraction"].astype(float).to_numpy()
    colors = [ROLE_COLORS.get(role, "#4c78a8") for role in order["candidate_role"]]

    fig, ax = plt.subplots(figsize=(10.8, 5.1))
    ax.barh(y, fractions, color=colors, edgecolor="black", linewidth=0.4)
    ax.set_yticks(y, labels)
    ax.set_xlim(0, 1.08)
    ax.set_xlabel("Target cell fraction matched")
    ax.set_title("SMC scFAIR standardized best mapping by candidate object")
    ax.grid(axis="x", alpha=0.25, linestyle="--")

    for i, row in enumerate(order.itertuples(index=False)):
        label = f"{int(row.target_cells_matched)}/4339 | {row.strategy} | {row.strength}"
        ax.text(min(float(row.target_fraction) + 0.015, 1.03), i, label, va="center", fontsize=8)

    legend_items = [
        plt.Line2D([0], [0], color=color, lw=8, label=role)
        for role, color in ROLE_COLORS.items()
        if role in set(order["candidate_role"])
    ]
    if legend_items:
        ax.legend(handles=legend_items, title="Candidate role", loc="lower right", frameon=False)

    out = FIGURES / "smc_scfair_best_mapping_target_fraction_20260704.png"
    savefig(out)
    return out


def plot_strategy_heatmap(matrix: pd.DataFrame) -> Path:
    strategies = ["suffix_to_raw_barcode", "suffix_to_suffix", "dna_barcode", "dataset_dna", "sample_dna"]
    order = (
        matrix.groupby("candidate_object")["target_fraction"]
        .max()
        .sort_values(ascending=False)
        .index
        .tolist()
    )
    pivot = (
        matrix.pivot_table(index="candidate_object", columns="strategy", values="target_fraction", aggfunc="max")
        .reindex(index=order, columns=strategies)
        .fillna(0.0)
    )

    fig, ax = plt.subplots(figsize=(9.4, 5.0))
    im = ax.imshow(pivot.to_numpy(), cmap="YlGnBu", aspect="auto", vmin=0, vmax=1)
    ax.set_xticks(np.arange(len(pivot.columns)), pivot.columns, rotation=20, ha="right")
    ax.set_yticks(np.arange(len(pivot.index)), pivot.index)
    ax.set_title("Target fraction across scFAIR key strategies")

    accepted_lookup = {
        (row.candidate_object, row.strategy): bool(row.accepted)
        for row in matrix.itertuples(index=False)
    }
    for i, obj in enumerate(pivot.index):
        for j, strategy in enumerate(pivot.columns):
            value = float(pivot.loc[obj, strategy])
            marker = "*" if accepted_lookup.get((obj, strategy), False) else ""
            color = "white" if value >= 0.45 else "black"
            ax.text(j, i, f"{value:.3f}{marker}", ha="center", va="center", fontsize=8, color=color)

    cbar = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.03)
    cbar.set_label("Target fraction matched")
    out = FIGURES / "smc_scfair_strategy_heatmap_20260704.png"
    savefig(out)
    return out


def plot_target_composition(samples: pd.DataFrame) -> Path:
    smc = samples.loc[samples["object_label"] == "smc_fullgene"].copy()
    dataset = smc.groupby("scfair_dataset_id", dropna=False)["n_cells"].sum().sort_values(ascending=False).head(12)
    disease = smc.groupby("scfair_disease_level_1_standard", dropna=False)["n_cells"].sum().sort_values(ascending=False)

    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.8))

    axes[0].barh(
        np.arange(len(dataset)),
        dataset.iloc[::-1].to_numpy(),
        color="#4c78a8",
        edgecolor="black",
        linewidth=0.4,
    )
    axes[0].set_yticks(np.arange(len(dataset)), [sanitize_label(x) for x in dataset.iloc[::-1].index.tolist()])
    axes[0].set_title("SMC target cells by dataset")
    axes[0].set_xlabel("Cells")
    axes[0].grid(axis="x", alpha=0.25, linestyle="--")

    disease_colors = ["#2f7d4a" if "healthy" in str(x).lower() else "#c75b39" for x in disease.index]
    axes[1].bar(
        np.arange(len(disease)),
        disease.to_numpy(),
        color=disease_colors,
        edgecolor="black",
        linewidth=0.4,
    )
    axes[1].set_xticks(np.arange(len(disease)), [sanitize_label(x) for x in disease.index.tolist()], rotation=20, ha="right")
    axes[1].set_title("SMC target cells by standardized disease level 1")
    axes[1].set_ylabel("Cells")
    axes[1].grid(axis="y", alpha=0.25, linestyle="--")

    out = FIGURES / "smc_target_standardized_composition_20260704.png"
    savefig(out)
    return out


def plot_disease_focus(best: pd.DataFrame) -> Path:
    disease = best.loc[best["candidate_role"].str.contains("disease")].copy()
    disease = disease.sort_values(["accepted", "target_fraction", "candidate_object"], ascending=[True, True, True])
    y = np.arange(len(disease))
    fractions = disease["target_fraction"].astype(float).to_numpy()
    colors = [ACCEPT_COLORS[bool(x)] for x in disease["accepted"]]

    fig, ax = plt.subplots(figsize=(10.8, 4.4))
    ax.barh(y, fractions, color=colors, edgecolor="black", linewidth=0.4)
    ax.set_yticks(y, disease["candidate_object"].tolist())
    ax.set_xlim(0, max(0.06, fractions.max() * 1.25))
    ax.set_xlabel("Target cell fraction matched")
    ax.set_title("Disease-side candidates under scFAIR keys")
    ax.grid(axis="x", alpha=0.25, linestyle="--")

    for i, row in enumerate(disease.itertuples(index=False)):
        reason = row.rejection_reason if isinstance(row.rejection_reason, str) and row.rejection_reason else "accepted"
        label = f"{int(row.target_cells_matched)}/4339 | {row.strategy} | {reason}"
        ax.text(min(float(row.target_fraction) + 0.0015, ax.get_xlim()[1] * 0.98), i, label, va="center", fontsize=8)

    legend_items = [
        plt.Line2D([0], [0], color=ACCEPT_COLORS[True], lw=8, label="accepted"),
        plt.Line2D([0], [0], color=ACCEPT_COLORS[False], lw=8, label="rejected"),
    ]
    ax.legend(handles=legend_items, title="Decision", loc="lower right", frameon=False)

    out = FIGURES / "smc_disease_candidate_focus_20260704.png"
    savefig(out)
    return out


def plot_target_top_samples(samples: pd.DataFrame) -> Path:
    smc = samples.loc[samples["object_label"] == "smc_fullgene"].copy()
    top_samples = smc.sort_values(["n_cells", "scfair_sample_id"], ascending=[False, True]).head(20).copy()
    top_samples["sample_label"] = top_samples["scfair_sample_id"].fillna("NA").astype(str)
    top_samples["dataset_label"] = top_samples["scfair_dataset_id"].fillna("NA").astype(str)
    dataset_names = top_samples["dataset_label"].unique().tolist()
    palette = plt.cm.tab20(np.linspace(0, 1, max(len(dataset_names), 1)))
    color_map = {name: palette[idx] for idx, name in enumerate(dataset_names)}

    fig, ax = plt.subplots(figsize=(11.8, 5.2))
    bars = ax.bar(
        np.arange(len(top_samples)),
        top_samples["n_cells"].to_numpy(),
        color=[color_map[name] for name in top_samples["dataset_label"]],
        edgecolor="black",
        linewidth=0.35,
    )
    ax.set_xticks(np.arange(len(top_samples)), top_samples["sample_label"].tolist(), rotation=45, ha="right")
    ax.set_ylabel("Cells")
    ax.set_title("Top SMC target samples by cell count")
    ax.grid(axis="y", alpha=0.25, linestyle="--")

    for bar, count in zip(bars, top_samples["n_cells"].tolist()):
        ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + max(top_samples["n_cells"]) * 0.01, str(int(count)), ha="center", va="bottom", fontsize=7)

    legend_items = [
        plt.Line2D([0], [0], color=color_map[name], lw=8, label=name)
        for name in dataset_names[:10]
    ]
    if legend_items:
        ax.legend(handles=legend_items, title="Dataset", frameon=False, ncol=2, loc="upper right")

    out = FIGURES / "smc_target_top_samples_20260704.png"
    savefig(out)
    return out


def build_metrics(best: pd.DataFrame, samples: pd.DataFrame) -> list[tuple[str, str]]:
    smc = samples.loc[samples["object_label"] == "smc_fullgene"].copy()
    disease_best = best.loc[best["candidate_object"] == "disease_all_query_mapped_0127"].iloc[0]
    health_best = best.loc[best["candidate_role"] == "health"].sort_values("target_fraction", ascending=False).iloc[0]
    return [
        ("Status", STATUS),
        ("Standardized objects", "7"),
        ("Target SMC cells", str(int(smc["n_cells"].sum()))),
        ("Best health mapping", f"{health_best['candidate_object']} | {int(health_best['target_cells_matched'])}/4339"),
        ("Accepted disease mapping", f"{int(disease_best['target_cells_matched'])}/4339"),
        ("Figure count", "5"),
    ]


def render_table(df: pd.DataFrame) -> str:
    cols = list(df.columns)
    head = "".join(f"<th>{html.escape(str(col))}</th>" for col in cols)
    body_rows = []
    for row in df.itertuples(index=False):
        tds = "".join(f"<td>{html.escape(str(value))}</td>" for value in row)
        body_rows.append(f"<tr>{tds}</tr>")
    return f"<table><thead><tr>{head}</tr></thead><tbody>{''.join(body_rows)}</tbody></table>"


def write_dashboard(best: pd.DataFrame, matrix: pd.DataFrame, samples: pd.DataFrame, figure_paths: list[Path]) -> Path:
    accepted_strategies = (
        matrix.loc[matrix["accepted"] == True, ["candidate_object", "candidate_role", "strategy", "target_cells_matched", "target_fraction", "strength"]]
        .sort_values(["target_fraction", "candidate_object"], ascending=[False, True])
        .copy()
    )
    accepted_strategies["target_fraction"] = accepted_strategies["target_fraction"].map(fmt_fraction)

    best_table = best[[
        "candidate_object",
        "candidate_role",
        "strategy",
        "target_cells_matched",
        "target_fraction",
        "accepted",
        "strength",
        "rejection_reason",
    ]].copy()
    best_table["target_fraction"] = best_table["target_fraction"].map(fmt_fraction)

    sample_table = (
        samples.loc[samples["object_label"] == "smc_fullgene", ["scfair_dataset_id", "scfair_sample_id", "scfair_disease_level_1_standard", "n_cells"]]
        .sort_values(["n_cells", "scfair_dataset_id", "scfair_sample_id"], ascending=[False, True, True])
        .head(15)
        .copy()
    )

    metrics_html = "".join(
        f"<div class='metric'><div class='metric-label'>{html.escape(label)}</div><div class='metric-value'>{html.escape(value)}</div></div>"
        for label, value in build_metrics(best, samples)
    )
    figures_html = "".join(
        f"<section class='figure-card'><h3>{html.escape(path.stem)}</h3><img src='../figures/{html.escape(path.name)}' alt='{html.escape(path.name)}'></section>"
        for path in figure_paths
    )

    html_text = f"""<!doctype html>
<html lang="zh-CN">
<head>
  <meta charset="utf-8">
  <title>SMC scFAIR standardized visualization dashboard</title>
  <style>
    body {{
      font-family: Arial, sans-serif;
      margin: 0;
      background: #f5f7fa;
      color: #1f2933;
    }}
    main {{
      max-width: 1380px;
      margin: 0 auto;
      padding: 24px 24px 40px;
    }}
    h1, h2, h3 {{
      margin: 0 0 12px;
      letter-spacing: 0;
    }}
    p {{
      margin: 0 0 12px;
      line-height: 1.55;
    }}
    .intro {{
      background: white;
      border: 1px solid #d8dee6;
      padding: 20px 22px;
      border-radius: 8px;
      margin-bottom: 20px;
    }}
    .metrics {{
      display: grid;
      grid-template-columns: repeat(auto-fit, minmax(180px, 1fr));
      gap: 12px;
      margin: 18px 0 8px;
    }}
    .metric {{
      background: #f8fafc;
      border: 1px solid #d8dee6;
      border-radius: 8px;
      padding: 12px 14px;
    }}
    .metric-label {{
      font-size: 12px;
      color: #52606d;
      margin-bottom: 6px;
    }}
    .metric-value {{
      font-size: 18px;
      font-weight: 700;
      word-break: break-word;
    }}
    .figure-grid {{
      display: grid;
      grid-template-columns: repeat(auto-fit, minmax(420px, 1fr));
      gap: 16px;
      margin: 16px 0 24px;
    }}
    .figure-card, .table-card {{
      background: white;
      border: 1px solid #d8dee6;
      border-radius: 8px;
      padding: 16px;
    }}
    .figure-card img {{
      width: 100%;
      height: auto;
      display: block;
      border: 1px solid #e5e7eb;
      border-radius: 6px;
      background: white;
    }}
    .table-grid {{
      display: grid;
      grid-template-columns: repeat(auto-fit, minmax(360px, 1fr));
      gap: 16px;
    }}
    table {{
      width: 100%;
      border-collapse: collapse;
      font-size: 13px;
    }}
    th, td {{
      border-bottom: 1px solid #e5e7eb;
      padding: 8px 10px;
      text-align: left;
      vertical-align: top;
      word-break: break-word;
    }}
    th {{
      background: #f8fafc;
    }}
    .note {{
      margin-top: 18px;
      color: #52606d;
    }}
  </style>
</head>
<body>
  <main>
    <section class="intro">
      <h1>SMC scFAIR standardized remap dashboard</h1>
      <p>This dashboard packages the full visualization pass for the 2026-07-04 SMC scFAIR-standardized remap. It keeps the same evidence boundary as the remap itself: strong health-side support, limited disease-side overlap, and no promotion to sample-level metadata authority closure.</p>
      <div class="metrics">{metrics_html}</div>
      <p class="note">Accepted cells remain dominated by the healthy-mainline mappings. Disease-side accepted overlap is still concentrated in <code>disease_all_query_mapped_0127</code> and should be read as partial overlap evidence only.</p>
    </section>

    <h2>Figures</h2>
    <section class="figure-grid">{figures_html}</section>

    <h2>Tables</h2>
    <section class="table-grid">
      <section class="table-card">
        <h3>Best mapping by object</h3>
        {render_table(best_table)}
      </section>
      <section class="table-card">
        <h3>Accepted strategy rows</h3>
        {render_table(accepted_strategies.head(12))}
      </section>
      <section class="table-card">
        <h3>Top SMC samples</h3>
        {render_table(sample_table)}
      </section>
    </section>
  </main>
</body>
</html>
"""
    DASHBOARD_PATH.write_text(html_text, encoding="utf-8")
    return DASHBOARD_PATH


def write_summary(best: pd.DataFrame, matrix: pd.DataFrame, samples: pd.DataFrame, figure_paths: list[Path], dashboard_path: Path) -> tuple[Path, Path]:
    accepted = best.loc[best["accepted"] == True].copy()
    disease_limited = accepted.loc[accepted["candidate_role"].str.contains("disease")].sort_values("target_fraction", ascending=False)
    health_best = accepted.loc[accepted["candidate_role"].eq("health")].sort_values("target_fraction", ascending=False)
    smc = samples.loc[samples["object_label"] == "smc_fullgene"].copy()

    top_dataset = smc.groupby("scfair_dataset_id", dropna=False)["n_cells"].sum().sort_values(ascending=False).head(5)
    top_dataset_lines = [f"- `{sanitize_label(idx)}`: {int(val)} cells" for idx, val in top_dataset.items()]
    accepted_lines = [
        f"- `{row.candidate_object}` / `{row.strategy}`: {int(row.target_cells_matched)}/4339 ({fmt_fraction(row.target_fraction)})"
        for row in matrix.loc[matrix["accepted"] == True].sort_values(["target_fraction", "candidate_object"], ascending=[False, True]).head(10).itertuples(index=False)
    ]

    summary_lines = [
        "# SMC scFAIR standardized visualization summary (2026-07-04)",
        "",
        f"Status: `{STATUS}`",
        "",
        "## Visual takeaways",
        "",
        f"- Health remains dominant: `{health_best.iloc[0]['candidate_object']}` reaches `{int(health_best.iloc[0]['target_cells_matched'])}/4339` target cells.",
        f"- Disease overlap remains limited: `{disease_limited.iloc[0]['candidate_object']}` reaches `{int(disease_limited.iloc[0]['target_cells_matched'])}/4339` target cells.",
        "- The key-strategy heatmap shows that `suffix_to_raw_barcode` succeeds only on the health-side objects, while disease-side support is mostly `dna_barcode` and remains weak.",
        "- The target composition and top-sample plots make the SMC object structure easier to inspect before any stronger downstream interpretation.",
        f"- A single-file dashboard is now available at `{dashboard_path.name}`.",
        "",
        "## Figure set",
        "",
    ]
    for fig in figure_paths:
        summary_lines.append(f"- `{fig.name}`")
    summary_lines += [
        f"- `{dashboard_path.name}`",
        "",
        "## Top accepted strategy signals",
        "",
        *accepted_lines,
        "",
        "## Top SMC datasets",
        "",
        *top_dataset_lines,
        "",
        "## Boundary",
        "",
        "- These figures strengthen the H5AD/scFAIR key-overlap evidence only.",
        "- They do not close the prior `64/64` sample-level metadata authority blocker.",
        "- Rejected no-COVID SMC and branchwise fallback rows still should not be promoted into strong disease mapping claims.",
        "",
    ]
    summary_path = DOCS / "smc_scfair_standardized_visualization_summary_zh_20260704.md"
    summary_path.write_text("\n".join(summary_lines) + "\n", encoding="utf-8")

    status_lines = [
        "# SMC scFAIR standardized visualization status (2026-07-04)",
        "",
        f"- status: `{STATUS}`",
        f"- root: `{ROOT}`",
        f"- script: `{SCRIPT_PATH}`",
        "- Completion proof is the manifest, dashboard, written PNGs, and summary files, not a launch PID.",
        "",
        "## Outputs",
        "",
    ]
    for fig in figure_paths:
        status_lines.append(f"- `{fig}`")
    status_lines += [
        f"- `{dashboard_path}`",
        f"- `{summary_path}`",
        "",
        "## Boundary",
        "",
        "- Visualization stays aligned with the earlier scFAIR-standardized remap boundary: partial disease overlap is not metadata closure.",
        "",
    ]
    status_path = NOTES / "smc_scfair_standardized_visualization_status_zh_20260704.md"
    status_path.write_text("\n".join(status_lines) + "\n", encoding="utf-8")
    return summary_path, status_path


def main() -> None:
    ensure_dirs()
    best = pd.read_csv(BEST_PATH, sep="\t")
    matrix = pd.read_csv(MATRIX_PATH, sep="\t")
    samples = pd.read_csv(SAMPLE_PATH, sep="\t")

    figures = [
        plot_best_mapping(best),
        plot_strategy_heatmap(matrix),
        plot_target_composition(samples),
        plot_disease_focus(best),
        plot_target_top_samples(samples),
    ]
    dashboard_path = write_dashboard(best, matrix, samples, figures)
    summary_path, status_path = write_summary(best, matrix, samples, figures, dashboard_path)

    manifest = {
        "status": STATUS,
        "root": str(ROOT),
        "script": str(SCRIPT_PATH),
        "figure_count": len(figures),
        "figures": [str(path) for path in figures],
        "dashboard": str(dashboard_path),
        "summary": str(summary_path),
        "status_note": str(status_path),
    }
    MANIFEST_PATH.write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(manifest, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
