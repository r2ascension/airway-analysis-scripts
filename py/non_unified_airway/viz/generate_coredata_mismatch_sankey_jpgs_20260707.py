#!/usr/bin/env python3
"""Generate Sankey-style JPGs for coredata mismatch mappings."""

from __future__ import annotations

from pathlib import Path
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path as MplPath
import pandas as pd


BASE = Path("/home/h2048/docs/experiments/EXP-20260707-airway-fig2-5-full-panel-review/runtime/coredata_mismatch_details_20260707")
OUT = BASE / "visuals_sankey_jpg_20260707"
OUT.mkdir(parents=True, exist_ok=True)
ALL_LEVEL_OUT = OUT / "all_levels_tissue_source_core_20260707"
ALL_LEVEL_OUT.mkdir(parents=True, exist_ok=True)

PALETTE = [
    "#4c78a8", "#f58518", "#54a24b", "#e45756", "#72b7b2",
    "#b279a2", "#ff9da6", "#9d755d", "#bab0ab", "#2f4b7c",
]


def short(text: str, width: int = 22) -> str:
    return "\n".join(textwrap.wrap(str(text), width=width, break_long_words=False))


def load_patterns(lineage: str) -> pd.DataFrame:
    return pd.read_csv(BASE / lineage / f"{lineage}_mismatch_patterns.tsv", sep="\t")


def load_details(lineage: str) -> pd.DataFrame:
    return pd.read_csv(BASE / lineage / f"{lineage}_mismatch_details.tsv", sep="\t")


def flow_patch(ax, x0, x1, y0_lo, y0_hi, y1_lo, y1_hi, color, alpha=0.75):
    c = 0.22 * (x1 - x0)
    verts = [
        (x0, y0_hi),
        (x0 + c, y0_hi),
        (x1 - c, y1_hi),
        (x1, y1_hi),
        (x1, y1_lo),
        (x1 - c, y1_lo),
        (x0 + c, y0_lo),
        (x0, y0_lo),
        (x0, y0_hi),
    ]
    codes = [
        MplPath.MOVETO,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.LINETO,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CLOSEPOLY,
    ]
    ax.add_patch(PathPatch(MplPath(verts, codes), facecolor=color, edgecolor="none", alpha=alpha))


def sankey_from_patterns(df: pd.DataFrame, src_col: str, dst_col: str, title: str, out_name: str, top_n: int = 8):
    df = df.head(top_n).copy()
    df[src_col] = df[src_col].astype(str)
    df[dst_col] = df[dst_col].astype(str)

    left_totals = df.groupby(src_col)["n_cells"].sum().sort_values(ascending=False)
    right_totals = df.groupby(dst_col)["n_cells"].sum().sort_values(ascending=False)
    total = float(df["n_cells"].sum())
    pad = total * 0.025

    left_pos = {}
    y = 0.0
    for label, value in left_totals.items():
        left_pos[label] = [y, y + value]
        y += value + pad
    left_height = y - pad if len(left_totals) else 1.0

    right_pos = {}
    y = 0.0
    for label, value in right_totals.items():
        right_pos[label] = [y, y + value]
        y += value + pad
    right_height = y - pad if len(right_totals) else 1.0

    H = max(left_height, right_height, 1.0)
    scale = 1.0 / H
    left_pos = {k: [v[0] * scale, v[1] * scale] for k, v in left_pos.items()}
    right_pos = {k: [v[0] * scale, v[1] * scale] for k, v in right_pos.items()}
    df["scaled"] = df["n_cells"] / H

    left_cursor = {k: v[0] for k, v in left_pos.items()}
    right_cursor = {k: v[0] for k, v in right_pos.items()}

    fig, ax = plt.subplots(figsize=(12.5, 8.5))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    x_left0, x_left1 = 0.08, 0.18
    x_right0, x_right1 = 0.82, 0.92
    x_flow0, x_flow1 = x_left1, x_right0

    # side blocks
    for label, (y0, y1) in left_pos.items():
        ax.add_patch(Rectangle((x_left0, y0), x_left1 - x_left0, y1 - y0, facecolor="#dce6f2", edgecolor="white"))
        ax.text(x_left0 - 0.01, (y0 + y1) / 2, short(label), ha="right", va="center", fontsize=9)
        ax.text(x_left0, y1 + 0.005, f"{int(round((y1-y0)*H)):,}", ha="left", va="bottom", fontsize=8, color="#4a4a4a")

    for label, (y0, y1) in right_pos.items():
        ax.add_patch(Rectangle((x_right0, y0), x_right1 - x_right0, y1 - y0, facecolor="#f7dfd6", edgecolor="white"))
        ax.text(x_right1 + 0.01, (y0 + y1) / 2, short(label), ha="left", va="center", fontsize=9)
        ax.text(x_right1, y1 + 0.005, f"{int(round((y1-y0)*H)):,}", ha="right", va="bottom", fontsize=8, color="#4a4a4a")

    for i, row in df.iterrows():
        src = row[src_col]
        dst = row[dst_col]
        h = row["scaled"]
        ly0 = left_cursor[src]
        ly1 = ly0 + h
        ry0 = right_cursor[dst]
        ry1 = ry0 + h
        color = PALETTE[i % len(PALETTE)]
        flow_patch(ax, x_flow0, x_flow1, ly0, ly1, ry0, ry1, color=color)
        left_cursor[src] = ly1
        right_cursor[dst] = ry1

    ax.text(0.5, 1.03, title, ha="center", va="bottom", fontsize=16, weight="bold")
    ax.text(0.5, 0.995, "source labels on the left, coredata labels on the right", ha="center", va="top", fontsize=10, color="#666666")
    fig.tight_layout()
    out_path = OUT / out_name
    fig.savefig(out_path, dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out_path


def multilayer_sankey_from_grouped(
    df: pd.DataFrame,
    cols: list[str],
    title: str,
    out_name: str,
    top_n: int = 12,
    subtitle: str | None = None,
):
    df = df.copy()
    for col in cols:
        df[col] = df[col].astype(str)
    df = df.sort_values("n_cells", ascending=False).head(top_n).reset_index(drop=True)

    totals_per_stage = []
    pos_per_stage = []
    H = 1.0
    for col in cols:
        totals = df.groupby(col)["n_cells"].sum().sort_values(ascending=False)
        totals_per_stage.append(totals)
        stage_total = totals.sum()
        H = max(H, float(stage_total))

    pad = H * 0.03
    for totals in totals_per_stage:
        pos = {}
        y = 0.0
        for label, value in totals.items():
            pos[label] = [y, y + value]
            y += value + pad
        stage_height = y - pad if len(totals) else 1.0
        scale = 1.0 / max(stage_height, 1.0)
        pos = {k: [v[0] * scale, v[1] * scale] for k, v in pos.items()}
        pos_per_stage.append(pos)

    stage_cursors = [{k: v[0] for k, v in pos.items()} for pos in pos_per_stage]
    stage_totals_scaled = []
    for totals, pos in zip(totals_per_stage, pos_per_stage):
        denom = max((max(v[1] for v in pos.values()) if pos else 1.0), 1.0)
        stage_totals_scaled.append(denom)

    fig, ax = plt.subplots(figsize=(14, 9))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    xs = [0.08, 0.44, 0.80] if len(cols) == 3 else [0.08 + i * (0.74 / (len(cols) - 1)) for i in range(len(cols))]
    box_w = 0.10

    left_colors = ["#dce6f2", "#efe3f8", "#f7dfd6", "#dfeedd"]
    for stage_idx, (col, pos) in enumerate(zip(cols, pos_per_stage)):
        x0 = xs[stage_idx]
        for label, (y0, y1) in pos.items():
            ax.add_patch(Rectangle((x0, y0), box_w, y1 - y0, facecolor=left_colors[stage_idx % len(left_colors)], edgecolor="white"))
            if stage_idx == 0:
                ax.text(x0 - 0.012, (y0 + y1) / 2, short(label, 18), ha="right", va="center", fontsize=8.5)
            elif stage_idx == len(cols) - 1:
                ax.text(x0 + box_w + 0.012, (y0 + y1) / 2, short(label, 18), ha="left", va="center", fontsize=8.5)
            else:
                ax.text(x0 + box_w / 2, y1 + 0.008, short(label, 18), ha="center", va="bottom", fontsize=8.5)

    stage_names = [c.replace("_", " ") for c in cols]
    for x, name in zip(xs, stage_names):
        ax.text(x + box_w / 2, 1.02, name, ha="center", va="bottom", fontsize=10, color="#555555")

    # Draw segment-by-segment between adjacent columns.
    for row_idx, row in df.iterrows():
        color = PALETTE[row_idx % len(PALETTE)]
        heights = []
        for stage_idx, col in enumerate(cols):
            pos = pos_per_stage[stage_idx]
            cursor = stage_cursors[stage_idx]
            denom = max((max(v[1] for v in pos.values()) if pos else 1.0), 1.0)
            h = row["n_cells"] / (H + pad * 4)
            heights.append(h)
        band_h = min(heights)

        seg_bounds = []
        for stage_idx, col in enumerate(cols):
            cursor = stage_cursors[stage_idx]
            y0 = cursor[row[col]]
            y1 = y0 + band_h
            stage_cursors[stage_idx][row[col]] = y1
            seg_bounds.append((y0, y1))

        for stage_idx in range(len(cols) - 1):
            x0 = xs[stage_idx] + box_w
            x1 = xs[stage_idx + 1]
            flow_patch(ax, x0, x1, seg_bounds[stage_idx][0], seg_bounds[stage_idx][1], seg_bounds[stage_idx + 1][0], seg_bounds[stage_idx + 1][1], color=color, alpha=0.68)

    ax.text(0.5, 1.07, title, ha="center", va="bottom", fontsize=16, weight="bold")
    if subtitle:
        ax.text(0.5, 1.035, subtitle, ha="center", va="top", fontsize=10, color="#666666")

    out_path = OUT / out_name
    fig.savefig(out_path, dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out_path


def plot_summary_sankey():
    df = pd.read_csv(BASE / "coredata_mismatch_summary_by_lineage_20260707.tsv", sep="\t")
    rows = []
    for _, row in df.iterrows():
        if row["n_l3_mismatch"] > 0:
            rows.append({
                "src": row["lineage"],
                "dst": f"L3 mismatch ({int(row['n_l3_mismatch']):,})",
                "n_cells": int(row["n_l3_mismatch"]),
            })
    sdf = pd.DataFrame(rows).sort_values("n_cells", ascending=False)
    return sankey_from_patterns(
        sdf,
        src_col="src",
        dst_col="dst",
        title="Mismatch burden across lineages (L3-focused)",
        out_name="01_lineage_mismatch_burden_sankey.jpg",
        top_n=len(sdf),
    )


def zero_card(title: str, body: str, out_path: Path):
    fig, ax = plt.subplots(figsize=(10, 5.8))
    ax.axis("off")
    ax.text(0.5, 0.72, title, ha="center", va="center", fontsize=18, weight="bold")
    ax.text(0.5, 0.42, body, ha="center", va="center", fontsize=13, color="#444444")
    fig.savefig(out_path, dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out_path


def grouped_triplets(lineage: str, src_col: str, dst_col: str, tissue_col: str = "source_tissue") -> pd.DataFrame:
    df = load_details(lineage)
    return (
        df.groupby([tissue_col, src_col, dst_col], dropna=False)
        .size()
        .rename("n_cells")
        .reset_index()
        .sort_values("n_cells", ascending=False)
    )


def export_all_levels():
    summary = pd.read_csv(BASE / "coredata_mismatch_summary_by_lineage_20260707.tsv", sep="\t")
    lineage_rows = summary.to_dict("records")
    outputs = []

    level_specs = {
        "L2": {
            "flag": "is_l2_mismatch",
            "src": "source_l2",
            "dst": "core_l2_compare",
            "count": "n_l2_mismatch",
        },
        "L3": {
            "flag": "is_l3_mismatch",
            "src": "source_l3",
            "dst": "core_l3_compare",
            "count": "n_l3_mismatch",
        },
    }

    for row in lineage_rows:
        lineage = row["lineage"]
        details = load_details(lineage)
        for level, cfg in level_specs.items():
            out_name = f"{lineage}_{level}_tissue_source_core.jpg"
            out_path = ALL_LEVEL_OUT / out_name
            count = int(row[cfg["count"]])
            if count == 0:
                outputs.append(
                    zero_card(
                        title=f"{lineage} {level}",
                        body=f"No {level} mismatch detected\nunder the current compare columns.",
                        out_path=out_path,
                    )
                )
                continue

            keep_cols = ["source_tissue", cfg["src"], cfg["dst"], cfg["flag"]]
            keep_cols = [c for c in keep_cols if c in details.columns]
            use = details[keep_cols].copy()
            use = use[use[cfg["flag"]].fillna(False)]
            grouped = (
                use.groupby(["source_tissue", cfg["src"], cfg["dst"]], dropna=False)
                .size()
                .rename("n_cells")
                .reset_index()
                .sort_values("n_cells", ascending=False)
            )
            outputs.append(
                multilayer_sankey_from_grouped(
                    grouped,
                    cols=["source_tissue", cfg["src"], cfg["dst"]],
                    title=f"{lineage} {level} mismatch with tissue source",
                    subtitle="tissue -> source label -> coredata label",
                    out_name=str(Path("all_levels_tissue_source_core_20260707") / out_name),
                    top_n=12,
                )
            )

    readme = ALL_LEVEL_OUT / "README_all_levels_tissue_source_core_20260707.md"
    readme.write_text("\n".join(f"- {p.name}" for p in outputs) + "\n", encoding="utf-8")
    return outputs


def main():
    outputs = []
    outputs.append(plot_summary_sankey())

    tnk = load_patterns("tnk")
    tnk = tnk[tnk["level"] == "L3"][["source_l3", "core_l3_compare", "n_cells"]].copy()
    outputs.append(
        sankey_from_patterns(
            tnk,
            src_col="source_l3",
            dst_col="core_l3_compare",
            title="TNK top mismatch flows",
            out_name="02_tnk_top_mismatch_sankey.jpg",
            top_n=8,
        )
    )

    myeloid = load_patterns("myeloid")
    myeloid = myeloid[myeloid["level"] == "L2"][["source_l2", "core_l2_compare", "n_cells"]].copy()
    outputs.append(
        sankey_from_patterns(
            myeloid,
            src_col="source_l2",
            dst_col="core_l2_compare",
            title="Myeloid top mismatch flows (L2)",
            out_name="03_myeloid_top_mismatch_sankey.jpg",
            top_n=8,
        )
    )

    epi = pd.read_csv(BASE / "epithelial" / "epithelial_mismatch_details.tsv", sep="\t")
    epi_cur = (
        epi[["source_l3", "core_cell_type_L3_curated"]]
        .value_counts()
        .rename("n_cells")
        .reset_index()
    )
    outputs.append(
        sankey_from_patterns(
            epi_cur,
            src_col="source_l3",
            dst_col="core_cell_type_L3_curated",
            title="Epithelial mismatch flows against L3_curated",
            out_name="04_epithelial_curated_sankey.jpg",
            top_n=8,
        )
    )

    stromal_blocks = [
        ("stromal_fibroblast", "Fibroblast"),
        ("stromal_smc", "SMC / Pericyte"),
        ("stromal_endothelial", "Endothelial"),
    ]
    fig, axes = plt.subplots(3, 1, figsize=(13, 16))
    for ax, (lineage, pretty) in zip(axes, stromal_blocks):
        df = load_patterns(lineage)
        df = df[df["level"] == "L3"].head(6).copy()
        src_col, dst_col = "source_l3", "core_l3_compare"
        left_totals = df.groupby(src_col)["n_cells"].sum().sort_values(ascending=False)
        right_totals = df.groupby(dst_col)["n_cells"].sum().sort_values(ascending=False)
        total = float(df["n_cells"].sum())
        pad = total * 0.03
        left_pos = {}
        y = 0.0
        for label, value in left_totals.items():
            left_pos[label] = [y, y + value]
            y += value + pad
        right_pos = {}
        y = 0.0
        for label, value in right_totals.items():
            right_pos[label] = [y, y + value]
            y += value + pad
        H = max((max(v[1] for v in left_pos.values()) if left_pos else 1.0), (max(v[1] for v in right_pos.values()) if right_pos else 1.0))
        scale = 1.0 / H
        left_pos = {k: [v[0] * scale, v[1] * scale] for k, v in left_pos.items()}
        right_pos = {k: [v[0] * scale, v[1] * scale] for k, v in right_pos.items()}
        df["scaled"] = df["n_cells"] / H
        left_cursor = {k: v[0] for k, v in left_pos.items()}
        right_cursor = {k: v[0] for k, v in right_pos.items()}
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.axis("off")
        for label, (y0, y1) in left_pos.items():
            ax.add_patch(Rectangle((0.07, y0), 0.09, y1 - y0, facecolor="#dce6f2", edgecolor="white"))
            ax.text(0.06, (y0 + y1) / 2, short(label, 18), ha="right", va="center", fontsize=8)
        for label, (y0, y1) in right_pos.items():
            ax.add_patch(Rectangle((0.84, y0), 0.09, y1 - y0, facecolor="#f7dfd6", edgecolor="white"))
            ax.text(0.94, (y0 + y1) / 2, short(label, 18), ha="left", va="center", fontsize=8)
        for i, row in df.iterrows():
            h = row["scaled"]
            ly0 = left_cursor[row[src_col]]
            ly1 = ly0 + h
            ry0 = right_cursor[row[dst_col]]
            ry1 = ry0 + h
            flow_patch(ax, 0.16, 0.84, ly0, ly1, ry0, ry1, PALETTE[i % len(PALETTE)], alpha=0.78)
            left_cursor[row[src_col]] = ly1
            right_cursor[row[dst_col]] = ry1
        ax.text(0.5, 1.02, pretty, ha="center", va="bottom", fontsize=13, weight="bold")
    fig.suptitle("Higher-risk stromal reassignment Sankey panels", fontsize=17, weight="bold", y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.985])
    stromal_path = OUT / "05_stromal_high_risk_sankey_triptych.jpg"
    fig.savefig(stromal_path, dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    outputs.append(stromal_path)

    tnk_triplets = grouped_triplets("tnk", "source_l3", "core_l3_compare")
    outputs.append(
        multilayer_sankey_from_grouped(
            tnk_triplets,
            cols=["source_tissue", "source_l3", "core_l3_compare"],
            title="TNK mismatch with tissue source",
            subtitle="tissue -> source label -> coredata label",
            out_name="06_tnk_tissue_source_core_sankey.jpg",
            top_n=10,
        )
    )

    myeloid_triplets = grouped_triplets("myeloid", "source_l2", "core_l2_compare")
    outputs.append(
        multilayer_sankey_from_grouped(
            myeloid_triplets,
            cols=["source_tissue", "source_l2", "core_l2_compare"],
            title="Myeloid mismatch with tissue source",
            subtitle="tissue -> source label -> coredata label",
            out_name="07_myeloid_tissue_source_core_sankey.jpg",
            top_n=10,
        )
    )

    epi = load_details("epithelial")
    epi_triplets = (
        epi.groupby(["source_tissue", "source_l3", "core_cell_type_L3_curated"], dropna=False)
        .size()
        .rename("n_cells")
        .reset_index()
        .sort_values("n_cells", ascending=False)
    )
    outputs.append(
        multilayer_sankey_from_grouped(
            epi_triplets,
            cols=["source_tissue", "source_l3", "core_cell_type_L3_curated"],
            title="Epithelial curated mismatch with tissue source",
            subtitle="tissue -> source L3 -> coredata L3_curated",
            out_name="08_epithelial_tissue_curated_sankey.jpg",
            top_n=10,
        )
    )

    fibro_triplets = grouped_triplets("stromal_fibroblast", "source_l3", "core_l3_compare")
    outputs.append(
        multilayer_sankey_from_grouped(
            fibro_triplets,
            cols=["source_tissue", "source_l3", "core_l3_compare"],
            title="Fibroblast mismatch with tissue source",
            subtitle="tissue -> source L3 -> coredata L3",
            out_name="09_fibroblast_tissue_source_core_sankey.jpg",
            top_n=10,
        )
    )
    outputs.extend(export_all_levels())

    (OUT / "README_visuals_sankey_jpg_20260707.md").write_text(
        "\n".join(f"- {p.name}" for p in outputs) + "\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
