#!/usr/bin/env python3
"""Build a unified Fig2~Fig5 airway review bundle for 2026-07-07."""

from __future__ import annotations

import csv
import json
import os
import shutil
import subprocess
import sys
import textwrap
from pathlib import Path

import cairosvg
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import pandas as pd
from PIL import Image


EXP_ROOT = Path("/home/h2048/docs/experiments/EXP-20260707-airway-fig2-5-full-panel-review")
INPUTS_DIR = EXP_ROOT / "inputs"
RESULTS_DIR = EXP_ROOT / "results"
RUNTIME_DIR = EXP_ROOT / "runtime"
LOG_DIR = EXP_ROOT / "logs"

COREDATA_DIR = Path("/home/h2048/data/coredata0524")
COREDATA_MANIFEST_JSON = COREDATA_DIR / "reference_manifest.json"
VERIFY_SCRIPT = Path("/home/h2048/script/verify_coredata_cell_annotations.py")

EXACT_BATCH1_DIR = Path("/home/h2048/docs/experiments/airway_exact_panel_execution_batch1_20260629/figures/pdf")
EXACT_BATCH1_PNG_DIR = Path("/home/h2048/docs/experiments/airway_exact_panel_execution_batch1_20260629/figures/png")
FIG2_STAGING_DIR = Path("/home/h2048/docs/experiments/airway_fig_staging_20260611/remote_candidates/fig2")
FIG3_STAGING_DIR = Path("/home/h2048/docs/experiments/airway_fig_staging_20260611/remote_candidates/fig3")
FIG4_STAGING_DIR = Path("/home/h2048/docs/experiments/airway_fig_staging_20260611/remote_candidates/fig4")
FIG5_STAGING_DIR = Path("/home/h2048/docs/experiments/airway_fig_staging_20260611/remote_candidates/fig5")
FIG2EFG_REBUILD_DIR = Path("/home/h2048/data/airway_fig2efg_bounded_canonical_rebuild_20260705/rebuild_outputs_20260705")
VOLCANO_V2_DIR = Path("/home/h2048/data/airway_volcano_recompute_and_provenance_recovery_v2_20260702/canonical_volcano_outputs_20260702/pdf")
MISSING_CARRIER_PDF_DIR = Path("/home/h2048/docs/experiments/airway_missing_carrier_figures_20260627/figures/pdf")
MISSING_CARRIER_PNG_DIR = Path("/home/h2048/docs/experiments/airway_missing_carrier_figures_20260627/figures/png")
FIG5G_EXACT_DIR = Path("/home/h2048/docs/experiments/airway_fig5g_bplasma_exact_lane_rerun_20260629")
FIG5G_IGHE_AUDIT_DIR = Path("/home/h2048/docs/experiments/airway_fig5g_igheplus_state_audit_20260629")
FIG2EFG_STATUS_DOC = Path("/home/h2048/docs/experiments/airway_fig2efg_provenance_or_canonical_rebuild_20260705/docs/fig2efg_status_zh_20260705.md")
FIG5G_STATUS_DOC = FIG5G_EXACT_DIR / "docs/airway_fig5g_bplasma_exact_lane_rerun_status_zh_20260629.md"
PANEL_COMPLETION_DOC = Path("/home/h2048/docs/experiments/airway_all_marked_carrier_completion_20260705/docs/carrier_panel_completion_status_zh_20260705.md")

FIG5G_SCRIPT_ROOT = FIG5G_EXACT_DIR / "script"
FIG5G_RUNTIME_ROOT = RUNTIME_DIR / "fig5g_coredata_review"
FIG5G_RUNTIME_LOG_DIR = LOG_DIR / "fig5g_coredata_review"


def ensure_dirs() -> None:
    for path in [INPUTS_DIR, RESULTS_DIR, RUNTIME_DIR, LOG_DIR, FIG5G_RUNTIME_ROOT, FIG5G_RUNTIME_LOG_DIR]:
        path.mkdir(parents=True, exist_ok=True)


def ts() -> str:
    return "2026-07-07T20:05:00+08:00"


def paired_png_from_same_dir(pdf_path: Path) -> Path | None:
    same_dir = pdf_path.with_suffix(".png")
    if same_dir.exists():
        return same_dir
    if EXACT_BATCH1_DIR in pdf_path.parents:
        alt = EXACT_BATCH1_PNG_DIR / (pdf_path.stem + ".png")
        if alt.exists():
            return alt
    return None


def png_to_pdf(png_path: Path, pdf_path: Path) -> None:
    with Image.open(png_path) as img:
        if img.mode in ("RGBA", "LA"):
            bg = Image.new("RGB", img.size, "white")
            bg.paste(img, mask=img.split()[-1])
            img = bg
        elif img.mode != "RGB":
            img = img.convert("RGB")
        img.save(pdf_path, "PDF", resolution=150.0)


def render_pdf_to_png(pdf_path: Path, png_path: Path) -> None:
    cmd = [
        "gs",
        "-dSAFER",
        "-dBATCH",
        "-dNOPAUSE",
        "-sDEVICE=pngalpha",
        "-r150",
        f"-sOutputFile={png_path}",
        str(pdf_path),
    ]
    subprocess.run(cmd, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)


def render_svg(svg_path: Path, pdf_path: Path, png_path: Path) -> None:
    cairosvg.svg2pdf(url=str(svg_path), write_to=str(pdf_path))
    cairosvg.svg2png(url=str(svg_path), write_to=str(png_path), dpi=150)


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def run_command(command: list[str], env: dict[str, str], log_path: Path) -> tuple[bool, str]:
    proc = subprocess.run(command, capture_output=True, text=True, env=env)
    log_path.write_text(
        "\n".join(
            [
                "COMMAND: " + " ".join(command),
                "",
                "STDOUT:",
                proc.stdout,
                "",
                "STDERR:",
                proc.stderr,
                "",
                f"RETURN_CODE: {proc.returncode}",
            ]
        ),
        encoding="utf-8",
    )
    return proc.returncode == 0, log_path.read_text(encoding="utf-8")


def run_verify_coredata() -> Path:
    log_path = LOG_DIR / "verify_coredata_cell_annotations_20260707.log"
    proc = subprocess.run(
        [sys.executable, str(VERIFY_SCRIPT)],
        capture_output=True,
        text=True,
        env=os.environ.copy(),
    )
    log_path.write_text(
        proc.stdout + "\n\nSTDERR\n------\n" + proc.stderr + f"\nRETURN_CODE={proc.returncode}\n",
        encoding="utf-8",
    )
    return log_path


def run_fig5g_coredata_rerender() -> dict[str, str]:
    FIG5G_RUNTIME_ROOT.mkdir(parents=True, exist_ok=True)
    (FIG5G_RUNTIME_ROOT / "figures" / "pdf").mkdir(parents=True, exist_ok=True)
    (FIG5G_RUNTIME_ROOT / "figures" / "png").mkdir(parents=True, exist_ok=True)
    (FIG5G_RUNTIME_ROOT / "tables").mkdir(parents=True, exist_ok=True)

    env = os.environ.copy()
    env["AIRWAY_FIG5G_BCELL_H5AD"] = str(COREDATA_DIR / "bcell_tissue_comparison_final_fullgene.h5ad")
    env["AIRWAY_FIG5G_RESULT_ROOT"] = str(FIG5G_RUNTIME_ROOT)

    results = {}
    for stem in [
        "generate_fig5_bplasma_gene_umap_strip_20260629.py",
        "generate_fig5_bplasma_deg_volcano_20260629.py",
        "generate_fig5_bplasma_method_panel_20260629.py",
    ]:
        script_path = FIG5G_SCRIPT_ROOT / stem
        log_path = FIG5G_RUNTIME_LOG_DIR / f"{script_path.stem}.log"
        ok, _ = run_command([sys.executable, str(script_path)], env, log_path)
        results[script_path.stem] = "ok" if ok else "failed"
    return results


def build_canonical_manifest() -> Path:
    manifest = json.loads(COREDATA_MANIFEST_JSON.read_text(encoding="utf-8"))
    rows = []
    for item in manifest["inputs"]:
        core_name = {
            "bcell": "bcell_tissue_comparison_final_fullgene.h5ad",
            "tnk": "tnk_tissue_comparison_final_fullgene.h5ad",
            "myeloid": "myeloid_tissue_comparison_final_fullgene.h5ad",
            "epithelial": "epithelial_tissue_comparison_final_fullgene_cleaned_l3refined_20260531.h5ad",
            "stromal_endothelial": "stromal_endothelial_tissue_comparison_final_fullgene.h5ad",
            "stromal_fibroblast": "stromal_fibroblast_tissue_comparison_final_fullgene.h5ad",
            "stromal_smc": "stromal_smc_tissue_comparison_final_fullgene.h5ad",
        }.get(item["lineage_branch"], "")
        rows.append(
            {
                "lineage_branch": item["lineage_branch"],
                "source_h5ad": item["h5ad"],
                "canonical_h5ad": str(COREDATA_DIR / core_name) if core_name else "",
                "l2_source": item["l2_source"],
                "l3_source": item["l3_source"],
                "policy": "canonical_coredata0524",
                "exists": Path(COREDATA_DIR / core_name).exists() if core_name else False,
            }
        )

    rows.extend(
        [
            {
                "lineage_branch": "sctour_7lineage",
                "source_h5ad": "",
                "canonical_h5ad": "",
                "l2_source": "",
                "l3_source": "",
                "policy": "support_exception_keep_noncore",
                "exists": True,
            },
            {
                "lineage_branch": "targeted_ccc",
                "source_h5ad": "",
                "canonical_h5ad": "",
                "l2_source": "",
                "l3_source": "",
                "policy": "support_exception_keep_noncore",
                "exists": True,
            },
        ]
    )
    out_path = INPUTS_DIR / "canonical_h5ad_manifest_20260707.tsv"
    write_tsv(
        out_path,
        rows,
        ["lineage_branch", "source_h5ad", "canonical_h5ad", "l2_source", "l3_source", "policy", "exists"],
    )
    return out_path


def panel_specs() -> list[dict]:
    fig5g_runtime_pdf = FIG5G_RUNTIME_ROOT / "figures" / "pdf"
    fig5g_runtime_png = FIG5G_RUNTIME_ROOT / "figures" / "png"
    fig5g_runtime_tables = FIG5G_RUNTIME_ROOT / "tables"
    fig5g_exact_pdf = FIG5G_EXACT_DIR / "figures" / "pdf"
    fig5g_exact_png = FIG5G_EXACT_DIR / "figures" / "png"
    fig5g_exact_tables = FIG5G_EXACT_DIR / "tables"

    return [
        {
            "panel_id": "Fig2A",
            "figure_group": "Fig2 epithelial",
            "target_status": "final_candidate",
            "claim_layer": "main",
            "object_policy": "coredata0524 epithelial",
            "can_formal_claim": "yes",
            "risk_tags": ["canonicalized_coredata0524"],
            "summary": "L3 UMAP overview.",
            "figures": [{"path": FIG2_STAGING_DIR / "fig2_panelA_epithelial_umap_l3.svg", "role": "primary"}],
            "tables": [],
            "notes": [PANEL_COMPLETION_DOC],
        },
        {
            "panel_id": "Fig2B",
            "figure_group": "Fig2 epithelial",
            "target_status": "final_candidate",
            "claim_layer": "main",
            "object_policy": "coredata0524 epithelial",
            "can_formal_claim": "yes",
            "risk_tags": ["exact_combo_carrier"],
            "summary": "Composition + Ro/e + sample boxplot combo.",
            "figures": [
                {"path": EXACT_BATCH1_DIR / "Fig2B_epithelial_abundance_roe_boxplot_combo.pdf", "role": "primary"},
                {"path": FIG2_STAGING_DIR / "fig2_panelB_epithelial_composition_by_tissue.svg", "role": "support"},
                {"path": FIG2_STAGING_DIR / "fig2_panelC_epithelial_l3_roe.svg", "role": "support"},
            ],
            "tables": [FIG2_STAGING_DIR / "fig2_panelB_epithelial_composition_by_tissue.tsv"],
            "notes": [],
        },
        {
            "panel_id": "Fig2C",
            "figure_group": "Fig2 epithelial",
            "target_status": "final_candidate",
            "claim_layer": "main",
            "object_policy": "coredata0524 epithelial",
            "can_formal_claim": "yes",
            "risk_tags": ["exact_combo_carrier"],
            "summary": "Marker DotPlot + ViolinPlot.",
            "figures": [
                {"path": EXACT_BATCH1_DIR / "Fig2C_epithelial_marker_dotplot_violin.pdf", "role": "primary"},
                {"path": FIG2_STAGING_DIR / "fig2_panelB_representative_gene_evidence_20260613.svg", "role": "support"},
            ],
            "tables": [],
            "notes": [],
        },
        {
            "panel_id": "Fig2D",
            "figure_group": "Fig2 epithelial",
            "target_status": "review_candidate_noncanonical",
            "claim_layer": "review",
            "object_policy": "noncanonical_milo_summary_only",
            "can_formal_claim": "no",
            "risk_tags": ["blocked_true_source_missing", "summary_rebuild_only"],
            "summary": "Milo summary review-only carrier.",
            "figures": [{"path": FIG2_STAGING_DIR / "fig2_panelD_epithelial_milo_summary.svg", "role": "primary"}],
            "tables": [FIG2_STAGING_DIR / "fig2_panelD_epithelial_milo_summary.tsv"],
            "notes": [FIG2EFG_STATUS_DOC],
        },
        {
            "panel_id": "Fig2E",
            "figure_group": "Fig2 epithelial",
            "target_status": "review_candidate_noncanonical",
            "claim_layer": "review",
            "object_policy": "coredata0524 epithelial rebuild plus retained support",
            "can_formal_claim": "no",
            "risk_tags": ["bounded_canonical_rebuild", "no_original_upstream_provenance"],
            "summary": "Basal lane review carrier: rebuild + volcano + module overlap.",
            "figures": [
                {"path": FIG2EFG_REBUILD_DIR / "pdf/Fig2E_all_states_significant.pdf", "role": "primary"},
                {"path": FIG2_STAGING_DIR / "fig2_panel_epithelial_targeted_volcano.png", "role": "support"},
                {"path": FIG2_STAGING_DIR / "fig2_panelE_deg_csfeatures_overlap_top.svg", "role": "support"},
            ],
            "tables": [
                FIG2EFG_REBUILD_DIR / "tables/Fig2E_all_states_significant.tsv",
                FIG2_STAGING_DIR / "fig2_panelE_deg_csfeatures_overlap_top.tsv",
            ],
            "notes": [FIG2EFG_STATUS_DOC],
        },
        {
            "panel_id": "Fig2F",
            "figure_group": "Fig2 epithelial",
            "target_status": "review_candidate_noncanonical",
            "claim_layer": "review",
            "object_policy": "coredata0524 epithelial rebuild plus retained support",
            "can_formal_claim": "no",
            "risk_tags": ["bounded_canonical_rebuild", "no_original_upstream_provenance"],
            "summary": "Secretory/glandular review carrier: rebuild + gene scorecard + overlap support.",
            "figures": [
                {"path": FIG2EFG_REBUILD_DIR / "pdf/Fig2F_all_states_significant.pdf", "role": "primary"},
                {"path": FIG2_STAGING_DIR / "fig2_panelF_epithelial_gene_scorecard.svg", "role": "support"},
                {"path": FIG2_STAGING_DIR / "fig2_panelF_epithelial_overlap_support.svg", "role": "support"},
            ],
            "tables": [
                FIG2EFG_REBUILD_DIR / "tables/Fig2F_all_states_significant.tsv",
                FIG2_STAGING_DIR / "fig2_panelF_epithelial_overlap_support.tsv",
            ],
            "notes": [FIG2EFG_STATUS_DOC],
        },
        {
            "panel_id": "Fig2G",
            "figure_group": "Fig2 epithelial",
            "target_status": "review_candidate_noncanonical",
            "claim_layer": "review",
            "object_policy": "coredata0524 epithelial rebuild plus retained support",
            "can_formal_claim": "no",
            "risk_tags": ["bounded_canonical_rebuild", "no_original_upstream_provenance"],
            "summary": "Ciliated/rare review carrier: rebuild + biology route + CSFeatures support.",
            "figures": [
                {"path": FIG2EFG_REBUILD_DIR / "pdf/Fig2G_all_states_significant.pdf", "role": "primary"},
                {"path": FIG2_STAGING_DIR / "fig2_panelG_epithelial_csfeatures_support.svg", "role": "support"},
                {"path": FIG2_STAGING_DIR / "fig2_panelRoute_epithelial_biology.svg", "role": "support"},
            ],
            "tables": [
                FIG2EFG_REBUILD_DIR / "tables/Fig2G_all_states_significant.tsv",
                FIG2_STAGING_DIR / "fig2_panelG_epithelial_csfeatures_support.tsv",
            ],
            "notes": [FIG2EFG_STATUS_DOC],
        },
        {
            "panel_id": "Fig2H",
            "figure_group": "Fig2 epithelial",
            "target_status": "support_candidate",
            "claim_layer": "support",
            "object_policy": "support integration panel",
            "can_formal_claim": "support_only",
            "risk_tags": ["integration_support"],
            "summary": "Support integration panel.",
            "figures": [{"path": FIG2_STAGING_DIR / "fig2_panelRoute_epithelial_biology.svg", "role": "primary"}],
            "tables": [],
            "notes": [],
        },
        {
            "panel_id": "Fig2I",
            "figure_group": "Fig2 epithelial",
            "target_status": "support_candidate",
            "claim_layer": "support",
            "object_policy": "support exception sctour continuity",
            "can_formal_claim": "support_only",
            "risk_tags": ["sctour_support_exception"],
            "summary": "S2F/S2G continuity support bundle.",
            "figures": [
                {
                    "path": MISSING_CARRIER_PDF_DIR / "S2F_epithelial_percell_continuity_heatmap.pdf",
                    "paired_png": MISSING_CARRIER_PNG_DIR / "S2F_epithelial_percell_continuity_heatmap.png",
                    "role": "primary",
                },
                {
                    "path": MISSING_CARRIER_PDF_DIR / "S2G_epithelial_branch_closing_panel.pdf",
                    "paired_png": MISSING_CARRIER_PNG_DIR / "S2G_epithelial_branch_closing_panel.png",
                    "role": "primary",
                },
            ],
            "tables": [],
            "notes": [],
        },
        {
            "panel_id": "Fig3A",
            "figure_group": "Fig3 stromal",
            "target_status": "final_candidate",
            "claim_layer": "main",
            "object_policy": "coredata0524 stromal sublineages",
            "can_formal_claim": "yes",
            "risk_tags": ["canonicalized_coredata0524"],
            "summary": "Stromal UMAP overview.",
            "figures": [{"path": FIG3_STAGING_DIR / "fig3_panelA_stromal_umap_overview.svg", "role": "primary"}],
            "tables": [],
            "notes": [],
        },
        {
            "panel_id": "Fig3B",
            "figure_group": "Fig3 stromal",
            "target_status": "final_candidate",
            "claim_layer": "main",
            "object_policy": "coredata0524 stromal sublineages",
            "can_formal_claim": "yes",
            "risk_tags": ["exact_combo_carrier"],
            "summary": "Composition + Ro/e + sample boxplot combo.",
            "figures": [
                {"path": EXACT_BATCH1_DIR / "Fig3B_stromal_abundance_roe_boxplot_combo.pdf", "role": "primary"},
                {
                    "path": MISSING_CARRIER_PDF_DIR / "Fig3B_stromal_branch_composition.pdf",
                    "paired_png": MISSING_CARRIER_PNG_DIR / "Fig3B_stromal_branch_composition.png",
                    "role": "support",
                },
            ],
            "tables": [FIG3_STAGING_DIR / "fig3_panelB_stromal_branch_composition.tsv"],
            "notes": [],
        },
        {
            "panel_id": "Fig3C",
            "figure_group": "Fig3 stromal",
            "target_status": "final_candidate",
            "claim_layer": "main",
            "object_policy": "coredata0524 stromal sublineages",
            "can_formal_claim": "yes",
            "risk_tags": ["exact_combo_carrier"],
            "summary": "Stromal-wide marker DotPlot + ViolinPlot.",
            "figures": [
                {"path": EXACT_BATCH1_DIR / "Fig3C_stromal_marker_dotplot_violin.pdf", "role": "primary"},
                {"path": FIG3_STAGING_DIR / "fig3_panelC_stromal_anchor_states.svg", "role": "support"},
            ],
            "tables": [FIG3_STAGING_DIR / "fig3_panelC_stromal_anchor_states.tsv"],
            "notes": [],
        },
        {
            "panel_id": "Fig3D",
            "figure_group": "Fig3 stromal",
            "target_status": "final_candidate",
            "claim_layer": "main",
            "object_policy": "coredata0524 stromal sublineages",
            "can_formal_claim": "yes",
            "risk_tags": ["milo_summary_carrier"],
            "summary": "Stromal Milo summary.",
            "figures": [{"path": FIG3_STAGING_DIR / "fig3_panelB_stromal_milo_summary.svg", "role": "primary"}],
            "tables": [FIG3_STAGING_DIR / "fig3_panelB_stromal_milo_summary.tsv"],
            "notes": [],
        },
        {
            "panel_id": "Fig3E",
            "figure_group": "Fig3 stromal",
            "target_status": "final_candidate",
            "claim_layer": "main",
            "object_policy": "coredata0524 stromal sublineages",
            "can_formal_claim": "yes",
            "risk_tags": ["key_gene_axis_strips"],
            "summary": "Key-gene UMAP strip across endothelial/fibroblast/mural axes.",
            "figures": [
                {"path": FIG3_STAGING_DIR / "fig3_panelD_endothelial_axis.svg", "role": "primary"},
                {"path": FIG3_STAGING_DIR / "fig3_panelE_fibroblast_axis.svg", "role": "primary"},
                {"path": FIG3_STAGING_DIR / "fig3_panelF_mural_neurovascular_axis.svg", "role": "primary"},
            ],
            "tables": [],
            "notes": [],
        },
        {
            "panel_id": "Fig3F",
            "figure_group": "Fig3 stromal",
            "target_status": "final_candidate",
            "claim_layer": "main",
            "object_policy": "canonical volcano rerender",
            "can_formal_claim": "yes",
            "risk_tags": ["canonical_volcano_triplet"],
            "summary": "Canonical volcano triplet.",
            "figures": [
                {"path": EXACT_BATCH1_DIR / "Fig3F_stromal_deg_volcano_nose.pdf", "role": "primary"},
                {"path": EXACT_BATCH1_DIR / "Fig3F_stromal_deg_volcano_respiratory airway.pdf", "role": "primary"},
                {"path": EXACT_BATCH1_DIR / "Fig3F_stromal_deg_volcano_sinus.pdf", "role": "primary"},
            ],
            "tables": [],
            "notes": [],
        },
        {
            "panel_id": "Fig3G",
            "figure_group": "Fig3 stromal",
            "target_status": "support_candidate",
            "claim_layer": "support",
            "object_policy": "support integration panel",
            "can_formal_claim": "support_only",
            "risk_tags": ["integration_support"],
            "summary": "Support integration carrier.",
            "figures": [
                {"path": FIG3_STAGING_DIR / "fig3_panelG_stromal_csfeatures_support.svg", "role": "primary"},
                {"path": FIG3_STAGING_DIR / "fig3_panelG_stromal_gene_anchor_cards.svg", "role": "support"},
            ],
            "tables": [FIG3_STAGING_DIR / "fig3_panelG_stromal_csfeatures_support.tsv"],
            "notes": [],
        },
        {
            "panel_id": "Fig3H",
            "figure_group": "Fig3 stromal",
            "target_status": "support_candidate",
            "claim_layer": "support",
            "object_policy": "support route strip",
            "can_formal_claim": "support_only",
            "risk_tags": ["closing_support_strip"],
            "summary": "Compact closing/support strip.",
            "figures": [{"path": FIG3_STAGING_DIR / "fig3_panelRoute_stromal_biology.svg", "role": "primary"}],
            "tables": [],
            "notes": [],
        },
        {
            "panel_id": "Fig4A",
            "figure_group": "Fig4 myeloid",
            "target_status": "final_candidate",
            "claim_layer": "main",
            "object_policy": "coredata0524 myeloid",
            "can_formal_claim": "yes",
            "risk_tags": ["canonicalized_coredata0524"],
            "summary": "Myeloid UMAP.",
            "figures": [{"path": FIG4_STAGING_DIR / "fig4_panelA_myeloid_umap_l3.svg", "role": "primary"}],
            "tables": [],
            "notes": [],
        },
        {
            "panel_id": "Fig4B",
            "figure_group": "Fig4 myeloid",
            "target_status": "final_candidate",
            "claim_layer": "main",
            "object_policy": "coredata0524 myeloid",
            "can_formal_claim": "yes",
            "risk_tags": ["exact_combo_carrier"],
            "summary": "Composition + Ro/e + sample boxplot combo.",
            "figures": [{"path": EXACT_BATCH1_DIR / "Fig4B_myeloid_abundance_roe_boxplot_combo.pdf", "role": "primary"}],
            "tables": [FIG4_STAGING_DIR / "fig4_panelB_myeloid_branch_composition.tsv"],
            "notes": [],
        },
        {
            "panel_id": "Fig4C",
            "figure_group": "Fig4 myeloid",
            "target_status": "final_candidate",
            "claim_layer": "main",
            "object_policy": "coredata0524 myeloid",
            "can_formal_claim": "yes",
            "risk_tags": ["exact_combo_carrier"],
            "summary": "Marker DotPlot + ViolinPlot.",
            "figures": [
                {"path": EXACT_BATCH1_DIR / "Fig4C_myeloid_marker_dotplot_violin.pdf", "role": "primary"},
                {"path": FIG4_STAGING_DIR / "fig4_panelC_myeloid_anchor_states.svg", "role": "support"},
            ],
            "tables": [FIG4_STAGING_DIR / "fig4_panelC_myeloid_anchor_states.tsv"],
            "notes": [],
        },
        {
            "panel_id": "Fig4D",
            "figure_group": "Fig4 myeloid",
            "target_status": "final_candidate",
            "claim_layer": "main",
            "object_policy": "coredata0524 myeloid",
            "can_formal_claim": "yes",
            "risk_tags": ["milo_summary_carrier"],
            "summary": "Myeloid Milo summary.",
            "figures": [{"path": FIG4_STAGING_DIR / "fig4_panelD_myeloid_milo_summary.svg", "role": "primary"}],
            "tables": [FIG4_STAGING_DIR / "fig4_panelD_myeloid_milo_summary.tsv"],
            "notes": [],
        },
        {
            "panel_id": "Fig4E",
            "figure_group": "Fig4 myeloid",
            "target_status": "final_candidate",
            "claim_layer": "main",
            "object_policy": "coredata0524 myeloid with targeted_lr support exception",
            "can_formal_claim": "yes",
            "risk_tags": ["targeted_lr_support_secondary"],
            "summary": "Key-gene UMAP strip plus retained targeted-LR support copy.",
            "figures": [
                {
                    "path": EXACT_BATCH1_DIR / "Fig4E_myeloid_key_gene_umap_strip.pdf",
                    "paired_png": EXACT_BATCH1_PNG_DIR / "Fig4E_myeloid_key_gene_umap_strip.png",
                    "role": "primary",
                },
                {
                    "path": MISSING_CARRIER_PDF_DIR / "Fig4E_targeted_lr_support.pdf",
                    "paired_png": MISSING_CARRIER_PNG_DIR / "Fig4E_targeted_lr_support.png",
                    "role": "support",
                },
            ],
            "tables": [FIG4_STAGING_DIR / "fig4_panelE_myeloid_ccc_summary.tsv"],
            "notes": [],
        },
        {
            "panel_id": "Fig4F",
            "figure_group": "Fig4 myeloid",
            "target_status": "final_candidate",
            "claim_layer": "main",
            "object_policy": "canonical volcano rerender",
            "can_formal_claim": "yes",
            "risk_tags": ["canonical_volcano_triplet"],
            "summary": "Canonical volcano triplet plus program support.",
            "figures": [
                {"path": EXACT_BATCH1_DIR / "Fig4F_myeloid_deg_volcano_program_support_nose.pdf", "role": "primary"},
                {"path": EXACT_BATCH1_DIR / "Fig4F_myeloid_deg_volcano_program_support_respiratory airway.pdf", "role": "primary"},
                {"path": EXACT_BATCH1_DIR / "Fig4F_myeloid_deg_volcano_program_support_sinus.pdf", "role": "primary"},
                {"path": FIG4_STAGING_DIR / "fig4_panelF_myeloid_csfeatures.svg", "role": "support"},
            ],
            "tables": [FIG4_STAGING_DIR / "fig4_panelF_myeloid_csfeatures.tsv"],
            "notes": [],
        },
        {
            "panel_id": "Fig4G",
            "figure_group": "Fig4 myeloid",
            "target_status": "gated_candidate_not_for_claim",
            "claim_layer": "gated",
            "object_policy": "support exception targeted_ccc",
            "can_formal_claim": "no",
            "risk_tags": ["gated_out_by_design", "targeted_ccc_support_only"],
            "summary": "Targeted communication chord / heatmap.",
            "figures": [{"path": FIG4_STAGING_DIR / "targeted_ccc_cross_lineage_heatmap.png", "role": "primary"}],
            "tables": [FIG4_STAGING_DIR / "cross_lineage_direction_summary.tsv"],
            "notes": [],
        },
        {
            "panel_id": "Fig4H",
            "figure_group": "Fig4 myeloid",
            "target_status": "gated_candidate_not_for_claim",
            "claim_layer": "gated",
            "object_policy": "support exception targeted_ccc",
            "can_formal_claim": "no",
            "risk_tags": ["gated_out_by_design", "targeted_ccc_support_only"],
            "summary": "Targeted LR dotplot style support.",
            "figures": [
                {"path": FIG4_STAGING_DIR / "targeted_ccc_top_L3_pairs.png", "role": "primary"},
                {"path": FIG4_STAGING_DIR / "targeted_ccc_three_axes_bar.png", "role": "support"},
            ],
            "tables": [FIG4_STAGING_DIR / "cross_lineage_pair_summary.tsv"],
            "notes": [],
        },
        {
            "panel_id": "Fig5A",
            "figure_group": "Fig5 adaptive",
            "target_status": "final_candidate",
            "claim_layer": "main",
            "object_policy": "coredata0524 tnk + bcell overview context",
            "can_formal_claim": "yes",
            "risk_tags": ["canonicalized_coredata0524"],
            "summary": "Adaptive overview UMAP.",
            "figures": [{"path": FIG5_STAGING_DIR / "fig5_panelA_adaptive_umap_overview.svg", "role": "primary"}],
            "tables": [],
            "notes": [],
        },
        {
            "panel_id": "Fig5B",
            "figure_group": "Fig5 adaptive",
            "target_status": "final_candidate",
            "claim_layer": "main",
            "object_policy": "coredata0524 tnk",
            "can_formal_claim": "yes",
            "risk_tags": ["exact_combo_carrier"],
            "summary": "T/NK composition + Ro/e + boxplot combo.",
            "figures": [{"path": EXACT_BATCH1_DIR / "Fig5B_tnk_abundance_roe_boxplot_combo.pdf", "role": "primary"}],
            "tables": [],
            "notes": [],
        },
        {
            "panel_id": "Fig5C",
            "figure_group": "Fig5 adaptive",
            "target_status": "final_candidate",
            "claim_layer": "main",
            "object_policy": "coredata0524 bcell",
            "can_formal_claim": "yes",
            "risk_tags": ["exact_combo_carrier"],
            "summary": "B/plasma composition + Ro/e + boxplot combo.",
            "figures": [{"path": EXACT_BATCH1_DIR / "Fig5C_bplasma_abundance_roe_boxplot_combo.pdf", "role": "primary"}],
            "tables": [],
            "notes": [],
        },
        {
            "panel_id": "Fig5D",
            "figure_group": "Fig5 adaptive",
            "target_status": "final_candidate",
            "claim_layer": "main",
            "object_policy": "coredata0524 tnk with heatmap support",
            "can_formal_claim": "yes",
            "risk_tags": ["exact_marker_panel", "heatmap_support_parallel"],
            "summary": "T/NK marker panel plus heatmap-first support.",
            "figures": [
                {"path": EXACT_BATCH1_DIR / "Fig5D_tnk_marker_dotplot_violin.pdf", "role": "primary"},
                {
                    "path": MISSING_CARRIER_PDF_DIR / "Fig5D_tnk_heatmap_first_support.pdf",
                    "paired_png": MISSING_CARRIER_PNG_DIR / "Fig5D_tnk_heatmap_first_support.png",
                    "role": "support",
                },
            ],
            "tables": [],
            "notes": [],
        },
        {
            "panel_id": "Fig5E",
            "figure_group": "Fig5 adaptive",
            "target_status": "final_candidate",
            "claim_layer": "main",
            "object_policy": "coredata0524 bcell with heatmap support",
            "can_formal_claim": "yes",
            "risk_tags": ["exact_marker_panel", "heatmap_support_parallel"],
            "summary": "B/plasma marker panel plus heatmap-first support.",
            "figures": [
                {"path": EXACT_BATCH1_DIR / "Fig5E_bplasma_marker_dotplot_violin.pdf", "role": "primary"},
                {
                    "path": MISSING_CARRIER_PDF_DIR / "Fig5E_bplasma_heatmap_first_support.pdf",
                    "paired_png": MISSING_CARRIER_PNG_DIR / "Fig5E_bplasma_heatmap_first_support.png",
                    "role": "support",
                },
            ],
            "tables": [],
            "notes": [],
        },
        {
            "panel_id": "Fig5F",
            "figure_group": "Fig5 adaptive",
            "target_status": "final_candidate",
            "claim_layer": "main",
            "object_policy": "coredata0524 tnk",
            "can_formal_claim": "yes",
            "risk_tags": ["canonical_volcano_triplet", "milo_gene_combo"],
            "summary": "T/NK Milo + gene UMAP + volcano.",
            "figures": [
                {"path": FIG5_STAGING_DIR / "fig5_panelB_adaptive_milo_summary.svg", "role": "primary"},
                {"path": VOLCANO_V2_DIR / "Fig5F_nose.pdf", "role": "primary"},
                {"path": VOLCANO_V2_DIR / "Fig5F_respiratory_airway.pdf", "role": "primary"},
                {"path": VOLCANO_V2_DIR / "Fig5F_sinus.pdf", "role": "primary"},
                {"path": FIG5_STAGING_DIR / "fig5_panelF_adaptive_gene_anchor_cards.svg", "role": "support"},
            ],
            "tables": [FIG5_STAGING_DIR / "fig5_panelB_adaptive_milo_summary.tsv", FIG5_STAGING_DIR / "fig5_panelF_adaptive_csfeatures.tsv"],
            "notes": [],
        },
        {
            "panel_id": "Fig5G",
            "figure_group": "Fig5 adaptive",
            "target_status": "review_candidate_noncanonical",
            "claim_layer": "review",
            "object_policy": "coredata0524 bcell rerender plus corrected legacy exact lane reference",
            "can_formal_claim": "no",
            "risk_tags": ["coredata_review_rerender", "legacy_bplasma_exact_reference", "high_remap_risk"],
            "summary": "B/plasma Milo + gene UMAP + volcano with corrected exact-lane reference retained.",
            "figures": [
                {"path": fig5g_runtime_pdf / "Fig5G_bplasma_milo_gene_umap_volcano.pdf", "role": "primary"},
                {"path": fig5g_runtime_pdf / "Fig5G_bplasma_gene_umap_strip.pdf", "role": "support"},
                {"path": fig5g_runtime_pdf / "Fig5G_bplasma_deg_volcano_nose.pdf", "role": "support"},
                {"path": fig5g_runtime_pdf / "Fig5G_bplasma_deg_volcano_respiratory_airway.pdf", "role": "support"},
                {"path": fig5g_runtime_pdf / "Fig5G_bplasma_deg_volcano_sinus.pdf", "role": "support"},
                {"path": fig5g_exact_pdf / "Fig5G_bplasma_milo_gene_umap_volcano.pdf", "paired_png": fig5g_exact_png / "Fig5G_bplasma_milo_gene_umap_volcano.png", "role": "support"},
                {"path": fig5g_exact_pdf / "Fig5G_bplasma_method_layer.pdf", "paired_png": fig5g_exact_png / "Fig5G_bplasma_method_layer.png", "role": "support"},
            ],
            "tables": [
                fig5g_runtime_tables / "Fig5G_bplasma_deg_nose_vs_rest.tsv",
                fig5g_runtime_tables / "Fig5G_bplasma_deg_respiratory_airway_vs_rest.tsv",
                fig5g_runtime_tables / "Fig5G_bplasma_deg_sinus_vs_rest.tsv",
                fig5g_exact_tables / "Fig5G_bplasma_deg_nose_vs_rest.tsv",
                fig5g_exact_tables / "Fig5G_bplasma_deg_respiratory_airway_vs_rest.tsv",
                fig5g_exact_tables / "Fig5G_bplasma_deg_sinus_vs_rest.tsv",
            ],
            "notes": [FIG5G_STATUS_DOC, PANEL_COMPLETION_DOC],
        },
        {
            "panel_id": "Fig5H",
            "figure_group": "Fig5 adaptive",
            "target_status": "support_candidate",
            "claim_layer": "support",
            "object_policy": "support integration panel",
            "can_formal_claim": "support_only",
            "risk_tags": ["scenic_hdwgcna_ml_csfeatures_support"],
            "summary": "SCENIC + hdWGCNA + ML + CSFeatures support.",
            "figures": [
                {"path": FIG5_STAGING_DIR / "fig5_panelF_adaptive_csfeatures.svg", "role": "primary"},
                {"path": FIG5_STAGING_DIR / "fig5_panelF_adaptive_gene_anchor_cards.svg", "role": "support"},
            ],
            "tables": [FIG5_STAGING_DIR / "fig5_panelF_adaptive_csfeatures.tsv"],
            "notes": [],
        },
        {
            "panel_id": "Fig5I",
            "figure_group": "Fig5 adaptive",
            "target_status": "support_candidate",
            "claim_layer": "support",
            "object_policy": "support route strip",
            "can_formal_claim": "support_only",
            "risk_tags": ["closing_support_strip"],
            "summary": "Adaptive closing strip / limited trajectory support.",
            "figures": [
                {"path": FIG5_STAGING_DIR / "fig5_panelD_bcell_percell_heatmap.png", "role": "primary"},
                {"path": FIG5_STAGING_DIR / "fig5_panelE_tnk_percell_heatmap.png", "role": "primary"},
                {"path": FIG5_STAGING_DIR / "fig5_panelRoute_adaptive_biology.svg", "role": "support"},
            ],
            "tables": [],
            "notes": [FIG5G_STATUS_DOC],
        },
    ]


def build_panel_contracts(specs: list[dict]) -> Path:
    rows = []
    for spec in specs:
        rows.append(
            {
                "panel_id": spec["panel_id"],
                "figure_group": spec["figure_group"],
                "target_status": spec["target_status"],
                "claim_layer": spec["claim_layer"],
                "object_policy": spec["object_policy"],
                "can_formal_claim": spec["can_formal_claim"],
                "summary": spec["summary"],
                "risk_tags": ";".join(spec["risk_tags"]),
            }
        )
    out_path = INPUTS_DIR / "panel_contracts_fig2_5_20260707.tsv"
    write_tsv(
        out_path,
        rows,
        ["panel_id", "figure_group", "target_status", "claim_layer", "object_policy", "can_formal_claim", "summary", "risk_tags"],
    )
    return out_path


def materialize_figure(entry: dict, panel_dir: Path, panel_id: str, manifest_rows: list[dict], panel_logs: list[str]) -> tuple[list[Path], list[Path]]:
    src = Path(entry["path"])
    pdf_dir = panel_dir / "figures" / "pdf"
    png_dir = panel_dir / "figures" / "png"
    log_copy_dir = panel_dir / "logs" / "source_assets"
    pdf_dir.mkdir(parents=True, exist_ok=True)
    png_dir.mkdir(parents=True, exist_ok=True)
    log_copy_dir.mkdir(parents=True, exist_ok=True)

    if not src.exists():
        panel_logs.append(f"MISSING figure source: {src}")
        manifest_rows.append(
            {
                "panel_id": panel_id,
                "source_kind": "figure",
                "source_role": entry.get("role", "support"),
                "source_path": str(src),
                "output_pdf": "",
                "output_png": "",
                "exists": False,
            }
        )
        return [], []

    out_stem = src.stem
    out_pdf = pdf_dir / f"{out_stem}.pdf"
    out_png = png_dir / f"{out_stem}.png"
    visuals_png = []
    visuals_pdf = []

    suffix = src.suffix.lower()
    if suffix == ".svg":
        shutil.copy2(src, log_copy_dir / src.name)
        render_svg(src, out_pdf, out_png)
        visuals_png.append(out_png)
        visuals_pdf.append(out_pdf)
    elif suffix in {".png", ".jpg", ".jpeg"}:
        shutil.copy2(src, out_png)
        png_to_pdf(out_png, out_pdf)
        visuals_png.append(out_png)
        visuals_pdf.append(out_pdf)
    elif suffix == ".pdf":
        shutil.copy2(src, out_pdf)
        paired_png = Path(entry["paired_png"]) if entry.get("paired_png") else paired_png_from_same_dir(src)
        if paired_png and paired_png.exists():
            shutil.copy2(paired_png, out_png)
        else:
            render_pdf_to_png(out_pdf, out_png)
        visuals_png.append(out_png)
        visuals_pdf.append(out_pdf)
    else:
        panel_logs.append(f"UNSUPPORTED figure source type: {src}")

    manifest_rows.append(
        {
            "panel_id": panel_id,
            "source_kind": "figure",
            "source_role": entry.get("role", "support"),
            "source_path": str(src),
            "output_pdf": str(out_pdf) if out_pdf.exists() else "",
            "output_png": str(out_png) if out_png.exists() else "",
            "exists": True,
        }
    )
    return visuals_png, visuals_pdf


def copy_table(src: Path, panel_dir: Path, panel_id: str, manifest_rows: list[dict], panel_logs: list[str]) -> None:
    tables_dir = panel_dir / "tables"
    tables_dir.mkdir(parents=True, exist_ok=True)
    if not src.exists():
        panel_logs.append(f"MISSING table source: {src}")
        manifest_rows.append(
            {
                "panel_id": panel_id,
                "source_kind": "table",
                "source_role": "reference",
                "source_path": str(src),
                "output_pdf": "",
                "output_png": "",
                "exists": False,
            }
        )
        return
    shutil.copy2(src, tables_dir / src.name)
    manifest_rows.append(
        {
            "panel_id": panel_id,
            "source_kind": "table",
            "source_role": "reference",
            "source_path": str(src),
            "output_pdf": "",
            "output_png": "",
            "exists": True,
        }
    )


def copy_note(src: Path, panel_dir: Path, panel_logs: list[str]) -> None:
    notes_dir = panel_dir / "logs" / "notes"
    notes_dir.mkdir(parents=True, exist_ok=True)
    if src.exists():
        shutil.copy2(src, notes_dir / src.name)
    else:
        panel_logs.append(f"MISSING note source: {src}")


def build_panel_overview(spec: dict, actual_status: str, visuals_png: list[Path], panel_dir: Path) -> tuple[Path, Path]:
    png_out = panel_dir / "figures" / "png" / f"{spec['panel_id']}_panel_overview.png"
    pdf_out = panel_dir / "figures" / "pdf" / f"{spec['panel_id']}_panel_overview.pdf"

    n_show = min(4, len(visuals_png))
    n_cols = 2
    n_rows = 2 if n_show > 2 else 1
    fig = plt.figure(figsize=(12, 8))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.1, 2.9])

    ax_text = fig.add_subplot(gs[0, 0])
    ax_text.axis("off")
    summary_lines = [
        f"{spec['panel_id']} | {spec['figure_group']}",
        f"status: {actual_status}",
        f"claim_layer: {spec['claim_layer']}",
        f"object_policy: {spec['object_policy']}",
        f"claimable: {spec['can_formal_claim']}",
        f"risk: {', '.join(spec['risk_tags'])}",
        spec["summary"],
    ]
    ax_text.text(
        0.01,
        0.98,
        "\n".join(textwrap.fill(line, width=100) for line in summary_lines),
        ha="left",
        va="top",
        fontsize=10,
        family="monospace",
    )

    if n_show == 0:
        ax_gap = fig.add_subplot(gs[1, 0])
        ax_gap.axis("off")
        ax_gap.text(
            0.5,
            0.5,
            "No renderable carrier was available.\nOverview card is the only review asset.",
            ha="center",
            va="center",
            fontsize=16,
            weight="bold",
        )
    else:
        sub = gs[1, 0].subgridspec(n_rows, n_cols)
        for i in range(n_rows * n_cols):
            ax = fig.add_subplot(sub[i // n_cols, i % n_cols])
            ax.axis("off")
            if i < n_show:
                ax.imshow(mpimg.imread(visuals_png[i]))
                ax.set_title(visuals_png[i].stem, fontsize=9)

    fig.tight_layout()
    fig.savefig(png_out, dpi=150, bbox_inches="tight")
    fig.savefig(pdf_out, dpi=150, bbox_inches="tight")
    plt.close(fig)

    if actual_status == "blocked_no_renderable_source":
        shutil.copy2(png_out, panel_dir / "figures" / "png" / "panel_gap_card.png")
        shutil.copy2(pdf_out, panel_dir / "figures" / "pdf" / "panel_gap_card.pdf")
    return png_out, pdf_out


def write_status_md(spec: dict, actual_status: str, panel_dir: Path, renderable_count: int, panel_logs: list[str]) -> None:
    status_path = panel_dir / "status" / "status_zh.md"
    status_path.parent.mkdir(parents=True, exist_ok=True)
    status_path.write_text(
        textwrap.dedent(
            f"""\
            # {spec['panel_id']}

            - 图组: {spec['figure_group']}
            - 目标状态: {spec['target_status']}
            - 实际状态: {actual_status}
            - 层级: {spec['claim_layer']}
            - 对象策略: {spec['object_policy']}
            - 能否支持正式结论: {spec['can_formal_claim']}
            - 风险标签: {", ".join(spec['risk_tags'])}
            - 审看摘要: {spec['summary']}
            - 可渲染 figure 数: {renderable_count}
            - 时间戳: {ts()}

            ## 说明

            - 本 panel 已按统一审看包规则输出到 `figures/pdf` 与 `figures/png`。
            - `tables/` 保存已有源表或本轮复制的摘要表。
            - `logs/notes` 保存外部状态说明或 provenance 备忘。

            ## 本轮备注

            {chr(10).join(f"- {line}" for line in panel_logs) if panel_logs else "- 无额外异常。"}
            """
        ),
        encoding="utf-8",
    )


def build_contact_sheet(card_pngs: list[Path]) -> tuple[Path, Path]:
    thumb_w, thumb_h = 900, 600
    cols = 3
    rows = (len(card_pngs) + cols - 1) // cols
    sheet = Image.new("RGB", (cols * thumb_w, rows * thumb_h), "white")
    for idx, path in enumerate(card_pngs):
        with Image.open(path) as img:
            img = img.convert("RGB")
            img.thumbnail((thumb_w, thumb_h))
            x = (idx % cols) * thumb_w
            y = (idx // cols) * thumb_h
            paste_x = x + (thumb_w - img.width) // 2
            paste_y = y + (thumb_h - img.height) // 2
            sheet.paste(img, (paste_x, paste_y))
    png_path = EXP_ROOT / "all_panels_contact_sheet_20260707.png"
    pdf_path = EXP_ROOT / "all_panels_contact_sheet_20260707.pdf"
    sheet.save(png_path)
    sheet.save(pdf_path, "PDF", resolution=150.0)
    return png_path, pdf_path


def write_closeout(specs: list[dict], status_rows: list[dict], verify_log: Path, fig5g_runs: dict[str, str]) -> Path:
    counts = pd.DataFrame(status_rows)["actual_status"].value_counts().to_dict()
    lines = [
        "# Airway Fig2~Fig5 full panel review closeout",
        "",
        f"- 时间戳: {ts()}",
        f"- verify_coredata log: {verify_log}",
        f"- Fig5G coredata rerender: {fig5g_runs}",
        "",
        "## 状态统计",
        "",
    ]
    for key, value in counts.items():
        lines.append(f"- {key}: {value}")
    lines.extend(
        [
            "",
            "## 交付说明",
            "",
            "- 每个 panel 目录都包含 `figures/pdf`、`figures/png`、`status/status_zh.md`、`tables/`、`logs/`。",
            "- `panel_output_manifest_fig2_5_20260707.tsv` 记录本轮复制/渲染出的 figure 与表来源。",
            "- `panel_status_matrix_fig2_5_20260707.tsv` 用于区分 final/support/review/gated 层。",
            "- Fig5G 同时保留 coredata review rerender 与 corrected legacy exact lane reference。",
        ]
    )
    out_path = EXP_ROOT / "panel_closeout_fig2_5_20260707.md"
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out_path


def main() -> None:
    ensure_dirs()
    verify_log = run_verify_coredata()
    fig5g_runs = run_fig5g_coredata_rerender()
    canonical_manifest = build_canonical_manifest()
    specs = panel_specs()
    panel_contracts = build_panel_contracts(specs)

    manifest_rows: list[dict] = []
    status_rows: list[dict] = []
    card_pngs: list[Path] = []

    for spec in specs:
        panel_dir = RESULTS_DIR / spec["panel_id"]
        for rel in ["figures/pdf", "figures/png", "status", "tables", "logs"]:
            (panel_dir / rel).mkdir(parents=True, exist_ok=True)

        panel_logs = [f"canonical_manifest: {canonical_manifest}", f"panel_contracts: {panel_contracts}"]
        visuals_png: list[Path] = []
        visuals_pdf: list[Path] = []
        for entry in spec["figures"]:
            pngs, pdfs = materialize_figure(entry, panel_dir, spec["panel_id"], manifest_rows, panel_logs)
            visuals_png.extend(pngs)
            visuals_pdf.extend(pdfs)
        for table_path in spec["tables"]:
            copy_table(Path(table_path), panel_dir, spec["panel_id"], manifest_rows, panel_logs)
        for note_path in spec["notes"]:
            copy_note(Path(note_path), panel_dir, panel_logs)

        summary_table = pd.DataFrame(
            [
                {
                    "panel_id": spec["panel_id"],
                    "target_status": spec["target_status"],
                    "claim_layer": spec["claim_layer"],
                    "object_policy": spec["object_policy"],
                    "can_formal_claim": spec["can_formal_claim"],
                    "risk_tags": ";".join(spec["risk_tags"]),
                    "summary": spec["summary"],
                }
            ]
        )
        summary_table.to_csv(panel_dir / "tables" / f"{spec['panel_id']}_source_summary.tsv", sep="\t", index=False)

        actual_status = spec["target_status"] if visuals_png or visuals_pdf else "blocked_no_renderable_source"
        overview_png, overview_pdf = build_panel_overview(spec, actual_status, visuals_png, panel_dir)
        manifest_rows.append(
            {
                "panel_id": spec["panel_id"],
                "source_kind": "overview_card",
                "source_role": "generated",
                "source_path": "",
                "output_pdf": str(overview_pdf),
                "output_png": str(overview_png),
                "exists": True,
            }
        )
        card_pngs.append(overview_png)
        write_status_md(spec, actual_status, panel_dir, len(visuals_png), panel_logs)

        status_rows.append(
            {
                "panel_id": spec["panel_id"],
                "figure_group": spec["figure_group"],
                "target_status": spec["target_status"],
                "actual_status": actual_status,
                "claim_layer": spec["claim_layer"],
                "object_policy": spec["object_policy"],
                "can_formal_claim": spec["can_formal_claim"],
                "risk_tags": ";".join(spec["risk_tags"]),
                "summary": spec["summary"],
                "panel_dir": str(panel_dir),
            }
        )

    build_contact_sheet(card_pngs)
    write_tsv(
        EXP_ROOT / "panel_output_manifest_fig2_5_20260707.tsv",
        manifest_rows,
        ["panel_id", "source_kind", "source_role", "source_path", "output_pdf", "output_png", "exists"],
    )
    write_tsv(
        EXP_ROOT / "panel_status_matrix_fig2_5_20260707.tsv",
        status_rows,
        ["panel_id", "figure_group", "target_status", "actual_status", "claim_layer", "object_policy", "can_formal_claim", "risk_tags", "summary", "panel_dir"],
    )
    write_closeout(specs, status_rows, verify_log, fig5g_runs)


if __name__ == "__main__":
    main()
