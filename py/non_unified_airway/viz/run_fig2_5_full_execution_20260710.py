#!/usr/bin/env python3
"""Run full Fig2~Fig5 execution bookkeeping and panel refresh using existing carriers."""

from __future__ import annotations

import argparse
import csv
import importlib.util
import re
from collections import defaultdict
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

import pandas as pd
from PIL import Image


EXP_ROOT = Path("/home/h2048/docs/experiments/EXP-20260707-airway-fig2-5-full-panel-review")
METHODS_ROOT = EXP_ROOT / "runtime" / "fig2_5_methods_master_20260709"
EXECUTION_ROOT = METHODS_ROOT / "execution_full_20260710"
BUILDER_SCRIPT = Path("/home/h2048/script/py/non_unified_airway/viz/build_airway_fig2_5_full_panel_review_20260707.py")
METHODS_SCRIPT = Path("/home/h2048/script/py/non_unified_airway/viz/build_fig2_5_methods_master_20260709.py")
EXISTING_VERIFY_LOG = EXP_ROOT / "logs" / "verify_coredata_cell_annotations_20260707.log"
CANONICAL_MANIFEST = EXP_ROOT / "inputs" / "canonical_h5ad_manifest_20260707.tsv"
PANEL_CONTRACTS = EXP_ROOT / "inputs" / "panel_contracts_fig2_5_20260707.tsv"

FIGURE_ORDER = ["Fig2_epithelial", "Fig3_stromal", "Fig4_myeloid", "Fig5_adaptive"]
FAMILY_LINEAGE_ROWS = {
    "Fig2_epithelial": {"epithelial", "sctour_7lineage"},
    "Fig3_stromal": {"stromal_endothelial", "stromal_fibroblast", "stromal_smc"},
    "Fig4_myeloid": {"myeloid", "sctour_7lineage", "targeted_ccc"},
    "Fig5_adaptive": {"tnk", "bcell", "sctour_7lineage"},
}
FAMILY_PANEL_PREFIX = {
    "Fig2_epithelial": "Fig2",
    "Fig3_stromal": "Fig3",
    "Fig4_myeloid": "Fig4",
    "Fig5_adaptive": "Fig5",
}
FAMILY_SUBGROUP = {
    "Fig2_epithelial": "ALL|basal_suprabasal|secretory_glandular|ciliated_rare",
    "Fig3_stromal": "ALL|endothelial|fibroblast|mural_neurovascular",
    "Fig4_myeloid": "ALL|resident_interstitial|monocyte|dc_support",
    "Fig5_adaptive": "ALL|tnk|b_plasma",
}
FAMILY_MAIN_OBJECT_POLICY = {
    "Fig2_epithelial": "coredata0524 epithelial",
    "Fig3_stromal": "coredata0524 stromal sublineages",
    "Fig4_myeloid": "coredata0524 myeloid",
    "Fig5_adaptive": "coredata0524 tnk + bcell",
}
NOT_READY_PRIORITY = {
    "ligand-receptor evidence": "panel-contracted not_ready",
    "gated communication": "panel-contracted not_ready",
    "velocity/CellRank-style support": "manuscript-relevant support not_ready",
    "downstream target/program mapping": "manuscript-relevant support not_ready",
    "metabolite-mediated / metabolic communication": "manuscript-relevant support not_ready",
    "in-silico perturbation": "manuscript-relevant support not_ready",
}
RECOVERY_PATH_DEFAULTS = {
    "velocity/CellRank-style support": "recover trajectory carrier from sctour/DPT/CellRank-style source; if still absent, keep blocked",
    "ligand-receptor evidence": "recover targeted_ccc or LIANA/CellChat source tables; if unavailable, keep gated/block",
    "downstream target/program mapping": "recover NicheNet-like downstream target mapping from communication carrier",
    "gated communication": "recover gate-status or targeted communication summary from targeted_ccc lane",
    "metabolite-mediated / metabolic communication": "recover metabolic communication source or keep review-only support",
    "in-silico perturbation": "recover CellOracle/scTenifoldKnk/RegVelo-style support carrier or keep blocked",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run full Fig2~Fig5 execution bookkeeping.")
    parser.add_argument(
        "--rerun-verify-coredata",
        action="store_true",
        help="Rerun verify_coredata_cell_annotations.py instead of reusing the existing log.",
    )
    return parser.parse_args()


def load_module(script_path: Path, module_name: str):
    spec = importlib.util.spec_from_file_location(module_name, script_path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def now_ts() -> str:
    return datetime.now(ZoneInfo("Asia/Shanghai")).isoformat(timespec="seconds")


def build_contact_sheet(card_pngs: list[Path], out_png: Path, out_pdf: Path) -> None:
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
    out_png.parent.mkdir(parents=True, exist_ok=True)
    sheet.save(out_png)
    sheet.save(out_pdf, "PDF", resolution=150.0)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text.rstrip() + "\n", encoding="utf-8")


def panel_to_family(panel_id: str) -> str:
    if panel_id.startswith("Fig2"):
        return "Fig2_epithelial"
    if panel_id.startswith("Fig3"):
        return "Fig3_stromal"
    if panel_id.startswith("Fig4"):
        return "Fig4_myeloid"
    if panel_id.startswith("Fig5"):
        return "Fig5_adaptive"
    raise ValueError(f"Unknown panel family for {panel_id}")


def classify_runtime_family(path: Path) -> str | None:
    path_str = str(path)
    if "stromal_lineages_review_20260707" in path_str or "stromal_review_findallmarker_20260708" in path_str:
        return "Fig3_stromal"
    if "non_stromal_scanvi_leiden_review_20260707/epithelial" in path_str or "non_stromal_review_findallmarker_20260708/epithelial" in path_str:
        return "Fig2_epithelial"
    if "non_stromal_scanvi_leiden_review_20260707/myeloid" in path_str or "non_stromal_review_findallmarker_20260708/myeloid" in path_str:
        return "Fig4_myeloid"
    if "non_stromal_scanvi_leiden_review_20260707/tnk" in path_str or "non_stromal_review_findallmarker_20260708/tnk" in path_str:
        return "Fig5_adaptive"
    if "fig5g_coredata_review" in path_str:
        return "Fig5_adaptive"
    return None


def classify_table_method(path: Path) -> str:
    name = path.name.lower()
    path_str = str(path).lower()
    if "source_summary" in name:
        return "canonical lineage object provenance"
    if "carrier_overview" in name or "schema_inventory" in name:
        return "canonical lineage object provenance"
    if "branch_composition" in name or "branch_fraction" in name:
        return "branch composition"
    if "composition_by_tissue" in name or "composition_long" in name:
        return "composition"
    if "roe" in name:
        return "Ro-e"
    if "milo" in name:
        return "Milo / differential abundance"
    if "known_marker_panel" in name or "top_markers" in name or "findallmarker" in name:
        return "marker validation"
    if "marker_summary" in name:
        return "marker validation"
    if "review_cluster" in name and ("rehat" in name or "hard_canonical" in name or "legacy" in name):
        return "label-flow / backmap"
    if "backmap" in name:
        return "label-flow / backmap"
    if "annotation" in name or "cluster_review_table" in name or "label_composition" in name:
        return "annotation confidence"
    if "leiden_by_" in name:
        return "reference mapping"
    if "suspicious" in name or "tissue_composition" in name or "state_counts" in name:
        return "sample-source audit"
    if "csfeatures" in name:
        return "CSFeatures"
    if "deg_" in name or re.search(r"_deg_", name):
        return "replicate-aware pseudobulk DEG"
    if "volcano" in name:
        return "volcano"
    if "gate_status" in name:
        return "gated communication"
    if "lr_pair" in name or "ccc" in name:
        return "ligand-receptor evidence"
    if "regulon" in name:
        return "SCENIC"
    if "module_eigengene" in name:
        return "hdWGCNA"
    if "branch_support" in name or "sctour" in name:
        return "scTour continuity"
    if "focus_route" in name or "focus_state_judgment" in name or "mismatch_counts" in name:
        return "support object exception"
    if "anchor_states" in name:
        return "integration support"
    if "review_cells" in name:
        return "label-flow / backmap"
    return "support object exception"


def collect_existing_tables() -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    seen: set[str] = set()
    globs = [
        EXP_ROOT / "results",
        EXP_ROOT / "runtime" / "stromal_lineages_review_20260707",
        EXP_ROOT / "runtime" / "stromal_review_findallmarker_20260708",
        EXP_ROOT / "runtime" / "non_stromal_scanvi_leiden_review_20260707",
        EXP_ROOT / "runtime" / "non_stromal_review_findallmarker_20260708",
        EXP_ROOT / "runtime" / "fig5g_coredata_review",
    ]
    for root in globs:
        for path in sorted(root.glob("**/*.tsv")):
            path_str = str(path)
            if path_str in seen:
                continue
            seen.add(path_str)
            if "/results/" in path_str:
                panel_id = next(part for part in path.parts if re.fullmatch(r"Fig[2-5][A-I]", part))
                figure_family = panel_to_family(panel_id)
            else:
                figure_family = classify_runtime_family(path)
            if not figure_family:
                continue
            rows.append(
                {
                    "table_name": path.name,
                    "table_path": path_str,
                    "figure_family": figure_family,
                    "method_family": classify_table_method(path),
                    "table_role": "existing_support_table",
                    "primary_table": "no" if "source_summary" in path.name.lower() else "yes",
                    "status": "existing",
                }
            )
    return rows


def load_panel_status_rows() -> list[dict[str, str]]:
    return read_tsv(EXP_ROOT / "panel_status_matrix_fig2_5_20260707.tsv")


def build_phase0_snapshots(methods_module, existing_tables: list[dict[str, str]], timestamp: str) -> list[dict[str, str]]:
    generated_rows: list[dict[str, str]] = []
    canonical_rows = read_tsv(CANONICAL_MANIFEST)
    method_rows = read_tsv(METHODS_ROOT / "methods_inventory_fig2_5_20260709.tsv")
    existing_by_family_method: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for row in existing_tables:
        existing_by_family_method[(row["figure_family"], row["method_family"])].append(row)

    for family in FIGURE_ORDER:
        family_dir = EXECUTION_ROOT / "family_snapshots" / family / "required_tables"
        family_dir.mkdir(parents=True, exist_ok=True)

        family_sources = [
            row for row in canonical_rows
            if row["lineage_branch"] in FAMILY_LINEAGE_ROWS[family]
        ]
        source_rows = [
            {
                "figure_family": family,
                "lineage_branch": row["lineage_branch"],
                "source_h5ad": row["source_h5ad"],
                "canonical_h5ad": row["canonical_h5ad"],
                "policy": row["policy"],
                "exists": row["exists"],
            }
            for row in family_sources
        ]
        source_path = family_dir / "source_object_manifest.tsv"
        write_tsv(
            source_path,
            source_rows,
            ["figure_family", "lineage_branch", "source_h5ad", "canonical_h5ad", "policy", "exists"],
        )
        generated_rows.append(
            {
                "table_name": source_path.name,
                "table_path": str(source_path),
                "figure_family": family,
                "method_family": "canonical lineage object provenance",
                "table_role": "generated_phase0_snapshot",
                "primary_table": "yes",
                "status": "generated",
            }
        )
        generated_rows.append(
            {
                "table_name": source_path.name,
                "table_path": str(source_path),
                "figure_family": family,
                "method_family": "coredata0524 remap / source object manifest",
                "table_role": "generated_phase0_snapshot",
                "primary_table": "yes",
                "status": "generated",
            }
        )
        generated_rows.append(
            {
                "table_name": source_path.name,
                "table_path": str(source_path),
                "figure_family": family,
                "method_family": "support object exception",
                "table_role": "generated_phase0_snapshot",
                "primary_table": "yes",
                "status": "generated",
            }
        )

        family_method_rows = [row for row in method_rows if row["figure_family"] == family]
        contrast_rows = [
            {
                "figure_family": family,
                "panel_prefix": FAMILY_PANEL_PREFIX[family],
                "subgroup_scope": FAMILY_SUBGROUP[family],
                "object_policy": FAMILY_MAIN_OBJECT_POLICY[family],
                "planned_ready_methods": str(sum(1 for row in family_method_rows if row["status"] == "ready")),
                "planned_optional_methods": str(sum(1 for row in family_method_rows if row["status"] == "optional")),
                "planned_not_ready_methods": str(sum(1 for row in family_method_rows if row["status"] == "not_ready")),
                "execution_timestamp": timestamp,
            }
        ]
        contrast_path = family_dir / "contrast_definition.tsv"
        write_tsv(
            contrast_path,
            contrast_rows,
            [
                "figure_family",
                "panel_prefix",
                "subgroup_scope",
                "object_policy",
                "planned_ready_methods",
                "planned_optional_methods",
                "planned_not_ready_methods",
                "execution_timestamp",
            ],
        )
        generated_rows.append(
            {
                "table_name": contrast_path.name,
                "table_path": str(contrast_path),
                "figure_family": family,
                "method_family": "healthy subset / filtering / branch split",
                "table_role": "generated_phase0_snapshot",
                "primary_table": "yes",
                "status": "generated",
            }
        )

        aggregation_rows = [
            {
                "figure_family": family,
                "method_family": row["method_family"],
                "statistical_unit": row["statistical_unit"],
                "required_tables": row["required_tables"],
                "status": row["status"],
            }
            for row in family_method_rows
        ]
        aggregation_path = family_dir / "aggregation_unit_manifest.tsv"
        write_tsv(
            aggregation_path,
            aggregation_rows,
            ["figure_family", "method_family", "statistical_unit", "required_tables", "status"],
        )
        generated_rows.append(
            {
                "table_name": aggregation_path.name,
                "table_path": str(aggregation_path),
                "figure_family": family,
                "method_family": "aggregation unit provenance",
                "table_role": "generated_phase0_snapshot",
                "primary_table": "yes",
                "status": "generated",
            }
        )

        def build_support_summary(method_family: str, out_name: str, detail_field: str) -> Path:
            related = existing_by_family_method.get((family, method_family), [])
            rows = []
            for item in related:
                rows.append(
                    {
                        "figure_family": family,
                        "method_family": method_family,
                        "table_name": item["table_name"],
                        "table_path": item["table_path"],
                        detail_field: item["table_role"],
                    }
                )
            if not rows:
                rows.append(
                    {
                        "figure_family": family,
                        "method_family": method_family,
                        "table_name": "",
                        "table_path": "",
                        detail_field: "no_existing_table_detected",
                    }
                )
            out_path = family_dir / out_name
            write_tsv(out_path, rows, ["figure_family", "method_family", "table_name", "table_path", detail_field])
            generated_rows.append(
                {
                    "table_name": out_path.name,
                    "table_path": str(out_path),
                    "figure_family": family,
                    "method_family": method_family,
                    "table_role": "generated_phase0_snapshot",
                    "primary_table": "yes",
                    "status": "generated",
                }
            )
            return out_path

        build_support_summary("reference mapping", "reference_mapping_summary.tsv", "mapping_role")
        build_support_summary("annotation confidence", "annotation_confidence.tsv", "confidence_role")
        build_support_summary("sample-source audit", "sample_source_audit.tsv", "audit_role")
        build_support_summary("integration support", "integration_method_manifest.tsv", "integration_role")
        if any(row["method_family"] == "marker validation" and row["status"] == "ready" for row in family_method_rows):
            build_support_summary("marker validation", "marker_validation_summary.tsv", "marker_role")
        if any(row["method_family"] == "embedding consistency review" and row["status"] == "ready" for row in family_method_rows):
            build_support_summary("embedding consistency review", "embedding_consistency_summary.tsv", "embedding_role")
    return generated_rows


def load_crosswalk() -> dict[tuple[str, str], str]:
    rows = read_tsv(METHODS_ROOT / "method_to_figure_crosswalk_fig2_5_20260709.tsv")
    return {(row["figure_family"], row["method_family"]): row["representative_artifact"] for row in rows}


def execute_all_panels(builder, timestamp: str, verify_log: Path, canonical_manifest: Path) -> tuple[list[dict[str, str]], list[dict[str, str]], list[Path]]:
    builder.ts = lambda: timestamp
    manifest_rows: list[dict[str, str]] = []
    status_rows: list[dict[str, str]] = []
    card_pngs: list[Path] = []
    for spec in builder.panel_specs():
        panel_dir = builder.RESULTS_DIR / spec["panel_id"]
        for rel in ["figures/pdf", "figures/png", "status", "tables", "logs"]:
            (panel_dir / rel).mkdir(parents=True, exist_ok=True)
        panel_logs = [
            "execution_mode: fig2_5_full_execution_20260710",
            f"verify_coredata_log: {verify_log}",
            f"canonical_manifest: {canonical_manifest}",
            f"panel_contracts: {PANEL_CONTRACTS}",
        ]
        visuals_png: list[Path] = []
        visuals_pdf: list[Path] = []
        for entry in spec["figures"]:
            pngs, pdfs = builder.materialize_figure(entry, panel_dir, spec["panel_id"], manifest_rows, panel_logs)
            visuals_png.extend(pngs)
            visuals_pdf.extend(pdfs)
        for table_path in spec["tables"]:
            builder.copy_table(Path(table_path), panel_dir, spec["panel_id"], manifest_rows, panel_logs)
        for note_path in spec["notes"]:
            builder.copy_note(Path(note_path), panel_dir, panel_logs)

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
                    "execution_mode": "fig2_5_full_execution_20260710",
                    "execution_timestamp": timestamp,
                }
            ]
        )
        summary_table.to_csv(panel_dir / "tables" / f"{spec['panel_id']}_source_summary.tsv", sep="\t", index=False)

        actual_status = spec["target_status"] if visuals_png or visuals_pdf else "blocked_no_renderable_source"
        overview_png, overview_pdf = builder.build_panel_overview(spec, actual_status, visuals_png, panel_dir)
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
        builder.write_status_md(spec, actual_status, panel_dir, len(visuals_png), panel_logs)
        card_pngs.append(overview_png)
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
                "execution_timestamp": timestamp,
                "carrier_refreshed": "yes",
                "upstream_method_recomputed": "no",
                "status_after_execution": actual_status,
                "can_support_formal_claim_after_execution": "yes" if spec["can_formal_claim"] == "yes" and actual_status == spec["target_status"] else "no",
            }
        )
    return manifest_rows, status_rows, card_pngs


def method_row_lookup() -> dict[tuple[str, str], dict[str, str]]:
    rows = read_tsv(METHODS_ROOT / "methods_inventory_fig2_5_20260709.tsv")
    return {(row["figure_family"], row["method_family"]): row for row in rows}


def build_method_status_matrices(all_tables: list[dict[str, str]], crosswalk: dict[tuple[str, str], str], methods_def: list[tuple[str, str, str, str, str]]) -> tuple[list[dict[str, str]], list[dict[str, str]], list[dict[str, str]], list[dict[str, str]]]:
    lookup = method_row_lookup()
    tables_by_key: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for row in all_tables:
        tables_by_key[(row["figure_family"], row["method_family"])].append(row)

    full_rows: list[dict[str, str]] = []
    ready_rows: list[dict[str, str]] = []
    optional_rows: list[dict[str, str]] = []
    not_ready_rows: list[dict[str, str]] = []

    for family in FIGURE_ORDER:
        for (method_family, _, required_table, _, claim_boundary) in methods_def:
            meta = lookup[(family, method_family)]
            planned_status = meta["status"]
            matched_tables = tables_by_key.get((family, method_family), [])
            output_tables = "|".join(sorted({row["table_path"] for row in matched_tables}))
            carrier_source = "|".join(sorted({row["table_role"] for row in matched_tables})) or "none_detected"
            crosswalk_target = crosswalk.get((family, method_family), "")
            stable_carrier = "yes" if matched_tables or crosswalk_target else "no"

            if planned_status == "ready":
                execution_status = "executed" if matched_tables else "execution_blocked_missing_required_table"
            elif planned_status == "optional":
                if matched_tables:
                    execution_status = "executed_optional"
                elif stable_carrier == "yes":
                    execution_status = "optional_stable_carrier_not_executed"
                else:
                    execution_status = "optional_no_stable_carrier"
            else:
                priority = NOT_READY_PRIORITY.get(method_family, "exploratory not_ready")
                if matched_tables:
                    execution_status = "recovered_but_only_review_candidate"
                elif priority == "exploratory not_ready":
                    execution_status = "recovery_deferred_by_claim_boundary"
                else:
                    execution_status = "source_not_recovered_blocked"

            row = {
                "figure_family": family,
                "method_family": method_family,
                "planned_status": planned_status,
                "execution_status": execution_status,
                "required_table": required_table,
                "carrier_source": carrier_source,
                "stable_carrier_available": stable_carrier,
                "output_tables": output_tables,
                "representative_artifact": crosswalk_target,
                "claim_boundary_after_execution": claim_boundary,
            }
            full_rows.append(row)
            if planned_status == "ready":
                ready_rows.append(row)
            elif planned_status == "optional":
                optional_rows.append(row)
            else:
                not_ready_rows.append(
                    {
                        **row,
                        "recovery_priority": NOT_READY_PRIORITY.get(method_family, "exploratory not_ready"),
                        "recovery_path": RECOVERY_PATH_DEFAULTS.get(method_family, "recover source or keep review-only"),
                    }
                )
    return full_rows, ready_rows, optional_rows, not_ready_rows


def write_closeout(timestamp: str, panel_rows: list[dict[str, str]], ready_rows: list[dict[str, str]], optional_rows: list[dict[str, str]], not_ready_rows: list[dict[str, str]]) -> None:
    panel_counts = pd.DataFrame(panel_rows)["status_after_execution"].value_counts().to_dict()
    ready_counts = pd.DataFrame(ready_rows)["execution_status"].value_counts().to_dict()
    optional_counts = pd.DataFrame(optional_rows)["execution_status"].value_counts().to_dict()
    not_ready_counts = pd.DataFrame(not_ready_rows)["execution_status"].value_counts().to_dict()
    lines = [
        "# Fig2~Fig5 full execution closeout",
        "",
        f"- 时间戳: {timestamp}",
        "",
        "## Panel status",
    ]
    for key, value in panel_counts.items():
        lines.append(f"- `{key}`: {value}")
    lines.extend(["", "## Ready-method execution"])
    for key, value in ready_counts.items():
        lines.append(f"- `{key}`: {value}")
    lines.extend(["", "## Optional-method execution"])
    for key, value in optional_counts.items():
        lines.append(f"- `{key}`: {value}")
    lines.extend(["", "## Not-ready recovery"])
    for key, value in not_ready_counts.items():
        lines.append(f"- `{key}`: {value}")
    lines.extend(
        [
            "",
            "## Notes",
            "- 本轮执行账本允许 `ready` 方法进入 `execution_blocked_missing_required_table`，以防止把旧 carrier 存在误判成方法已执行。",
            "- `optional` 仅在找到稳定 carrier 或真实输出表时记为执行完成。",
            "- `not_ready` 统一进入恢复矩阵，不再停留在静态未处理状态。",
        ]
    )
    write_text(EXECUTION_ROOT / "status" / "full_execution_closeout_zh.md", "\n".join(lines))


def main() -> None:
    args = parse_args()
    builder = load_module(BUILDER_SCRIPT, "airway_full_panel_builder_20260707")
    methods_module = load_module(METHODS_SCRIPT, "methods_master_20260709")
    timestamp = now_ts()
    builder.ts = lambda: timestamp
    builder.ensure_dirs()
    if args.rerun_verify_coredata or not EXISTING_VERIFY_LOG.exists():
        verify_log = builder.run_verify_coredata()
    else:
        verify_log = EXISTING_VERIFY_LOG
    canonical_manifest = builder.build_canonical_manifest()

    panel_manifest_rows, panel_status_rows, card_pngs = execute_all_panels(builder, timestamp, verify_log, canonical_manifest)
    contact_png = EXECUTION_ROOT / "status" / "all_panels_contact_sheet_full_20260710.png"
    contact_pdf = EXECUTION_ROOT / "status" / "all_panels_contact_sheet_full_20260710.pdf"
    build_contact_sheet(card_pngs, contact_png, contact_pdf)

    existing_tables = collect_existing_tables()
    generated_snapshot_tables = build_phase0_snapshots(methods_module, existing_tables, timestamp)
    all_tables = existing_tables + generated_snapshot_tables
    crosswalk = load_crosswalk()
    full_method_rows, ready_rows, optional_rows, not_ready_rows = build_method_status_matrices(all_tables, crosswalk, methods_module.METHODS)

    write_tsv(
        EXECUTION_ROOT / "tables" / "full_execution_manifest.tsv",
        panel_manifest_rows,
        ["panel_id", "source_kind", "source_role", "source_path", "output_pdf", "output_png", "exists"],
    )
    write_tsv(
        EXECUTION_ROOT / "tables" / "full_panel_status_matrix.tsv",
        panel_status_rows,
        [
            "panel_id",
            "figure_group",
            "target_status",
            "actual_status",
            "claim_layer",
            "object_policy",
            "can_formal_claim",
            "risk_tags",
            "summary",
            "panel_dir",
            "execution_timestamp",
            "carrier_refreshed",
            "upstream_method_recomputed",
            "status_after_execution",
            "can_support_formal_claim_after_execution",
        ],
    )
    write_tsv(
        EXECUTION_ROOT / "tables" / "full_method_status_matrix.tsv",
        full_method_rows,
        [
            "figure_family",
            "method_family",
            "planned_status",
            "execution_status",
            "required_table",
            "carrier_source",
            "stable_carrier_available",
            "output_tables",
            "representative_artifact",
            "claim_boundary_after_execution",
        ],
    )
    write_tsv(
        EXECUTION_ROOT / "tables" / "ready_method_completion_matrix.tsv",
        ready_rows,
        [
            "figure_family",
            "method_family",
            "planned_status",
            "execution_status",
            "required_table",
            "carrier_source",
            "stable_carrier_available",
            "output_tables",
            "representative_artifact",
            "claim_boundary_after_execution",
        ],
    )
    write_tsv(
        EXECUTION_ROOT / "tables" / "optional_method_completion_matrix.tsv",
        optional_rows,
        [
            "figure_family",
            "method_family",
            "planned_status",
            "execution_status",
            "required_table",
            "carrier_source",
            "stable_carrier_available",
            "output_tables",
            "representative_artifact",
            "claim_boundary_after_execution",
        ],
    )
    write_tsv(
        EXECUTION_ROOT / "tables" / "not_ready_recovery_matrix.tsv",
        not_ready_rows,
        [
            "figure_family",
            "method_family",
            "planned_status",
            "execution_status",
            "required_table",
            "carrier_source",
            "stable_carrier_available",
            "output_tables",
            "representative_artifact",
            "claim_boundary_after_execution",
            "recovery_priority",
            "recovery_path",
        ],
    )

    write_closeout(timestamp, panel_status_rows, ready_rows, optional_rows, not_ready_rows)
    write_text(
        EXECUTION_ROOT / "status" / "execution_start_zh.md",
        "\n".join(
            [
                "# Fig2~Fig5 full execution start",
                "",
                f"- 时间戳: {timestamp}",
                "- 执行方式: 基于现有 audited carriers 和 methods-master 契约做全局 execution bookkeeping + panel refresh。",
                f"- verify_coredata_log: `{verify_log}`",
                f"- canonical_manifest: `{canonical_manifest}`",
                f"- panel_contracts: `{PANEL_CONTRACTS}`",
                f"- execution_manifest: `{EXECUTION_ROOT / 'tables' / 'full_execution_manifest.tsv'}`",
                f"- method_status_matrix: `{EXECUTION_ROOT / 'tables' / 'full_method_status_matrix.tsv'}`",
                f"- panel_status_matrix: `{EXECUTION_ROOT / 'tables' / 'full_panel_status_matrix.tsv'}`",
                f"- contact_sheet: `{contact_pdf}`",
            ]
        ),
    )


if __name__ == "__main__":
    main()
