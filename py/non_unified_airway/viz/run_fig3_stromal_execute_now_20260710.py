#!/usr/bin/env python3
"""Execute the Fig3 stromal review bundle only, using existing audited carriers."""

from __future__ import annotations

import importlib.util
import argparse
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

import pandas as pd
from PIL import Image


SCRIPT_PATH = Path("/home/h2048/script/py/non_unified_airway/viz/build_airway_fig2_5_full_panel_review_20260707.py")
METHODS_ROOT = Path(
    "/home/h2048/docs/experiments/EXP-20260707-airway-fig2-5-full-panel-review/runtime/fig2_5_methods_master_20260709/Fig3_stromal"
)
EXISTING_VERIFY_LOG = Path(
    "/home/h2048/docs/experiments/EXP-20260707-airway-fig2-5-full-panel-review/logs/verify_coredata_cell_annotations_20260707.log"
)


def load_builder():
    spec = importlib.util.spec_from_file_location("airway_full_panel_builder_20260707", SCRIPT_PATH)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def build_contact_sheet(card_pngs: list[Path], out_png: Path, out_pdf: Path) -> None:
    thumb_w, thumb_h = 900, 600
    cols = 2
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


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Execute Fig3 stromal review bundle only.")
    parser.add_argument(
        "--rerun-verify-coredata",
        action="store_true",
        help="Rerun verify_coredata_cell_annotations.py instead of reusing the existing log.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    builder = load_builder()
    now = datetime.now(ZoneInfo("Asia/Shanghai")).isoformat(timespec="seconds")
    builder.ts = lambda: now

    builder.ensure_dirs()
    if args.rerun_verify_coredata or not EXISTING_VERIFY_LOG.exists():
        verify_log = builder.run_verify_coredata()
    else:
        verify_log = EXISTING_VERIFY_LOG
    canonical_manifest = builder.build_canonical_manifest()
    fig3_specs = [spec for spec in builder.panel_specs() if spec["panel_id"].startswith("Fig3")]

    manifest_rows: list[dict] = []
    status_rows: list[dict] = []
    card_pngs: list[Path] = []

    for spec in fig3_specs:
        panel_dir = builder.RESULTS_DIR / spec["panel_id"]
        for rel in ["figures/pdf", "figures/png", "status", "tables", "logs"]:
            (panel_dir / rel).mkdir(parents=True, exist_ok=True)

        panel_logs = [
            f"execution_mode: fig3_stromal_only_execute_now_20260710",
            f"verify_coredata_log: {verify_log}",
            f"canonical_manifest: {canonical_manifest}",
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
                    "execution_mode": "fig3_stromal_only_execute_now_20260710",
                    "execution_timestamp": now,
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
        card_pngs.append(overview_png)
        builder.write_status_md(spec, actual_status, panel_dir, len(visuals_png), panel_logs)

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
                "execution_timestamp": now,
            }
        )

    execution_root = METHODS_ROOT / "execution_20260710"
    status_dir = execution_root / "status"
    table_dir = execution_root / "tables"
    status_dir.mkdir(parents=True, exist_ok=True)
    table_dir.mkdir(parents=True, exist_ok=True)

    builder.write_tsv(
        table_dir / "fig3_panel_output_manifest_20260710.tsv",
        manifest_rows,
        ["panel_id", "source_kind", "source_role", "source_path", "output_pdf", "output_png", "exists"],
    )
    builder.write_tsv(
        table_dir / "fig3_panel_status_matrix_20260710.tsv",
        status_rows,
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
        ],
    )

    contact_png = status_dir / "fig3_all_panels_contact_sheet_20260710.png"
    contact_pdf = status_dir / "fig3_all_panels_contact_sheet_20260710.pdf"
    build_contact_sheet(card_pngs, contact_png, contact_pdf)

    (status_dir / "fig3_execution_start_zh.md").write_text(
        "\n".join(
            [
                "# Fig3 stromal execute-now start",
                "",
                f"- 时间戳: {now}",
                "- 执行范围: `Fig3A~Fig3H`",
                "- 执行方式: 基于已审核 carrier 的定向重建，不触发全量 Fig2~Fig5 refresh。",
                f"- verify_coredata_log: `{verify_log}`",
                f"- canonical_manifest: `{canonical_manifest}`",
                f"- panel_output_manifest: `{table_dir / 'fig3_panel_output_manifest_20260710.tsv'}`",
                f"- panel_status_matrix: `{table_dir / 'fig3_panel_status_matrix_20260710.tsv'}`",
                f"- contact_sheet: `{contact_pdf}`",
            ]
        )
        + "\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
