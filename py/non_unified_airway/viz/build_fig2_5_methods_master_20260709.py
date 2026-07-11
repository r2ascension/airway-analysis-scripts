from __future__ import annotations

import csv
from pathlib import Path
from typing import Dict, Iterable, List


EXP_ROOT = Path(
    "/home/h2048/docs/experiments/EXP-20260707-airway-fig2-5-full-panel-review"
)
RUNTIME_ROOT = EXP_ROOT / "runtime" / "fig2_5_methods_master_20260709"
PANEL_MANIFEST = EXP_ROOT / "panel_output_manifest_fig2_5_20260707.tsv"
PANEL_STATUS = EXP_ROOT / "panel_status_matrix_fig2_5_20260707.tsv"

FIGURE_FAMILIES = {
    "Fig2_epithelial": {
        "subgroup_scope": "ALL|basal_suprabasal|secretory_glandular|ciliated_rare",
        "phase": "plan_only",
        "method_status": {
            "canonical lineage object provenance": "ready",
            "coredata0524 remap / source object manifest": "ready",
            "healthy subset / filtering / branch split": "ready",
            "aggregation unit provenance": "ready",
            "support object exception": "ready",
            "reference mapping": "ready",
            "annotation confidence": "ready",
            "old-to-new hat bridge": "optional",
            "label-flow / backmap": "optional",
            "marker validation": "ready",
            "sample-source audit": "ready",
            "integration support": "ready",
            "batch-correction QC": "optional",
            "embedding consistency review": "ready",
            "composition": "ready",
            "Ro-e": "ready",
            "dominant tissue fraction": "optional",
            "sample-level abundance statistics": "ready",
            "sample boxplot": "ready",
            "branch composition": "optional",
            "Milo / differential abundance": "ready",
            "Bayesian compositional DA": "optional",
            "marker DotPlot": "ready",
            "ViolinPlot": "ready",
            "marker heatmap / marker-route": "ready",
            "key-gene UMAP strip": "ready",
            "replicate-aware pseudobulk DEG": "ready",
            "volcano": "ready",
            "rare-state / outlier-state review": "ready",
            "DEG-based ORA / OFA": "ready",
            "Ranked-list GSEA / FGSEA": "optional",
            "Cell/sample-level pathway scoring": "optional",
            "PROGENy pathway activity": "optional",
            "EnrichIt": "optional",
            "cNMF": "optional",
            "local-correlation / metacell gene programs": "optional",
            "CSFeatures": "ready",
            "healthy-ML": "ready",
            "SCENIC": "optional",
            "hdWGCNA": "optional",
            "scTour continuity": "ready",
            "Python DPT": "optional",
            "Monocle3 pseudotime": "optional",
            "terminal-state / fate probability": "optional",
            "dynamic gene trends": "optional",
            "velocity/CellRank-style support": "not_ready",
            "ligand-receptor evidence": "not_ready",
            "downstream target/program mapping": "not_ready",
            "gated communication": "not_ready",
            "metabolite-mediated / metabolic communication": "not_ready",
            "in-silico perturbation": "not_ready",
        },
    },
    "Fig3_stromal": {
        "subgroup_scope": "ALL|endothelial|fibroblast|mural_neurovascular",
        "phase": "execute_now",
        "method_status": {
            "canonical lineage object provenance": "ready",
            "coredata0524 remap / source object manifest": "ready",
            "healthy subset / filtering / branch split": "ready",
            "aggregation unit provenance": "ready",
            "support object exception": "ready",
            "reference mapping": "ready",
            "annotation confidence": "ready",
            "old-to-new hat bridge": "ready",
            "label-flow / backmap": "ready",
            "marker validation": "ready",
            "sample-source audit": "ready",
            "integration support": "ready",
            "batch-correction QC": "ready",
            "embedding consistency review": "ready",
            "composition": "ready",
            "Ro-e": "ready",
            "dominant tissue fraction": "optional",
            "sample-level abundance statistics": "ready",
            "sample boxplot": "ready",
            "branch composition": "ready",
            "Milo / differential abundance": "ready",
            "Bayesian compositional DA": "optional",
            "marker DotPlot": "ready",
            "ViolinPlot": "ready",
            "marker heatmap / marker-route": "ready",
            "key-gene UMAP strip": "ready",
            "replicate-aware pseudobulk DEG": "ready",
            "volcano": "ready",
            "rare-state / outlier-state review": "ready",
            "DEG-based ORA / OFA": "optional",
            "Ranked-list GSEA / FGSEA": "optional",
            "Cell/sample-level pathway scoring": "optional",
            "PROGENy pathway activity": "optional",
            "EnrichIt": "optional",
            "cNMF": "optional",
            "local-correlation / metacell gene programs": "optional",
            "CSFeatures": "ready",
            "healthy-ML": "optional",
            "SCENIC": "optional",
            "hdWGCNA": "optional",
            "scTour continuity": "optional",
            "Python DPT": "optional",
            "Monocle3 pseudotime": "optional",
            "terminal-state / fate probability": "optional",
            "dynamic gene trends": "optional",
            "velocity/CellRank-style support": "not_ready",
            "ligand-receptor evidence": "optional",
            "downstream target/program mapping": "optional",
            "gated communication": "optional",
            "metabolite-mediated / metabolic communication": "not_ready",
            "in-silico perturbation": "not_ready",
        },
    },
    "Fig4_myeloid": {
        "subgroup_scope": "ALL|resident_interstitial|monocyte|dc_support",
        "phase": "plan_only",
        "method_status": {
            "canonical lineage object provenance": "ready",
            "coredata0524 remap / source object manifest": "ready",
            "healthy subset / filtering / branch split": "ready",
            "aggregation unit provenance": "ready",
            "support object exception": "ready",
            "reference mapping": "ready",
            "annotation confidence": "ready",
            "old-to-new hat bridge": "optional",
            "label-flow / backmap": "optional",
            "marker validation": "ready",
            "sample-source audit": "ready",
            "integration support": "ready",
            "batch-correction QC": "optional",
            "embedding consistency review": "ready",
            "composition": "ready",
            "Ro-e": "ready",
            "dominant tissue fraction": "ready",
            "sample-level abundance statistics": "ready",
            "sample boxplot": "ready",
            "branch composition": "optional",
            "Milo / differential abundance": "ready",
            "Bayesian compositional DA": "optional",
            "marker DotPlot": "ready",
            "ViolinPlot": "ready",
            "marker heatmap / marker-route": "optional",
            "key-gene UMAP strip": "ready",
            "replicate-aware pseudobulk DEG": "ready",
            "volcano": "ready",
            "rare-state / outlier-state review": "optional",
            "DEG-based ORA / OFA": "ready",
            "Ranked-list GSEA / FGSEA": "optional",
            "Cell/sample-level pathway scoring": "optional",
            "PROGENy pathway activity": "optional",
            "EnrichIt": "optional",
            "cNMF": "optional",
            "local-correlation / metacell gene programs": "optional",
            "CSFeatures": "ready",
            "healthy-ML": "optional",
            "SCENIC": "optional",
            "hdWGCNA": "optional",
            "scTour continuity": "optional",
            "Python DPT": "optional",
            "Monocle3 pseudotime": "optional",
            "terminal-state / fate probability": "optional",
            "dynamic gene trends": "optional",
            "velocity/CellRank-style support": "not_ready",
            "ligand-receptor evidence": "ready",
            "downstream target/program mapping": "optional",
            "gated communication": "ready",
            "metabolite-mediated / metabolic communication": "optional",
            "in-silico perturbation": "not_ready",
        },
    },
    "Fig5_adaptive": {
        "subgroup_scope": "ALL|tnk|b_plasma",
        "phase": "plan_only",
        "method_status": {
            "canonical lineage object provenance": "ready",
            "coredata0524 remap / source object manifest": "ready",
            "healthy subset / filtering / branch split": "ready",
            "aggregation unit provenance": "ready",
            "support object exception": "ready",
            "reference mapping": "optional",
            "annotation confidence": "optional",
            "old-to-new hat bridge": "optional",
            "label-flow / backmap": "optional",
            "marker validation": "ready",
            "sample-source audit": "ready",
            "integration support": "ready",
            "batch-correction QC": "optional",
            "embedding consistency review": "optional",
            "composition": "ready",
            "Ro-e": "ready",
            "dominant tissue fraction": "optional",
            "sample-level abundance statistics": "ready",
            "sample boxplot": "ready",
            "branch composition": "optional",
            "Milo / differential abundance": "ready",
            "Bayesian compositional DA": "optional",
            "marker DotPlot": "ready",
            "ViolinPlot": "ready",
            "marker heatmap / marker-route": "ready",
            "key-gene UMAP strip": "ready",
            "replicate-aware pseudobulk DEG": "ready",
            "volcano": "ready",
            "rare-state / outlier-state review": "optional",
            "DEG-based ORA / OFA": "ready",
            "Ranked-list GSEA / FGSEA": "optional",
            "Cell/sample-level pathway scoring": "optional",
            "PROGENy pathway activity": "optional",
            "EnrichIt": "optional",
            "cNMF": "optional",
            "local-correlation / metacell gene programs": "optional",
            "CSFeatures": "ready",
            "healthy-ML": "optional",
            "SCENIC": "ready",
            "hdWGCNA": "ready",
            "scTour continuity": "optional",
            "Python DPT": "optional",
            "Monocle3 pseudotime": "optional",
            "terminal-state / fate probability": "optional",
            "dynamic gene trends": "optional",
            "velocity/CellRank-style support": "not_ready",
            "ligand-receptor evidence": "not_ready",
            "downstream target/program mapping": "not_ready",
            "gated communication": "not_ready",
            "metabolite-mediated / metabolic communication": "not_ready",
            "in-silico perturbation": "not_ready",
        },
    },
}

METHODS = [
    ("canonical lineage object provenance", "data_object", "source_object_manifest.tsv", "manifest_table", "Provenance only; never a biological claim."),
    ("coredata0524 remap / source object manifest", "data_object", "source_object_manifest.tsv", "manifest_table", "Provenance only; never a biological claim."),
    ("healthy subset / filtering / branch split", "data_object", "contrast_definition.tsv", "flow_table", "Defines analysis scope only."),
    ("aggregation unit provenance", "data_object", "aggregation_unit_manifest.tsv", "manifest_table", "Statistical-unit provenance only."),
    ("support object exception", "data_object", "source_object_manifest.tsv", "manifest_table", "Support-only carrier provenance."),
    ("reference mapping", "annotation_qc", "reference_mapping_summary.tsv", "qc_table", "QC/support only; not a biological headline."),
    ("annotation confidence", "annotation_qc", "annotation_confidence.tsv", "qc_table", "QC/support only; not a biological headline."),
    ("old-to-new hat bridge", "annotation_qc", "old_to_new_label_bridge.tsv", "bridge_table", "Bridge/support only; not a biological headline."),
    ("label-flow / backmap", "annotation_qc", "backmap_summary.tsv", "bridge_table", "Bridge/support only; not a biological headline."),
    ("marker validation", "annotation_qc", "marker_validation_summary.tsv", "heatmap_or_table", "QC/support only; not a biological headline."),
    ("sample-source audit", "annotation_qc", "sample_source_audit.tsv", "qc_table", "QC/support only; not a biological headline."),
    ("integration support", "annotation_qc", "integration_method_manifest.tsv", "support_panel", "Support only; not a biological headline."),
    ("batch-correction QC", "annotation_qc", "batch_mix_summary.tsv", "qc_table", "QC/support only; not a biological headline."),
    ("embedding consistency review", "annotation_qc", "embedding_consistency_summary.tsv", "qc_table", "QC/support only; not a biological headline."),
    ("composition", "abundance", "composition_long.tsv", "stacked_bar_or_combo", "Part of the main abundance spine."),
    ("Ro-e", "abundance", "roe_matrix.tsv", "roe_matrix", "Part of the main abundance spine."),
    ("dominant tissue fraction", "abundance", "dominant_fraction_summary.tsv", "summary_bar", "Supportive abundance summary."),
    ("sample-level abundance statistics", "abundance", "sample_level_boxplot_input.tsv", "sample_stats_table_or_boxplot", "Part of the main abundance spine."),
    ("sample boxplot", "abundance", "sample_level_boxplot_input.tsv", "boxplot", "Part of the main abundance spine."),
    ("branch composition", "abundance", "branch_fraction.tsv", "stacked_bar", "Main branch-level abundance support."),
    ("Milo / differential abundance", "abundance", "milo_cluster_summary.tsv", "milo_summary", "Main state-shift evidence layer."),
    ("Bayesian compositional DA", "abundance", "bayesian_compositional_summary.tsv", "robustness_panel", "Robustness support only; not a separate discovery headline."),
    ("marker DotPlot", "marker_gene", "marker_expression_summary.tsv", "dotplot", "Supports marker/state interpretation."),
    ("ViolinPlot", "marker_gene", "marker_expression_summary.tsv", "violin", "Supports marker/state interpretation."),
    ("marker heatmap / marker-route", "marker_gene", "heatmap_matrix.tsv", "heatmap", "Support layer for state interpretation."),
    ("key-gene UMAP strip", "marker_gene", "gene_order.tsv", "feature_strip", "Support layer for state interpretation."),
    ("replicate-aware pseudobulk DEG", "marker_gene", "deg_full.tsv", "deg_table_or_volcano", "Main gene-level evidence layer."),
    ("volcano", "marker_gene", "volcano_label_genes.tsv", "volcano", "Main gene-level evidence layer."),
    ("rare-state / outlier-state review", "marker_gene", "rare_state_summary.tsv", "review_card", "Support/review only; not a central claim."),
    ("DEG-based ORA / OFA", "pathway_program", "ora_results.tsv", "bar_or_dot", "Supports transcriptional program interpretation only."),
    ("Ranked-list GSEA / FGSEA", "pathway_program", "gsea_results.tsv", "enrichment_plot_or_nes_heatmap", "Supports transcriptional program interpretation only."),
    ("Cell/sample-level pathway scoring", "pathway_program", "pathway_score_summary_stats.tsv", "score_heatmap_or_violin", "Signature-score support only; not biochemical proof."),
    ("PROGENy pathway activity", "pathway_program", "activity_pathway_differential_summary.tsv", "activity_heatmap", "Pathway-activity support only; not TF headline discovery."),
    ("EnrichIt", "pathway_program", "enrichit_term_summary.tsv", "term_priority_table", "ORA-compression support only."),
    ("cNMF", "program_layer", "program_usage.tsv", "program_bar_or_heatmap", "Program-support layer only."),
    ("local-correlation / metacell gene programs", "program_layer", "local_correlation_program_summary.tsv", "program_heatmap", "Program-support layer only."),
    ("CSFeatures", "program_layer", "csfeatures_summary.tsv", "support_panel", "Program-support layer only."),
    ("healthy-ML", "program_layer", "ml_score_summary.tsv", "support_panel", "Program-support layer only."),
    ("SCENIC", "program_layer", "regulon_activity.tsv", "regulon_heatmap", "Program-support layer only."),
    ("hdWGCNA", "program_layer", "module_eigengene.tsv", "module_heatmap", "Program-support layer only."),
    ("scTour continuity", "trajectory", "branch_support_summary.tsv", "continuity_panel", "Bounded continuity support only."),
    ("Python DPT", "trajectory", "pseudotime_per_cell.tsv", "pseudotime_plot", "Bounded continuity support only."),
    ("Monocle3 pseudotime", "trajectory", "pseudotime_per_cell.tsv", "pseudotime_plot", "Bounded continuity support only."),
    ("terminal-state / fate probability", "trajectory", "fate_probability.tsv", "fate_panel", "Bounded support only; not a headline claim."),
    ("dynamic gene trends", "trajectory", "dynamic_gene_trends.tsv", "trend_panel", "Bounded support only; not a headline claim."),
    ("velocity/CellRank-style support", "trajectory", "terminal_state_summary.tsv", "velocity_panel", "Bounded support only; not a headline claim."),
    ("ligand-receptor evidence", "communication", "lr_pair_summary.tsv", "lr_dotplot_or_chord", "Support/gated only; not a headline claim."),
    ("downstream target/program mapping", "communication", "downstream_target_program_summary.tsv", "target_program_panel", "Support/gated only; not a headline claim."),
    ("gated communication", "communication", "gate_status.tsv", "gate_card", "Support/gated only; not a headline claim."),
    ("metabolite-mediated / metabolic communication", "communication", "metabolic_communication_summary.tsv", "support_panel", "Support/gated only; not a headline claim."),
    ("in-silico perturbation", "perturbation", "perturbation_effect_summary.tsv", "support_panel", "Hypothesis support only; never a headline claim."),
]

BACKENDS = {
    "Cell/sample-level pathway scoring": ["GSVA", "ssGSEA", "AUCell", "UCell", "AddModuleScore"],
    "ligand-receptor evidence": ["LIANA", "CellPhoneDB", "CellChat", "targeted_LR"],
    "downstream target/program mapping": ["NicheNet_like"],
    "terminal-state / fate probability": ["CellRank_like"],
    "velocity/CellRank-style support": ["RNA_velocity", "CellRank_like"],
    "in-silico perturbation": ["CellOracle", "scTenifoldKnk", "RegVelo"],
}

PLAN_ONLY_FAMILIES = ["Fig2_epithelial", "Fig4_myeloid", "Fig5_adaptive"]


def ensure_dirs(paths: Iterable[Path]) -> None:
    for path in paths:
        path.mkdir(parents=True, exist_ok=True)


def write_tsv(path: Path, rows: List[Dict[str, str]], fieldnames: List[str]) -> None:
    ensure_dirs([path.parent])
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def write_text(path: Path, text: str) -> None:
    ensure_dirs([path.parent])
    path.write_text(text.rstrip() + "\n", encoding="utf-8")


def load_panel_status() -> Dict[str, Dict[str, str]]:
    rows: Dict[str, Dict[str, str]] = {}
    with PANEL_STATUS.open("r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            panel_id = row.get("panel_id") or row.get("panel")
            if panel_id:
                rows[panel_id] = row
    return rows


def collect_fig3_table_rows() -> List[Dict[str, str]]:
    rows: List[Dict[str, str]] = []
    fig3_tables = sorted((EXP_ROOT / "results").glob("Fig3*/tables/*.tsv"))
    runtime_tables = sorted((EXP_ROOT / "runtime" / "stromal_lineages_review_20260707").glob("**/*.tsv"))
    runtime_tables += sorted((EXP_ROOT / "runtime" / "stromal_review_findallmarker_20260708").glob("**/*.tsv"))
    seen: set[str] = set()
    for path in fig3_tables + runtime_tables:
        if str(path) in seen:
            continue
        seen.add(str(path))
        rows.append(
            {
                "path": str(path),
                "table_name": path.name,
                "method_family": classify_table_method(path.name),
                "status": "existing",
                "figure_family": "Fig3_stromal",
            }
        )
    return rows


def classify_table_method(name: str) -> str:
    lower = name.lower()
    if "branch_composition" in lower or "branch_fraction" in lower:
        return "branch composition"
    if "milo" in lower:
        return "Milo / differential abundance"
    if "anchor" in lower:
        return "integration support"
    if "csfeatures" in lower:
        return "CSFeatures"
    if "marker" in lower or "findallmarker" in lower or "known_marker_panel" in lower:
        return "marker validation"
    if "backmap" in lower or "legacy" in lower or "rehat" in lower:
        return "label-flow / backmap"
    if "annotation" in lower or "label_composition" in lower:
        return "annotation confidence"
    if "tissue_composition" in lower or "state_counts" in lower or "suspicious" in lower:
        return "sample-source audit"
    if "carrier_overview" in lower or "schema_inventory" in lower or "source_summary" in lower:
        return "canonical lineage object provenance"
    return "support object exception"


def build_methods_inventory() -> List[Dict[str, str]]:
    rows: List[Dict[str, str]] = []
    method_map = {item[0]: item for item in METHODS}
    for figure_family, family_meta in FIGURE_FAMILIES.items():
        for method_family, _, required_table, default_figure_type, claim_boundary in METHODS:
            rows.append(
                {
                    "method_family": method_family,
                    "backend": "|".join(BACKENDS.get(method_family, ["default"])),
                    "figure_family": figure_family,
                    "subgroup": family_meta["subgroup_scope"],
                    "statistical_unit": infer_statistical_unit(method_family),
                    "input_definition": infer_input_definition(method_family, figure_family),
                    "gene_set_or_reference_source": infer_reference_source(method_family),
                    "multiple_testing_method": infer_multiple_testing(method_family),
                    "required_tables": required_table,
                    "default_figure_type": default_figure_type,
                    "claim_boundary": claim_boundary,
                    "status": family_meta["method_status"][method_family],
                }
            )
    return rows


def infer_statistical_unit(method_family: str) -> str:
    if method_family in {"composition", "Ro-e", "dominant tissue fraction", "sample-level abundance statistics", "sample boxplot"}:
        return "sample|cluster"
    if method_family in {"branch composition", "Milo / differential abundance", "Bayesian compositional DA"}:
        return "cluster|sample|patient"
    if method_family in {"replicate-aware pseudobulk DEG", "DEG-based ORA / OFA", "Ranked-list GSEA / FGSEA"}:
        return "pseudobulk|sample"
    if method_family == "Cell/sample-level pathway scoring":
        return "cell|sample|cluster"
    if method_family == "PROGENy pathway activity":
        return "cell|cluster|sample"
    if method_family in {"scTour continuity", "Python DPT", "Monocle3 pseudotime", "terminal-state / fate probability", "dynamic gene trends", "velocity/CellRank-style support"}:
        return "cell"
    if method_family in {"ligand-receptor evidence", "downstream target/program mapping", "gated communication", "metabolite-mediated / metabolic communication"}:
        return "cluster|state"
    return "manifest|cell|cluster"


def infer_input_definition(method_family: str, figure_family: str) -> str:
    if method_family in {
        "canonical lineage object provenance",
        "coredata0524 remap / source object manifest",
        "healthy subset / filtering / branch split",
        "aggregation unit provenance",
        "support object exception",
    }:
        return "coredata0524 lineage object plus support-object exceptions"
    if method_family in {"reference mapping", "annotation confidence", "old-to-new hat bridge", "label-flow / backmap", "marker validation", "sample-source audit", "integration support", "batch-correction QC", "embedding consistency review"}:
        return "review runtimes and existing lineage review tables"
    if method_family in {"DEG-based ORA / OFA", "Ranked-list GSEA / FGSEA", "Cell/sample-level pathway scoring", "PROGENy pathway activity", "EnrichIt"}:
        return "pseudobulk DEG or score-layer inputs tied to lineage contrasts"
    if method_family in {"cNMF", "SCENIC", "hdWGCNA", "CSFeatures", "healthy-ML", "local-correlation / metacell gene programs"}:
        return "program-layer support carriers and lineage-specific reruns"
    if method_family in {"scTour continuity", "Python DPT", "Monocle3 pseudotime", "terminal-state / fate probability", "dynamic gene trends", "velocity/CellRank-style support"}:
        return "bounded trajectory support carriers only"
    if method_family in {"ligand-receptor evidence", "downstream target/program mapping", "gated communication", "metabolite-mediated / metabolic communication"}:
        return "targeted communication carriers and gated review tables"
    if method_family == "in-silico perturbation":
        return "optional support only; no stable carrier required now"
    return f"{figure_family} panel-linked carrier inputs"


def infer_reference_source(method_family: str) -> str:
    if method_family in {"DEG-based ORA / OFA", "Ranked-list GSEA / FGSEA", "Cell/sample-level pathway scoring", "PROGENy pathway activity", "EnrichIt"}:
        return "gene-set catalog with version and species required"
    if method_family in {"reference mapping", "annotation confidence"}:
        return "legacy hats, scanvi labels, source/core L3 references"
    return "see source_object_manifest.tsv and panel contracts"


def infer_multiple_testing(method_family: str) -> str:
    if method_family in {"DEG-based ORA / OFA", "Ranked-list GSEA / FGSEA", "Cell/sample-level pathway scoring", "PROGENy pathway activity", "EnrichIt", "Milo / differential abundance", "Bayesian compositional DA", "replicate-aware pseudobulk DEG"}:
        return "FDR_or_backend_default_required"
    return "not_applicable_or_support_only"


def build_backend_manifest() -> List[Dict[str, str]]:
    rows: List[Dict[str, str]] = []
    for method_family, category, required_table, default_figure_type, claim_boundary in METHODS:
        for backend in BACKENDS.get(method_family, ["default"]):
            rows.append(
                {
                    "method_family": method_family,
                    "category": category,
                    "backend": backend,
                    "required_table": required_table,
                    "default_figure_type": default_figure_type,
                    "claim_boundary": claim_boundary,
                }
            )
    return rows


def build_top_level_figure_manifest(panel_status_rows: Dict[str, Dict[str, str]]) -> List[Dict[str, str]]:
    rows: List[Dict[str, str]] = []
    with PANEL_MANIFEST.open("r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            panel = row["panel_id"]
            if not panel.startswith("Fig3"):
                continue
            rows.append(
                {
                    "artifact_class": "existing_figure",
                    "figure_family": "Fig3_stromal",
                    "panel_id": panel,
                    "panel_status": panel_status_rows.get(panel, {}).get("status", "existing"),
                    "artifact_role": row.get("artifact_role", ""),
                    "pdf_path": row.get("new_pdf_path", ""),
                    "png_path": row.get("new_png_path", ""),
                    "source_path": row.get("source_path", ""),
                    "notes": "Imported from existing Fig3 panel bundle",
                }
            )
    for family in PLAN_ONLY_FAMILIES:
        rows.append(
            {
                "artifact_class": "plan_only_package",
                "figure_family": family,
                "panel_id": family,
                "panel_status": "plan_only",
                "artifact_role": "dispatch_package",
                "pdf_path": "",
                "png_path": "",
                "source_path": str(RUNTIME_ROOT / family),
                "notes": "Dispatch-ready planning package only; no new figure render in this pass",
            }
        )
    return rows


def build_table_manifest(existing_table_rows: List[Dict[str, str]]) -> List[Dict[str, str]]:
    rows: List[Dict[str, str]] = []
    for item in existing_table_rows:
        rows.append(
            {
                "table_name": item["table_name"],
                "table_path": item["path"],
                "figure_family": item["figure_family"],
                "method_family": item["method_family"],
                "table_role": "existing_support_table",
                "primary_table": "yes" if "source_summary" not in item["table_name"].lower() else "no",
                "status": item["status"],
            }
        )
    for figure_family, family_meta in FIGURE_FAMILIES.items():
        for method_family, _, required_table, _, _ in METHODS:
            rows.append(
                {
                    "table_name": required_table,
                    "table_path": str(RUNTIME_ROOT / figure_family / "required_tables" / required_table),
                    "figure_family": figure_family,
                    "method_family": method_family,
                    "table_role": "required_contract",
                    "primary_table": "yes",
                    "status": family_meta["method_status"][method_family],
                }
            )
    return rows


def build_crosswalk() -> List[Dict[str, str]]:
    panel_map = {
        "Fig2_epithelial": {
            "composition": "Fig2B",
            "marker DotPlot": "Fig2C",
            "ViolinPlot": "Fig2C",
            "Milo / differential abundance": "Fig2D",
            "DEG-based ORA / OFA": "Fig2E|Fig2F|Fig2G",
            "scTour continuity": "Fig2I",
            "integration support": "Fig2H",
            "Cell/sample-level pathway scoring": "Fig2E|Fig2F|Fig2G",
        },
        "Fig3_stromal": {
            "composition": "Fig3B",
            "Ro-e": "Fig3B",
            "sample-level abundance statistics": "Fig3B",
            "branch composition": "Fig3B",
            "marker DotPlot": "Fig3C",
            "ViolinPlot": "Fig3C",
            "Milo / differential abundance": "Fig3D",
            "key-gene UMAP strip": "Fig3E",
            "volcano": "Fig3F",
            "CSFeatures": "Fig3G",
            "integration support": "Fig3G",
            "reference mapping": "stromal_lineages_review_20260707",
            "annotation confidence": "stromal_lineages_review_20260707",
            "label-flow / backmap": "stromal_review_findallmarker_20260708",
        },
        "Fig4_myeloid": {
            "composition": "Fig4B",
            "sample-level abundance statistics": "Fig4B",
            "marker DotPlot": "Fig4C",
            "ViolinPlot": "Fig4C",
            "Milo / differential abundance": "Fig4D",
            "ligand-receptor evidence": "Fig4G|Fig4H",
            "gated communication": "Fig4G|Fig4H",
            "DEG-based ORA / OFA": "Fig4F",
        },
        "Fig5_adaptive": {
            "composition": "Fig5B|Fig5C",
            "sample-level abundance statistics": "Fig5B|Fig5C",
            "marker DotPlot": "Fig5D|Fig5E",
            "ViolinPlot": "Fig5D|Fig5E",
            "Milo / differential abundance": "Fig5F|Fig5G",
            "DEG-based ORA / OFA": "Fig5F|Fig5G",
            "SCENIC": "Fig5H",
            "hdWGCNA": "Fig5H",
        },
    }
    rows: List[Dict[str, str]] = []
    for figure_family, mapping in panel_map.items():
        for method_family, target in mapping.items():
            rows.append(
                {
                    "figure_family": figure_family,
                    "method_family": method_family,
                    "representative_artifact": target,
                    "status": FIGURE_FAMILIES[figure_family]["method_status"].get(method_family, "optional"),
                }
            )
    return rows


def build_integrated_matrix() -> List[Dict[str, str]]:
    return [
        {
            "claim_id": "R3_A",
            "claim_text": "Stromal branch structure and tissue redistribution are supported by concordant composition, Ro-e, branch composition, and Milo layers.",
            "figure_family": "Fig3_stromal",
            "subgroup_or_state": "ALL|endothelial|fibroblast|mural_neurovascular",
            "supporting_methods": "composition|Ro-e|branch composition|Milo / differential abundance",
            "supporting_tables": "composition_long.tsv|roe_matrix.tsv|branch_fraction.tsv|milo_cluster_summary.tsv",
            "supporting_figures": "Fig3B|Fig3D",
            "evidence_direction_consistency": "expected_to_be_checked_during_execution",
            "sample_level_support": "yes",
            "orthogonal_support_count": "4",
            "risk_tags": "none_if_concordant",
            "claim_grade": "B_supported_but_bounded",
        },
        {
            "claim_id": "R3_B",
            "claim_text": "Key stromal branch identities are supported by marker panels, key-gene strips, and pseudobulk DEG, with pathway/program layers used only as bounded interpretation support.",
            "figure_family": "Fig3_stromal",
            "subgroup_or_state": "endothelial|fibroblast|mural_neurovascular",
            "supporting_methods": "marker DotPlot|ViolinPlot|key-gene UMAP strip|replicate-aware pseudobulk DEG|volcano",
            "supporting_tables": "marker_expression_summary.tsv|gene_order.tsv|deg_full.tsv|volcano_label_genes.tsv",
            "supporting_figures": "Fig3C|Fig3E|Fig3F",
            "evidence_direction_consistency": "expected_to_be_checked_during_execution",
            "sample_level_support": "yes",
            "orthogonal_support_count": "4",
            "risk_tags": "pathway_layers_support_only",
            "claim_grade": "B_supported_but_bounded",
        },
        {
            "claim_id": "R3_C",
            "claim_text": "Annotation confidence, backmap, and review-cluster outputs increase reliability but do not constitute biological headline claims.",
            "figure_family": "Fig3_stromal",
            "subgroup_or_state": "ALL",
            "supporting_methods": "reference mapping|annotation confidence|label-flow / backmap|marker validation|sample-source audit",
            "supporting_tables": "reference_mapping_summary.tsv|annotation_confidence.tsv|backmap_summary.tsv|marker_validation_summary.tsv|sample_source_audit.tsv",
            "supporting_figures": "stromal_lineages_review_20260707|stromal_review_findallmarker_20260708",
            "evidence_direction_consistency": "qc_not_directional",
            "sample_level_support": "yes",
            "orthogonal_support_count": "5",
            "risk_tags": "qc_support_only",
            "claim_grade": "C_review_only",
        },
    ]


def build_plan_only_markdown(figure_family: str) -> Dict[str, str]:
    meta = FIGURE_FAMILIES[figure_family]
    checklist = [
        f"# {figure_family} readiness checklist",
        "",
        "- Scope: plan-only package; no new figure render in this pass.",
        "- Rule: every non-pure-display figure must have at least one bound `csv/tsv` table.",
        "- Rule: support/review/gated layers must remain explicitly non-headline.",
        "",
        "## Method status",
    ]
    blockers = [f"# {figure_family} blockers and gaps", ""]
    dispatch = [
        f"# {figure_family} dispatch handoff",
        "",
        "- This package is ready for a later execution pass.",
        "- Use the required objects manifest, required methods inventory, and figure-table contract together.",
        "- Do not collapse support-only methods into headline claims.",
    ]
    strategy = [
        f"# {figure_family} integrated conclusion strategy",
        "",
        "- Future headline claims must be anchored in composition / Ro-e / Milo / replicate-aware pseudobulk DEG.",
        "- Pathway, program, trajectory, communication, and QC layers strengthen interpretation but do not stand alone as central claims.",
    ]
    for method_family, status in meta["method_status"].items():
        checklist.append(f"- `{method_family}`: `{status}`")
        if status == "not_ready":
            blockers.append(f"- `{method_family}`: no stable carrier identified yet; keep out of execution until a concrete source is recovered.")
        elif status == "optional":
            blockers.append(f"- `{method_family}`: optional support; include only if an existing stable carrier is found.")
    return {
        "readiness": "\n".join(checklist),
        "blockers": "\n".join(blockers),
        "dispatch": "\n".join(dispatch),
        "strategy": "\n".join(strategy),
    }


def build_required_objects_manifest(figure_family: str) -> List[Dict[str, str]]:
    base_objects = {
        "Fig2_epithelial": [
            ("/home/h2048/data/coredata0524/epithelial_tissue_comparison_final_fullgene_cleaned_l3refined_20260531.h5ad", "mainline"),
            ("/home/h2048/data/py/20260614/sctour_7lineage/epithelial/all/epithelial_all_sctour.h5ad", "support_exception"),
        ],
        "Fig4_myeloid": [
            ("/home/h2048/data/coredata0524/myeloid_tissue_comparison_final_fullgene.h5ad", "mainline"),
            ("/home/h2048/data/py/20260614/sctour_7lineage/myeloid/all/myeloid_all_sctour.h5ad", "support_exception"),
            ("/home/h2048/data/py/20260613/targeted_ccc", "support_exception"),
        ],
        "Fig5_adaptive": [
            ("/home/h2048/data/coredata0524/tnk_tissue_comparison_final_fullgene.h5ad", "mainline"),
            ("/home/h2048/data/coredata0524/bcell_tissue_comparison_final_fullgene.h5ad", "mainline"),
            ("/home/h2048/data/py/20260614/sctour_7lineage/tnk/all/tnk_all_sctour.h5ad", "support_exception"),
            ("/home/h2048/data/py/20260614/sctour_7lineage/bcell/all/bcell_all_sctour.h5ad", "support_exception"),
        ],
    }
    rows: List[Dict[str, str]] = []
    for source_path, role in base_objects[figure_family]:
        rows.append(
            {
                "figure_family": figure_family,
                "source_path": source_path,
                "role": role,
                "status": "required",
                "notes": "Derived from canonical coredata0524 routing and support exceptions",
            }
        )
    return rows


def build_required_methods_rows(figure_family: str) -> List[Dict[str, str]]:
    rows: List[Dict[str, str]] = []
    meta = FIGURE_FAMILIES[figure_family]
    for method_family, backend, required_table, default_figure_type, claim_boundary in METHODS:
        rows.append(
            {
                "method_family": method_family,
                "backend": "|".join(BACKENDS.get(method_family, ["default"])),
                "status": meta["method_status"][method_family],
                "required_table": required_table,
                "default_figure_type": default_figure_type,
                "claim_boundary": claim_boundary,
            }
        )
    return rows


def build_plan_only_contract_rows(figure_family: str) -> List[Dict[str, str]]:
    panel_targets = {
        "Fig2_epithelial": [
            ("Fig2B", "composition", "composition_long.tsv", "exact_combo"),
            ("Fig2C", "marker DotPlot", "marker_expression_summary.tsv", "marker_panel"),
            ("Fig2D", "Milo / differential abundance", "milo_cluster_summary.tsv", "review_or_main"),
            ("Fig2E", "DEG-based ORA / OFA", "ora_results.tsv", "review_bundle"),
            ("Fig2F", "DEG-based ORA / OFA", "ora_results.tsv", "review_bundle"),
            ("Fig2G", "DEG-based ORA / OFA", "ora_results.tsv", "review_bundle"),
            ("Fig2I", "scTour continuity", "branch_support_summary.tsv", "continuity_support"),
        ],
        "Fig4_myeloid": [
            ("Fig4B", "composition", "composition_long.tsv", "exact_combo"),
            ("Fig4C", "marker DotPlot", "marker_expression_summary.tsv", "marker_panel"),
            ("Fig4D", "Milo / differential abundance", "milo_cluster_summary.tsv", "main"),
            ("Fig4F", "DEG-based ORA / OFA", "ora_results.tsv", "program_support"),
            ("Fig4G", "ligand-receptor evidence", "lr_pair_summary.tsv", "gated"),
            ("Fig4H", "gated communication", "gate_status.tsv", "gated"),
        ],
        "Fig5_adaptive": [
            ("Fig5B", "composition", "composition_long.tsv", "main"),
            ("Fig5C", "composition", "composition_long.tsv", "main"),
            ("Fig5D", "marker DotPlot", "marker_expression_summary.tsv", "main"),
            ("Fig5E", "marker DotPlot", "marker_expression_summary.tsv", "main"),
            ("Fig5F", "DEG-based ORA / OFA", "ora_results.tsv", "main"),
            ("Fig5G", "replicate-aware pseudobulk DEG", "deg_full.tsv", "legacy_sensitive"),
            ("Fig5H", "SCENIC", "regulon_activity.tsv", "support"),
        ],
    }
    rows: List[Dict[str, str]] = []
    for panel_id, method_family, primary_table, role in panel_targets[figure_family]:
        rows.append(
            {
                "figure_family": figure_family,
                "panel_id": panel_id,
                "method_family": method_family,
                "primary_table": primary_table,
                "artifact_role": role,
                "status": FIGURE_FAMILIES[figure_family]["method_status"].get(method_family, "optional"),
            }
        )
    return rows


def build_fig3_stromal_manifest() -> List[Dict[str, str]]:
    rows: List[Dict[str, str]] = []
    with PANEL_MANIFEST.open("r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            panel = row["panel_id"]
            if panel.startswith("Fig3"):
                rows.append(
                    {
                        "panel_id": panel,
                        "artifact_type": row.get("artifact_type", ""),
                        "artifact_role": row.get("artifact_role", ""),
                        "pdf_path": row.get("new_pdf_path", ""),
                        "png_path": row.get("new_png_path", ""),
                        "source_path": row.get("source_path", ""),
                        "status": "existing",
                    }
                )
    return rows


def build_fig3_methods_rows() -> List[Dict[str, str]]:
    rows: List[Dict[str, str]] = []
    meta = FIGURE_FAMILIES["Fig3_stromal"]
    for method_family, backend, required_table, default_figure_type, claim_boundary in METHODS:
        rows.append(
            {
                "method_family": method_family,
                "backend": "|".join(BACKENDS.get(method_family, ["default"])),
                "status": meta["method_status"][method_family],
                "required_table": required_table,
                "default_figure_type": default_figure_type,
                "claim_boundary": claim_boundary,
                "subgroup_scope": meta["subgroup_scope"],
            }
        )
    return rows


def build_runtime_readme() -> str:
    return """
# fig2_5_methods_master_20260709

## Purpose

- Convert the v9 methods-master plan into a concrete runtime package.
- Keep `Fig3_stromal` as the only execute-now family.
- Keep `Fig2_epithelial`, `Fig4_myeloid`, and `Fig5_adaptive` as dispatch-ready plan-only packages.
- Require a bound `csv/tsv` table for every non-pure-display figure.

## Deliverables

- `methods_inventory_fig2_5_20260709.tsv`
- `method_backend_manifest_fig2_5_20260709.tsv`
- `figure_manifest_fig2_5_backup_20260709.tsv`
- `table_manifest_fig2_5_20260709.tsv`
- `method_to_figure_crosswalk_fig2_5_20260709.tsv`
- `integrated_conclusion_evidence_matrix.tsv`
- `Fig3_stromal/` execution skeleton
- `Fig2_epithelial_plan_only/`, `Fig4_myeloid_plan_only/`, `Fig5_adaptive_plan_only/`

## Boundaries

- Support/review/gated layers remain explicit and cannot be promoted to headline claims.
- Pathway/program/trajectory/communication layers strengthen interpretation but do not stand alone as causal proof.
""".strip()


def build_fig3_reliability_md() -> str:
    return """
# Fig3 stromal integrated conclusion reliability

- Headline claims must be anchored in `composition`, `Ro-e`, `Milo`, and `replicate-aware pseudobulk DEG`.
- `ORA/GSEA/GSVA/PROGENy` are interpretation-support layers only.
- `SCENIC`, `hdWGCNA`, `cNMF`, `CSFeatures`, `healthy-ML`, and any local-correlation program layer remain bounded program support.
- `reference mapping`, `annotation confidence`, `marker validation`, `sample-source audit`, and `backmap` increase reliability but do not constitute biological novelty.
- Minor fibro review clusters must be documented as compact evidence cards rather than promoted to stromal headline mechanisms.
""".strip()


def build_fig3_claims_md() -> str:
    return """
# Fig3 stromal integrated conclusion claims

## Allowed headline skeleton

1. Stromal branches show tissue-biased redistribution supported by composition, Ro-e, branch composition, and Milo.
2. Endothelial, fibroblast, and mural/neurovascular axes are further defined by marker panels, key-gene strips, and replicate-aware pseudobulk DEG.

## Bounded support layers

- Pathway and program layers (`OFA`, `GSEA`, `GSVA`, `PROGENy`, `SCENIC`, `hdWGCNA`, `cNMF`, `CSFeatures`) may strengthen interpretation but cannot stand alone as main claims.
- Review-cluster remap outputs and legacy backmap outputs remain QC/support only.
""".strip()


def main() -> None:
    ensure_dirs(
        [
            RUNTIME_ROOT,
            RUNTIME_ROOT / "Fig3_stromal" / "status",
            RUNTIME_ROOT / "Fig3_stromal" / "required_tables",
        ]
    )
    for family in PLAN_ONLY_FAMILIES:
        ensure_dirs(
            [
                RUNTIME_ROOT / family / "required_tables",
            ]
        )

    panel_status_rows = load_panel_status()
    existing_table_rows = collect_fig3_table_rows()

    write_text(RUNTIME_ROOT / "README.md", build_runtime_readme())
    write_tsv(
        RUNTIME_ROOT / "methods_inventory_fig2_5_20260709.tsv",
        build_methods_inventory(),
        [
            "method_family",
            "backend",
            "figure_family",
            "subgroup",
            "statistical_unit",
            "input_definition",
            "gene_set_or_reference_source",
            "multiple_testing_method",
            "required_tables",
            "default_figure_type",
            "claim_boundary",
            "status",
        ],
    )
    write_tsv(
        RUNTIME_ROOT / "method_backend_manifest_fig2_5_20260709.tsv",
        build_backend_manifest(),
        [
            "method_family",
            "category",
            "backend",
            "required_table",
            "default_figure_type",
            "claim_boundary",
        ],
    )
    write_tsv(
        RUNTIME_ROOT / "figure_manifest_fig2_5_backup_20260709.tsv",
        build_top_level_figure_manifest(panel_status_rows),
        [
            "artifact_class",
            "figure_family",
            "panel_id",
            "panel_status",
            "artifact_role",
            "pdf_path",
            "png_path",
            "source_path",
            "notes",
        ],
    )
    write_tsv(
        RUNTIME_ROOT / "table_manifest_fig2_5_20260709.tsv",
        build_table_manifest(existing_table_rows),
        [
            "table_name",
            "table_path",
            "figure_family",
            "method_family",
            "table_role",
            "primary_table",
            "status",
        ],
    )
    write_tsv(
        RUNTIME_ROOT / "method_to_figure_crosswalk_fig2_5_20260709.tsv",
        build_crosswalk(),
        [
            "figure_family",
            "method_family",
            "representative_artifact",
            "status",
        ],
    )
    write_tsv(
        RUNTIME_ROOT / "integrated_conclusion_evidence_matrix.tsv",
        build_integrated_matrix(),
        [
            "claim_id",
            "claim_text",
            "figure_family",
            "subgroup_or_state",
            "supporting_methods",
            "supporting_tables",
            "supporting_figures",
            "evidence_direction_consistency",
            "sample_level_support",
            "orthogonal_support_count",
            "risk_tags",
            "claim_grade",
        ],
    )

    fig3_root = RUNTIME_ROOT / "Fig3_stromal"
    write_tsv(
        fig3_root / "methods_inventory_fig3_stromal_20260709.tsv",
        build_fig3_methods_rows(),
        [
            "method_family",
            "backend",
            "status",
            "required_table",
            "default_figure_type",
            "claim_boundary",
            "subgroup_scope",
        ],
    )
    write_tsv(
        fig3_root / "method_backend_manifest_fig3_stromal_20260709.tsv",
        build_backend_manifest(),
        [
            "method_family",
            "category",
            "backend",
            "required_table",
            "default_figure_type",
            "claim_boundary",
        ],
    )
    write_tsv(
        fig3_root / "figure_manifest_fig3_stromal_20260709.tsv",
        build_fig3_stromal_manifest(),
        [
            "panel_id",
            "artifact_type",
            "artifact_role",
            "pdf_path",
            "png_path",
            "source_path",
            "status",
        ],
    )
    write_tsv(
        fig3_root / "table_manifest_fig3_stromal_20260709.tsv",
        [row for row in build_table_manifest(existing_table_rows) if row["figure_family"] == "Fig3_stromal"],
        [
            "table_name",
            "table_path",
            "figure_family",
            "method_family",
            "table_role",
            "primary_table",
            "status",
        ],
    )
    write_text(fig3_root / "status" / "integrated_conclusion_claims_zh.md", build_fig3_claims_md())
    write_text(fig3_root / "status" / "integrated_conclusion_reliability_zh.md", build_fig3_reliability_md())
    write_tsv(
        fig3_root / "status" / "integrated_conclusion_evidence_matrix.tsv",
        [row for row in build_integrated_matrix() if row["figure_family"] == "Fig3_stromal"],
        [
            "claim_id",
            "claim_text",
            "figure_family",
            "subgroup_or_state",
            "supporting_methods",
            "supporting_tables",
            "supporting_figures",
            "evidence_direction_consistency",
            "sample_level_support",
            "orthogonal_support_count",
            "risk_tags",
            "claim_grade",
        ],
    )

    for family in PLAN_ONLY_FAMILIES:
        family_root = RUNTIME_ROOT / family
        md = build_plan_only_markdown(family)
        write_text(
            family_root / f"readiness_checklist_{family.lower()}_20260709.md",
            md["readiness"],
        )
        write_tsv(
            family_root / f"required_objects_manifest_{family.lower()}_20260709.tsv",
            build_required_objects_manifest(family),
            ["figure_family", "source_path", "role", "status", "notes"],
        )
        write_tsv(
            family_root / f"required_methods_inventory_{family.lower()}_20260709.tsv",
            build_required_methods_rows(family),
            [
                "method_family",
                "backend",
                "status",
                "required_table",
                "default_figure_type",
                "claim_boundary",
            ],
        )
        write_tsv(
            family_root / f"figure_table_contract_{family.lower()}_20260709.tsv",
            build_plan_only_contract_rows(family),
            [
                "figure_family",
                "panel_id",
                "method_family",
                "primary_table",
                "artifact_role",
                "status",
            ],
        )
        write_text(
            family_root / f"blockers_and_gaps_{family.lower()}_20260709.md",
            md["blockers"],
        )
        write_text(
            family_root / f"dispatch_handoff_{family.lower()}_20260709.md",
            md["dispatch"],
        )
        write_text(family_root / "integrated_conclusion_strategy_zh.md", md["strategy"])


if __name__ == "__main__":
    main()
