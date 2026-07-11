from __future__ import annotations

import csv
import gzip
import html
import importlib.util
import io
import json
import zipfile
from collections import Counter, defaultdict
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
from pathlib import Path


REPO_ROOT = Path("/home/h2048")
EXPERIMENT_ROOT = REPO_ROOT / "docs/experiments/airway_gwas_only_standard_workflow_20260710"
BOARD_ROOT = REPO_ROOT / "artifacts/global_task_boards/airway_gwas_only_standard_workflow_20260710"
RAW_ROOT = REPO_ROOT / "data/gwas/raw"
STANDARDIZE_SCRIPT = REPO_ROOT / "data/gwas/tools/standardize_gwas_summaries.py"

UPSTREAM_REMOTE_ROOT = REPO_ROOT / "docs/experiments/airway_gwas_sc_remote_codex_20260630"
UPSTREAM_CONTINUE_ROOT = REPO_ROOT / "docs/experiments/airway_gwas_sc_full_continue_20260701"
UPSTREAM_MODULE_ROOT = REPO_ROOT / "docs/experiments/airway_gwas_sc_target_modules_20260705"

UPSTREAM_FULLSCAN = UPSTREAM_CONTINUE_ROOT / "results/fullscan_20260701"
UPSTREAM_MODULE_RESULTS = UPSTREAM_MODULE_ROOT / "results"

INPUTS_DIR = EXPERIMENT_ROOT / "inputs"
RESULTS_DIR = EXPERIMENT_ROOT / "results"
REPORTS_DIR = EXPERIMENT_ROOT / "reports"
STATUS_DIR = EXPERIMENT_ROOT / "status"
SESSION_DIR = EXPERIMENT_ROOT / "session_notes"
WORKLOG_PATH = REPO_ROOT / "docs/experiments/WORKLOG-20260710.md"

PHASE_DIRS = {
    "qc": RESULTS_DIR / "qc",
    "loci": RESULTS_DIR / "loci",
    "fine_mapping": RESULTS_DIR / "fine_mapping",
    "coloc": RESULTS_DIR / "coloc",
    "twas": RESULTS_DIR / "twas",
    "heritability": RESULTS_DIR / "heritability",
    "celltype_enrichment": RESULTS_DIR / "celltype_enrichment",
    "bridge": RESULTS_DIR / "bridge",
}

CN_TZ = timezone(timedelta(hours=8))
DATE_TAG = "20260710"
AUTHOR = "Codex"


@dataclass(frozen=True)
class GWASInput:
    path: Path
    cohort: str
    trait: str
    build: str
    input_lane: str
    lane_class: str


PRIMARY_GWAS = [
    GWASInput(RAW_ROOT / "hum0197.v3.BBJ.AR.v1.zip", "BBJ", "Allergic rhinitis", "GRCh37", "primary_6file", "available_primary"),
    GWASInput(RAW_ROOT / "hum0197.v3.BBJ.ChS.v1.zip", "BBJ", "Chronic sinusitis", "GRCh37", "primary_6file", "available_primary"),
    GWASInput(RAW_ROOT / "hum0197.v3.BBJ.NP.v1.zip", "BBJ", "Nasal polyp", "GRCh37", "primary_6file", "available_primary"),
    GWASInput(RAW_ROOT / "finngen_R12_ALLERG_RHINITIS.gz", "FinnGen R12", "Allergic rhinitis", "GRCh38", "primary_6file", "available_primary"),
    GWASInput(RAW_ROOT / "finngen_R12_J10_CHRONSINUSITIS.gz", "FinnGen R12", "Chronic sinusitis", "GRCh38", "primary_6file", "available_primary"),
    GWASInput(RAW_ROOT / "finngen_R12_J10_NASALPOLYP.gz", "FinnGen R12", "Nasal polyp", "GRCh38", "primary_6file", "available_primary"),
]

SUPPORT_GWAS = [
    GWASInput(RAW_ROOT / "hum0197.v3.EUR.AR.v1.zip", "UKB+FG", "Allergic rhinitis", "GRCh37", "support_only_raw_family", "support_only_raw_family"),
    GWASInput(RAW_ROOT / "hum0197.v3.EUR.ChS.v1.zip", "UKB+FG", "Chronic sinusitis", "GRCh37", "support_only_raw_family", "support_only_raw_family"),
    GWASInput(RAW_ROOT / "hum0197.v3.EUR.NP.v1.zip", "UKB+FG", "Nasal polyp", "GRCh37", "support_only_raw_family", "support_only_raw_family"),
    GWASInput(RAW_ROOT / "hum0197.v3.META.AR.v1.zip", "BBJ+UKB+FG", "Allergic rhinitis", "GRCh37", "support_only_raw_family", "support_only_raw_family"),
    GWASInput(RAW_ROOT / "hum0197.v3.META.ChS.v1.zip", "BBJ+UKB+FG", "Chronic sinusitis", "GRCh37", "support_only_raw_family", "support_only_raw_family"),
    GWASInput(RAW_ROOT / "hum0197.v3.META.NP.v1.zip", "BBJ+UKB+FG", "Nasal polyp", "GRCh37", "support_only_raw_family", "support_only_raw_family"),
    GWASInput(RAW_ROOT / "hum0197.v3.BBJ.Pol.v1.zip", "BBJ", "Pollinosis", "GRCh37", "support_only_raw_family", "support_only_raw_family"),
    GWASInput(RAW_ROOT / "hum0197.v3.EUR.Pol.v1.zip", "UKB+FG", "Pollinosis", "GRCh37", "support_only_raw_family", "support_only_raw_family"),
    GWASInput(RAW_ROOT / "hum0197.v3.META.Pol.v1.zip", "BBJ+UKB+FG", "Pollinosis", "GRCh37", "support_only_raw_family", "support_only_raw_family"),
    GWASInput(RAW_ROOT / "finngen_R12_J10_CHRONRHINITIS.gz", "FinnGen R12", "Chronic rhinitis, nasopharyngitis and pharyngitis", "GRCh38", "support_only_raw_family", "support_only_raw_family"),
    GWASInput(RAW_ROOT / "finngen_R12_RHINITIS_VASOMOTOR.gz", "FinnGen R12", "Vasomotor rhinitis", "GRCh38", "support_only_raw_family", "support_only_raw_family"),
    GWASInput(RAW_ROOT / "FINNGEN_ENDPOINTS_DF14_Final_2026-02-13_public.xlsx", "FinnGen R12", "Endpoint manifest", "GRCh38", "support_manifest", "support_manifest"),
]

PRIORITY_MODULE_ORDER = {
    "hla_dqa1_hla_drb1_fibro_myeloid": 1,
    "tslp_epithelial_alarm": 2,
    "tmem232_dab1_ciliated_epithelial": 3,
    "rora_adaptive_vascular": 4,
}

PRIORITY_MODULE_RATIONALE = {
    "hla_dqa1_hla_drb1_fibro_myeloid": "跨 AR 与 ChS 的桥接复用最高，但 MHC 复杂区与 class_C mapping 仍限制为 bridge support。",
    "tslp_epithelial_alarm": "主题最干净，后续若补齐 airway/epithelial QTL 或局部 LD，最容易升级出资源支撑的窄验证。",
    "tmem232_dab1_ciliated_epithelial": "具桥接价值，但来自两个 loci 与两个 build，必须先拆开资源补齐，不能直接合并成单一因果模块。",
    "rora_adaptive_vascular": "当前 compartment 最分散，adaptive 与 vascular 解释最容易过界，宜最后再升级。",
}

PHASE_STATUS_PLAN = {
    "PHASE1_QC": "OK",
    "PHASE2_LOCI": "OK",
    "PHASE3_FINE_MAPPING": "BLOCKED",
    "PHASE4_COLOC_TWAS": "BLOCKED",
    "PHASE5_H2_CELLTYPE": "PARTIAL",
    "PHASE6_BRIDGE": "OK",
}


def now_iso() -> str:
    return datetime.now(timezone.utc).astimezone(CN_TZ).isoformat(timespec="seconds")


def ensure_dirs() -> None:
    for path in [EXPERIMENT_ROOT, INPUTS_DIR, REPORTS_DIR, STATUS_DIR, SESSION_DIR, BOARD_ROOT, *PHASE_DIRS.values()]:
        path.mkdir(parents=True, exist_ok=True)


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def write_json(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def load_standardize_module():
    spec = importlib.util.spec_from_file_location("standardize_gwas_summaries", STANDARDIZE_SCRIPT)
    module = importlib.util.module_from_spec(spec)
    assert spec is not None and spec.loader is not None
    spec.loader.exec_module(module)
    return module


def preview_header(gwas: GWASInput) -> tuple[str, str, str]:
    if gwas.path.suffix == ".gz":
        with gzip.open(gwas.path, "rt", encoding="utf-8", errors="replace", newline="") as handle:
            reader = csv.reader(handle, delimiter="\t")
            header = next(reader)
            first = next(reader, [])
        return gwas.path.name, ",".join(header), " | ".join(first[:12])
    if gwas.path.suffix == ".zip":
        with zipfile.ZipFile(gwas.path) as zf:
            member = zf.namelist()[0]
            with zf.open(member) as raw:
                with gzip.GzipFile(fileobj=raw) as gz:
                    text = io.TextIOWrapper(gz, encoding="utf-8", errors="replace", newline="")
                    reader = csv.reader(text, delimiter="\t")
                    header = next(reader)
                    first = next(reader, [])
        return member, ",".join(header), " | ".join(first[:12])
    return gwas.path.name, "manifest_only", ""


def build_input_manifest(std_module) -> tuple[list[dict[str, object]], list[dict[str, object]], list[dict[str, object]]]:
    all_inputs = PRIMARY_GWAS + SUPPORT_GWAS
    manifest_rows: list[dict[str, object]] = []
    header_rows: list[dict[str, object]] = []
    mapping_rows: list[dict[str, object]] = []

    for gwas in all_inputs:
        exists = gwas.path.exists()
        size_bytes = gwas.path.stat().st_size if exists else 0
        header_member, header_preview, first_row_preview = preview_header(gwas) if exists else ("missing", "", "")
        header_fields = [field for field in header_preview.split(",") if field]
        rsid_column_present = "SNPID" in header_fields or "rsids" in header_fields
        allele_columns_present = (
            ("Allele1" in header_fields and "Allele2" in header_fields)
            or ("ref" in header_fields and "alt" in header_fields)
        )
        stat_columns_present = (
            ("BETA" in header_fields and "SE" in header_fields and "p.value" in header_fields)
            or ("beta" in header_fields and "sebeta" in header_fields and "pval" in header_fields)
        )
        standardized_name = std_module.standardized_name(gwas.path, None) if exists and gwas.path.suffix in {".gz", ".zip"} else "not_applicable_manifest_only"
        mapping_note = (
            "Expected standardized summary-stat output name only; this root records the contract but does not materialize full standardized files."
            if standardized_name != "not_applicable_manifest_only"
            else "Workbook input kept as manifest support only."
        )
        manifest_rows.append(
            {
                "raw_path": str(gwas.path),
                "file_name": gwas.path.name,
                "cohort": gwas.cohort,
                "trait": gwas.trait,
                "build": gwas.build,
                "input_lane": gwas.input_lane,
                "lane_class": gwas.lane_class,
                "exists": "yes" if exists else "no",
                "file_size_bytes": size_bytes,
                "format": gwas.path.suffix or "none",
                "upstream_usage_status": (
                    "confirmed_primary_available_lane"
                    if gwas in PRIMARY_GWAS
                    else "support_only_raw_family_not_in_confirmed_primary_6file_lane"
                ),
                "standardized_contract_name": standardized_name,
                "standardized_contract_note": mapping_note,
            }
        )
        header_rows.append(
            {
                "raw_path": str(gwas.path),
                "file_name": gwas.path.name,
                "cohort": gwas.cohort,
                "trait": gwas.trait,
                "build": gwas.build,
                "input_lane": gwas.input_lane,
                "header_member": header_member,
                "header_preview": header_preview,
                "header_field_count": len(header_fields),
                "first_row_preview": first_row_preview,
                "rsid_column_present": "yes" if rsid_column_present else "no",
                "allele_columns_present": "yes" if allele_columns_present else "no",
                "beta_se_p_columns_present": "yes" if stat_columns_present else "no",
                "sanity_note": (
                    "META/EUR support families remain separate support-only raw families and are not flattened into the primary 6-file lane."
                    if gwas.input_lane == "support_only_raw_family"
                    else "Primary lane retained at trait/cohort/build resolution."
                ),
            }
        )
        mapping_rows.append(
            {
                "raw_path": str(gwas.path),
                "file_name": gwas.path.name,
                "cohort": gwas.cohort,
                "trait": gwas.trait,
                "build": gwas.build,
                "standardized_output_name": standardized_name,
                "standardized_output_dir_contract": str(INPUTS_DIR / "standardized_contract_only"),
                "standardized_fields": ",".join(std_module.UNIFIED_FIELDS) if standardized_name != "not_applicable_manifest_only" else "manifest_only",
                "materialization_status": "contract_only_not_materialized",
            }
        )
    return manifest_rows, header_rows, mapping_rows


def build_field_dictionary(std_module) -> list[dict[str, object]]:
    field_explanations = {
        "cohort": ("analysis cohort label", "from filename", "from filename", "from filename", "yes"),
        "trait": ("trait label", "from filename", "from filename", "from filename", "yes"),
        "build": ("genome build label", "from filename", "from filename", "from filename", "yes"),
        "chr": ("chromosome", "CHR", "CHR", "#chrom", "yes"),
        "pos": ("1-based position", "POS", "POS", "pos", "yes"),
        "rsid": ("dbSNP identifier when available", "SNPID", "blank", "rsids", "recommended"),
        "ref": ("reference allele", "Allele1", "Allele1", "ref", "yes"),
        "alt": ("alternate/effect allele field as shipped", "Allele2", "Allele2", "alt", "yes"),
        "beta": ("effect size estimate", "BETA", "BETA", "beta", "yes"),
        "se": ("standard error", "SE", "SE", "sebeta", "yes"),
        "p": ("association p value", "p.value", "p.value", "pval", "yes"),
        "eaf": ("effect allele frequency", "AF_Allele2", "blank", "af_alt", "recommended"),
        "eaf_bbj": ("BBJ-specific allele frequency", "blank", "AF_Allele2_BBJ", "blank", "optional"),
        "eaf_ukb": ("UKB-specific allele frequency", "blank", "AF_Allele2_UKB", "blank", "optional"),
        "eaf_fg": ("FinnGen-specific allele frequency", "blank", "AF_Allele2_FG", "blank", "optional"),
        "eaf_cases": ("case allele frequency", "AF.Cases", "blank", "af_alt_cases", "optional"),
        "eaf_controls": ("control allele frequency", "AF.Controls", "blank", "af_alt_controls", "optional"),
        "direction": ("meta-analysis direction string", "blank", "Direction", "blank", "optional"),
        "info": ("imputation or variant quality info", "imputationInfo", "blank", "blank", "optional"),
        "n": ("sample size if shipped", "N", "blank", "blank", "optional"),
        "source_variant_id": ("source-side variant identifier", "v", "v", "chrom:pos:ref:alt", "recommended"),
        "source_file": ("raw container name", "input filename", "input filename", "input filename", "yes"),
        "source_member": ("member file name inside container", "zip member", "zip member", "input filename", "yes"),
    }
    rows = []
    for field in std_module.UNIFIED_FIELDS:
        meaning, bbj, meta, fg, required = field_explanations.get(field, ("see standardizer", "", "", "", "optional"))
        rows.append(
            {
                "unified_field": field,
                "meaning": meaning,
                "bbj_source_field": bbj,
                "meta_source_field": meta,
                "finngen_source_field": fg,
                "required_level": required,
            }
        )
    return rows


def copy_qc_phase(manifest_rows: list[dict[str, object]], header_rows: list[dict[str, object]]) -> list[Path]:
    qc_rows = read_tsv(UPSTREAM_FULLSCAN / "gwas_full_or_chunked_qc.tsv")
    header_fieldnames = list(header_rows[0].keys())
    manifest_fieldnames = list(manifest_rows[0].keys())
    write_tsv(PHASE_DIRS["qc"] / "primary_gwas_qc_summary.tsv", qc_rows, list(qc_rows[0].keys()))
    write_tsv(PHASE_DIRS["qc"] / "gwas_input_header_audit.tsv", header_rows, header_fieldnames)
    write_tsv(PHASE_DIRS["qc"] / "gwas_input_file_manifest.tsv", manifest_rows, manifest_fieldnames)

    completeness_rows = []
    for row in header_rows:
        completeness_rows.append(
            {
                "file_name": row["file_name"],
                "cohort": row["cohort"],
                "trait": row["trait"],
                "build": row["build"],
                "input_lane": row["input_lane"],
                "header_field_count": row["header_field_count"],
                "rsid_column_present": row["rsid_column_present"],
                "allele_columns_present": row["allele_columns_present"],
                "beta_se_p_columns_present": row["beta_se_p_columns_present"],
                "completeness_label": (
                    "primary_ready_for_summary_stat_qc"
                    if row["input_lane"] == "primary_6file"
                    else "support_family_present_but_not_promoted_to_primary_lane"
                ),
                "build_sanity": "kept_separate_not_flattened",
            }
        )
    completeness_path = PHASE_DIRS["qc"] / "gwas_input_completeness_audit.tsv"
    write_tsv(completeness_path, completeness_rows, list(completeness_rows[0].keys()))

    readme = """# QC Result Index

- `primary_gwas_qc_summary.tsv`: 上游 `20260701` continuation 已接受的 6 个 primary GWAS 独立 QC 行。
- `gwas_input_header_audit.tsv`: 原始文件 header / first-row / rsid / allele / beta-se-p 列位审计。
- `gwas_input_file_manifest.tsv`: trait / cohort / build / lane 冻结清单。
- `gwas_input_completeness_audit.tsv`: file-level completeness 与 build/cohort 不扁平化检查。

边界:
- 本 phase 只确认 summary-stat ingestion/harmonization/QC 合同已具备，不把 EUR/META/额外 FinnGen family 误写成 primary available lane。
"""
    write_text(PHASE_DIRS["qc"] / "README_RESULT_INDEX.md", readme)
    return [
        PHASE_DIRS["qc"] / "primary_gwas_qc_summary.tsv",
        PHASE_DIRS["qc"] / "gwas_input_header_audit.tsv",
        PHASE_DIRS["qc"] / "gwas_input_file_manifest.tsv",
        completeness_path,
        PHASE_DIRS["qc"] / "README_RESULT_INDEX.md",
    ]


def copy_loci_phase() -> list[Path]:
    lead_rows = read_tsv(UPSTREAM_FULLSCAN / "gwas_top_hits_full_or_chunked.tsv")
    locus_rows = read_tsv(UPSTREAM_FULLSCAN / "gwas_approx_independent_loci.tsv")
    mapping_rows = read_tsv(UPSTREAM_FULLSCAN / "gwas_locus_gene_mapping.tsv")

    for row in locus_rows:
        row["method_type"] = "approximate"
        row["ld_backing"] = "no"
        row["locus_method_boundary"] = "greedy grouping retained distinct from true LD clumping"

    for row in mapping_rows:
        row["causal_claim_level"] = "non_causal_mapping_only"
        row["mapping_boundary"] = "nearest/overlap/source_hint retained as class_C_or_support_only mapping"

    lead_path = PHASE_DIRS["loci"] / "lead_hits_primary6.tsv"
    loci_path = PHASE_DIRS["loci"] / "cohort_aware_locus_table_primary6.tsv"
    mapping_path = PHASE_DIRS["loci"] / "gene_mapping_primary6.tsv"
    write_tsv(lead_path, lead_rows, list(lead_rows[0].keys()))
    write_tsv(loci_path, locus_rows, list(locus_rows[0].keys()))
    write_tsv(mapping_path, mapping_rows, list(mapping_rows[0].keys()))

    grouped: dict[tuple[str, str, str], int] = defaultdict(int)
    for row in locus_rows:
        grouped[(row["trait"], row["cohort"], row["build"])] += 1
    summary_rows = [
        {
            "trait": trait,
            "cohort": cohort,
            "build": build,
            "n_approximate_loci": count,
            "method_type": "approximate",
            "ld_backing": "no",
        }
        for (trait, cohort, build), count in sorted(grouped.items())
    ]
    summary_path = PHASE_DIRS["loci"] / "cohort_aware_locus_summary.tsv"
    write_tsv(summary_path, summary_rows, list(summary_rows[0].keys()))

    readme = """# Loci Result Index

- `lead_hits_primary6.tsv`: primary 6-file lane suggestive or stronger top-hit reuse snapshot。
- `cohort_aware_locus_table_primary6.tsv`: cohort-aware locus table，显式写明 `method_type=approximate` 与 `ld_backing=no`。
- `gene_mapping_primary6.tsv`: nearest / overlap / source hint 分层 mapping，保留非因果边界。
- `cohort_aware_locus_summary.tsv`: trait / cohort / build 粒度的 approximate locus 计数。

边界:
- `approximate` 不是 `LD-backed`。
- `nearest / overlap / marker / DEG` 不是 causal proof。
"""
    write_text(PHASE_DIRS["loci"] / "README_RESULT_INDEX.md", readme)
    return [lead_path, loci_path, mapping_path, summary_path, PHASE_DIRS["loci"] / "README_RESULT_INDEX.md"]


def build_fine_mapping_phase() -> list[Path]:
    readiness_rows = []
    for gwas in PRIMARY_GWAS:
        readiness_rows.append(
            {
                "cohort": gwas.cohort,
                "trait": gwas.trait,
                "build": gwas.build,
                "input_lane": gwas.input_lane,
                "fine_mapping_status": "blocked",
                "ancestry_matched_ld_available": "no",
                "credible_set_output": "not_generated",
                "block_reason": "No ancestry-matched LD panel / plink-style asset is locally confirmed for this lane.",
                "evidence_boundary": "Existing loci remain greedy 500 kb approximate grouping and cannot be upgraded to credible sets.",
            }
        )
    readiness_path = PHASE_DIRS["fine_mapping"] / "fine_mapping_readiness.tsv"
    write_tsv(readiness_path, readiness_rows, list(readiness_rows[0].keys()))

    inventory_rows = [
        row for row in read_tsv(UPSTREAM_MODULE_RESULTS / "preflight/gwas_sc_target_module_resource_inventory_20260705.tsv")
        if row["required_resource_type"] == "ld_resource"
    ]
    inventory_path = PHASE_DIRS["fine_mapping"] / "priority_module_ld_blockers.tsv"
    write_tsv(inventory_path, inventory_rows, list(inventory_rows[0].keys()))

    readme = """# Fine-Mapping Result Index

- `fine_mapping_readiness.tsv`: 6 个 primary trait/cohort/build lane 的 fine-mapping readiness。
- `priority_module_ld_blockers.tsv`: 4 个 priority modules 的 LD 资源阻断清单。

边界:
- 没有 ancestry-matched LD 就不生成 credible set。
- 现有 approximate loci 不等于 LD clumping。
"""
    write_text(PHASE_DIRS["fine_mapping"] / "README_RESULT_INDEX.md", readme)
    return [readiness_path, inventory_path, PHASE_DIRS["fine_mapping"] / "README_RESULT_INDEX.md"]


def build_coloc_phase() -> list[Path]:
    readiness_rows = []
    for gwas in PRIMARY_GWAS:
        readiness_rows.append(
            {
                "cohort": gwas.cohort,
                "trait": gwas.trait,
                "build": gwas.build,
                "coloc_status": "blocked",
                "shared_snp_ready_qtl_available": "no",
                "output_table": "not_generated",
                "block_reason": "No shared-SNP-ready eQTL/pQTL summary resource is locally confirmed for this lane.",
            }
        )
    readiness_path = PHASE_DIRS["coloc"] / "coloc_readiness.tsv"
    write_tsv(readiness_path, readiness_rows, list(readiness_rows[0].keys()))
    inventory_rows = [
        row for row in read_tsv(UPSTREAM_MODULE_RESULTS / "preflight/gwas_sc_target_module_resource_inventory_20260705.tsv")
        if row["required_resource_type"] == "qtl_resource"
    ]
    inventory_path = PHASE_DIRS["coloc"] / "priority_module_qtl_blockers.tsv"
    write_tsv(inventory_path, inventory_rows, list(inventory_rows[0].keys()))
    readme = """# Coloc Result Index

- `coloc_readiness.tsv`: coloc 入口检查。
- `priority_module_qtl_blockers.tsv`: priority modules 的 shared-SNP-ready QTL 阻断清单。

边界:
- 没有 QTL summary 资源，不宣称 coloc 完成。
"""
    write_text(PHASE_DIRS["coloc"] / "README_RESULT_INDEX.md", readme)
    return [readiness_path, inventory_path, PHASE_DIRS["coloc"] / "README_RESULT_INDEX.md"]


def build_twas_phase() -> list[Path]:
    readiness_rows = []
    for gwas in PRIMARY_GWAS:
        readiness_rows.append(
            {
                "cohort": gwas.cohort,
                "trait": gwas.trait,
                "build": gwas.build,
                "twas_status": "blocked",
                "tissue_ancestry_matched_weights_available": "no",
                "output_table": "not_generated",
                "block_reason": "No tissue-appropriate ancestry-matched TWAS/FUSION/PrediXcan weights are locally confirmed.",
            }
        )
    readiness_path = PHASE_DIRS["twas"] / "twas_readiness.tsv"
    write_tsv(readiness_path, readiness_rows, list(readiness_rows[0].keys()))
    inventory_rows = [
        row for row in read_tsv(UPSTREAM_MODULE_RESULTS / "preflight/gwas_sc_target_module_resource_inventory_20260705.tsv")
        if row["required_resource_type"] == "twas_resource"
    ]
    inventory_path = PHASE_DIRS["twas"] / "priority_module_twas_blockers.tsv"
    write_tsv(inventory_path, inventory_rows, list(inventory_rows[0].keys()))
    readme = """# TWAS Result Index

- `twas_readiness.tsv`: TWAS 入口检查。
- `priority_module_twas_blockers.tsv`: priority modules 的 TWAS 权重阻断清单。

边界:
- 没有 tissue/ancestry-matched weights，就不写 TWAS 结果。
"""
    write_text(PHASE_DIRS["twas"] / "README_RESULT_INDEX.md", readme)
    return [readiness_path, inventory_path, PHASE_DIRS["twas"] / "README_RESULT_INDEX.md"]


def build_heritability_phase() -> list[Path]:
    rows = [
        {
            "analysis_module": "ldsc_h2",
            "status": "blocked",
            "true_output_present": "no",
            "entry_criteria": "LDSC reference LD scores + matching munged sumstats + intercept/QC pass",
            "current_blocker": "No locally confirmed LDSC reference pack or prior h2 output.",
        },
        {
            "analysis_module": "cross_trait_rg",
            "status": "blocked",
            "true_output_present": "no",
            "entry_criteria": "Two LDSC-ready munged traits + shared reference pack",
            "current_blocker": "No locally confirmed LDSC-ready reference pack in this workspace.",
        },
        {
            "analysis_module": "partitioned_h2",
            "status": "blocked",
            "true_output_present": "no",
            "entry_criteria": "BaselineLD or custom annotation pack + LDSC-ready sumstats",
            "current_blocker": "No annotation/reference pack confirmed locally.",
        },
    ]
    readiness_path = PHASE_DIRS["heritability"] / "heritability_and_genetic_architecture_readiness.tsv"
    write_tsv(readiness_path, rows, list(rows[0].keys()))
    readme = """# Heritability Result Index

- `heritability_and_genetic_architecture_readiness.tsv`: h2 / rg / partitioned h2 的入口与阻断状态。

边界:
- 没有真实 LDSC 输出时，不把 heritability 或 partitioned h2 写成完成。
"""
    write_text(PHASE_DIRS["heritability"] / "README_RESULT_INDEX.md", readme)
    return [readiness_path, PHASE_DIRS["heritability"] / "README_RESULT_INDEX.md"]


def build_celltype_phase() -> list[Path]:
    support_rows = read_tsv(UPSTREAM_FULLSCAN / "celltype_genetic_enrichment_plan_or_result.tsv")
    for row in support_rows:
        row["true_method_output_present"] = "no"
        row["support_bucket"] = "support_only_partial"
        row["resource_backed_genetic_enrichment"] = "no"
    support_path = PHASE_DIRS["celltype_enrichment"] / "celltype_enrichment_support_digest.tsv"
    write_tsv(support_path, support_rows, list(support_rows[0].keys()))

    method_rows = [
        {
            "method": "ldsc_seg",
            "status": "blocked",
            "true_output_present": "no",
            "block_reason": "Support-only table exists, but no LDSC segmentation result file is locally confirmed.",
        },
        {
            "method": "magma",
            "status": "blocked",
            "true_output_present": "no",
            "block_reason": "Support-only table exists, but no MAGMA cell-type enrichment output is locally confirmed.",
        },
        {
            "method": "scdrs",
            "status": "blocked",
            "true_output_present": "no",
            "block_reason": "Support-only table exists, but no scDRS output is locally confirmed.",
        },
        {
            "method": "scpagwas",
            "status": "blocked",
            "true_output_present": "no",
            "block_reason": "Support-only table exists, but no scPagwas output is locally confirmed.",
        },
    ]
    readiness_path = PHASE_DIRS["celltype_enrichment"] / "celltype_enrichment_method_readiness.tsv"
    write_tsv(readiness_path, method_rows, list(method_rows[0].keys()))
    readme = """# Cell-Type Enrichment Result Index

- `celltype_enrichment_support_digest.tsv`: support-only partial digest。
- `celltype_enrichment_method_readiness.tsv`: true LDSC/MAGMA/scDRS/scPagwas readiness 与阻断状态。

边界:
- `support_only_partial` 不是 true cell-type genetic enrichment。
"""
    write_text(PHASE_DIRS["celltype_enrichment"] / "README_RESULT_INDEX.md", readme)
    return [support_path, readiness_path, PHASE_DIRS["celltype_enrichment"] / "README_RESULT_INDEX.md"]


def build_bridge_phase() -> list[Path]:
    integrated_rows = read_tsv(UPSTREAM_FULLSCAN / "gwas_sc_integrated_priorities.tsv")
    exploratory_rows = [row for row in integrated_rows if row["confidence_class"] == "exploratory"]
    unsupported_rows = [row for row in integrated_rows if row["confidence_class"] == "unsupported"]
    empty_resource_rows: list[dict[str, object]] = []
    resource_fieldnames = list(integrated_rows[0].keys()) + ["resource_backed_note"]

    exploratory_path = PHASE_DIRS["bridge"] / "singlecell_bridge_exploratory_rows.tsv"
    unsupported_path = PHASE_DIRS["bridge"] / "singlecell_bridge_unsupported_rows.tsv"
    resource_path = PHASE_DIRS["bridge"] / "singlecell_bridge_resource_backed_rows.tsv"
    write_tsv(exploratory_path, exploratory_rows, list(exploratory_rows[0].keys()))
    write_tsv(unsupported_path, unsupported_rows, list(unsupported_rows[0].keys()))
    write_tsv(resource_path, empty_resource_rows, resource_fieldnames)

    bridge_digest_rows = read_tsv(UPSTREAM_MODULE_RESULTS / "bridge/gwas_trait_lineage_bridge_digest_20260705.tsv")
    bridge_digest_path = PHASE_DIRS["bridge"] / "priority_module_bridge_digest.tsv"
    write_tsv(bridge_digest_path, bridge_digest_rows, list(bridge_digest_rows[0].keys()))

    module_rows = read_tsv(UPSTREAM_MODULE_RESULTS / "modules/gwas_sc_target_module_status_20260705.tsv")
    for row in module_rows:
        row["priority_rank"] = PRIORITY_MODULE_ORDER[row["module_id"]]
        row["conservative_priority_rationale"] = PRIORITY_MODULE_RATIONALE[row["module_id"]]
        row["availability_label"] = "available_bridge_digest_but_resource_blocked_for_ld_qtl_twas_upgrade"
    module_rows = sorted(module_rows, key=lambda row: int(row["priority_rank"]))
    module_status_path = PHASE_DIRS["bridge"] / "priority_module_summary.tsv"
    write_tsv(module_status_path, module_rows, list(module_rows[0].keys()))

    class_counts = Counter(row["confidence_class"] for row in integrated_rows)
    split_rows = [
        {"bridge_bucket": "exploratory", "n_rows": class_counts.get("exploratory", 0), "meaning": "可消费的 bridge support rows，但不是 causal proof"},
        {"bridge_bucket": "unsupported", "n_rows": class_counts.get("unsupported", 0), "meaning": "当前没有足够 bridge support 的 rows"},
        {"bridge_bucket": "resource_backed", "n_rows": 0, "meaning": "当前本地没有 LD/QTL/TWAS 支撑升级出来的 rows"},
    ]
    split_path = PHASE_DIRS["bridge"] / "bridge_bucket_summary.tsv"
    write_tsv(split_path, split_rows, list(split_rows[0].keys()))

    readme = """# Bridge Result Index

- `singlecell_bridge_exploratory_rows.tsv`: exploratory bridge support rows。
- `singlecell_bridge_unsupported_rows.tsv`: unsupported rows。
- `singlecell_bridge_resource_backed_rows.tsv`: resource-backed rows；当前为空表，用于显式区分“没有”而不是“忘了写”。
- `priority_module_bridge_digest.tsv`: 4 个 priority modules 的 bridge digest。
- `priority_module_summary.tsv`: 4 个 modules 的保守优先级、阻断状态与 next step。
- `bridge_bucket_summary.tsv`: 三类 rows 计数。

边界:
- `bridge support` 不是 `causal cell state`。
- priority modules 在没有 LD/QTL/TWAS 时保持 `bridge_support_only`。
"""
    write_text(PHASE_DIRS["bridge"] / "README_RESULT_INDEX.md", readme)
    return [
        exploratory_path,
        unsupported_path,
        resource_path,
        bridge_digest_path,
        module_status_path,
        split_path,
        PHASE_DIRS["bridge"] / "README_RESULT_INDEX.md",
    ]


def write_inputs_contracts(std_module, manifest_rows: list[dict[str, object]], field_rows: list[dict[str, object]], mapping_rows: list[dict[str, object]]) -> list[Path]:
    manifest_path = INPUTS_DIR / "gwas_trait_cohort_build_manifest.tsv"
    field_path = INPUTS_DIR / "gwas_field_dictionary.tsv"
    mapping_path = INPUTS_DIR / "gwas_raw_to_standardized_mapping.tsv"
    write_tsv(manifest_path, manifest_rows, list(manifest_rows[0].keys()))
    write_tsv(field_path, field_rows, list(field_rows[0].keys()))
    write_tsv(mapping_path, mapping_rows, list(mapping_rows[0].keys()))

    summary_contract = f"""# Summary-Stat Mainline Workflow Contract

本 root 默认主线是 `summary-stat based post-GWAS workflow`。

固定输入:
- primary 6-file lane: BBJ AR / ChS / NP + FinnGen R12 AR / ChS / NP
- support-only raw families: EUR / META / Pollinosis / additional FinnGen rhinitis families / endpoint workbook

固定流程:
1. ingestion + harmonization
2. QC
3. lead hits + cohort-aware approximate loci
4. gene mapping
5. fine-mapping (仅当 ancestry-matched LD 到位)
6. coloc (仅当 shared-SNP-ready QTL 到位)
7. TWAS (仅当 tissue/ancestry-matched weights 到位)
8. heritability / genetic architecture
9. cell-type enrichment
10. single-cell bridge digest

统一字段:
- {", ".join(std_module.UNIFIED_FIELDS)}

边界:
- cohort/build 不提前合并。
- nearest/overlap/source-hint mapping 只记为 class_C/support layer。
- 没有真实 LD/QTL/TWAS/LDSC 输出时，不宣称对应 phase 完成。
"""
    summary_path = INPUTS_DIR / "summary_stat_mainline_workflow_contract.md"
    write_text(summary_path, summary_contract)

    genotype_contract = """# Genotype-First Workflow Contract

状态: `not_applicable_current_inputs`

本轮当前本地确认的主输入是 summary statistics，而不是 VCF/PLINK genotype 资产。

预留流程:
1. sample QC
2. variant QC
3. LD pruning
4. PCA / population structure
5. association testing
6. Manhattan / QQ

激活条件:
- 新增真实 genotype 输入，例如 VCF / BGEN / PLINK bed/bim/fam。
- 同时具备样本表型、covariates、build 信息与可重复的 association contract。

在这些输入补齐前，本分支只保留 workflow contract，不执行分析。
"""
    genotype_path = INPUTS_DIR / "genotype_first_workflow_contract.md"
    write_text(genotype_path, genotype_contract)

    optional_rows = [
        {
            "module": "MR",
            "default_execution_status": "not_run_entry_only",
            "entry_criteria": "GWAS + harmonized exposure/outcome instruments + ancestry/build compatibility + sensitivity analyses",
            "current_reason_not_run": "This root prioritizes the conventional post-GWAS core before causal inference branches.",
        },
        {
            "module": "PRS",
            "default_execution_status": "not_run_entry_only",
            "entry_criteria": "Individual-level genotype target cohort or externally scored target data + training/validation split",
            "current_reason_not_run": "No genotype-first target cohort is in the current confirmed input lane.",
        },
        {
            "module": "drug_target_pQTL_bridge",
            "default_execution_status": "not_run_entry_only",
            "entry_criteria": "Shared-SNP-ready pQTL / drug-target resources + locus-matched support",
            "current_reason_not_run": "No qualifying pQTL/drug-target resource is locally confirmed in this root.",
        },
    ]
    optional_path = INPUTS_DIR / "optional_post_gwas_branch_entry_criteria.tsv"
    write_tsv(optional_path, optional_rows, list(optional_rows[0].keys()))

    return [manifest_path, field_path, mapping_path, summary_path, genotype_path, optional_path]


def write_session_note(name: str, title: str, outputs: list[Path], status_label: str, decision: str) -> Path:
    text = f"""# {title}

- phase_status: {status_label}
- generated_at: {now_iso()}
- author: {AUTHOR}
- upstream_sources:
  - {UPSTREAM_REMOTE_ROOT}
  - {UPSTREAM_CONTINUE_ROOT}
  - {UPSTREAM_MODULE_ROOT}
- outputs:
{chr(10).join(f"  - {path}" for path in outputs)}
- decision:
  - {decision}
"""
    path = SESSION_DIR / name
    write_text(path, text)
    return path


def write_status_files(phase_outputs: dict[str, list[Path]], phase_notes: dict[str, Path]) -> list[Path]:
    summary_rows = []
    written_paths = []
    phase_descriptions = {
        "PHASE1_QC": "summary-stat ingestion + QC 已完整落盘",
        "PHASE2_LOCI": "lead hits / approximate loci / mapping 已完整落盘",
        "PHASE3_FINE_MAPPING": "无 ancestry-matched LD，credible set 不生成",
        "PHASE4_COLOC_TWAS": "无 shared-SNP-ready QTL 与 TWAS weights",
        "PHASE5_H2_CELLTYPE": "cell-type support digest 已有，但 true h2 / enrichment methods 仍 blocked",
        "PHASE6_BRIDGE": "bridge digest 与 priority module summary 已落盘，且边界已固定",
    }
    for phase_key, label in PHASE_STATUS_PLAN.items():
        outputs_exist = all(path.exists() for path in phase_outputs[phase_key])
        note_exists = phase_notes[phase_key].exists()
        if label == "OK" and not (outputs_exist and note_exists):
            raise RuntimeError(f"{phase_key} cannot be OK without durable outputs and session note")
        file_path = STATUS_DIR / f"{phase_key}_{label}.md"
        write_text(
            file_path,
            f"# {phase_key}_{label}\n\n- phase: {phase_key}\n- status: {label}\n- generated_at: {now_iso()}\n- outputs_exist: {'yes' if outputs_exist else 'no'}\n- session_note_exists: {'yes' if note_exists else 'no'}\n- note: {phase_descriptions[phase_key]}\n",
        )
        written_paths.append(file_path)
        summary_rows.append(
            {
                "phase": phase_key,
                "status": label,
                "outputs_exist": "yes" if outputs_exist else "no",
                "session_note_exists": "yes" if note_exists else "no",
                "status_file": str(file_path),
            }
        )
    summary_path = STATUS_DIR / "gwas_phase_status.tsv"
    write_tsv(summary_path, summary_rows, list(summary_rows[0].keys()))
    written_paths.append(summary_path)

    genotype_note = """# GENOTYPE_FIRST_NOT_APPLICABLE_CURRENT_INPUTS

- branch: genotype_first
- status: not_applicable_current_inputs
- reason: 当前本地确认主输入为 summary statistics，未提供 VCF/PLINK genotype lane。
"""
    genotype_path = STATUS_DIR / "GENOTYPE_FIRST_NOT_APPLICABLE_CURRENT_INPUTS.md"
    write_text(genotype_path, genotype_note)
    written_paths.append(genotype_path)
    return written_paths


def write_root_readme() -> Path:
    text = f"""# Airway GWAS-only Standard Workflow Continuation

这个 root 只负责 airway GWAS-native 与 post-GWAS 常规流程，不负责单细胞 L3 主线改图。

上游只读证据:
- {UPSTREAM_REMOTE_ROOT}
- {UPSTREAM_CONTINUE_ROOT}
- {UPSTREAM_MODULE_ROOT}

当前主线:
- summary-stat based post-GWAS workflow

预留分支:
- genotype-first workflow contract only

phase status 规则:
- 只有 phase durable 结果文件与 session note 同时存在，phase 才允许写 `OK`。

priority modules:
1. HLA-DQA1/HLA-DRB1
2. TSLP
3. TMEM232 + DAB1
4. RORA
"""
    path = EXPERIMENT_ROOT / "README.md"
    write_text(path, text)
    return path


def write_metadata() -> Path:
    text = f"""exp_id: airway_gwas_only_standard_workflow_{DATE_TAG}
title: Airway GWAS-only standard workflow continuation
mode: experiment
status: in_progress
created_at: {now_iso()}
updated_at: {now_iso()}
owner: {AUTHOR}
journal_root: docs/experiments
script_roots:
  - script/py/non_unified_airway/workflow
output_root: {EXPERIMENT_ROOT}
upstream_roots:
  - {UPSTREAM_REMOTE_ROOT}
  - {UPSTREAM_CONTINUE_ROOT}
  - {UPSTREAM_MODULE_ROOT}
"""
    path = EXPERIMENT_ROOT / "metadata.yaml"
    write_text(path, text)
    return path


def write_report() -> Path:
    phase_rows = read_tsv(STATUS_DIR / "gwas_phase_status.tsv")
    phase_lines = "\n".join(
        f"| {row['phase']} | {row['status']} | {row['outputs_exist']} | {row['session_note_exists']} |"
        for row in phase_rows
    )
    report = f"""# GWAS-only 常规流程重计划执行报告

生成时间: {now_iso()}

## 一、GWAS-native completed

本次新 root 已把当前 airway GWAS 的 primary 6-file summary-stat 主线重新收束为一个独立 continuation root，并且保留旧根只读：

- ingestion + harmonization contract 已固定在 `inputs/`
- QC phase 已为 6 个 primary GWAS 各保留独立 QC 行
- lead hits / approximate loci / gene mapping 已按 trait/cohort/build 粒度落盘
- bridge phase 已把 exploratory / unsupported / resource-backed 三类 rows 分开保存

| Phase | Status | Outputs Exist | Session Note Exists |
|---|---|---|---|
{phase_lines}

## 二、resource-blocked conventional modules

以下常规 post-GWAS 模块已在仓库内占位，但当前仍应诚实写成 resource-blocked：

- fine-mapping: 缺 ancestry-matched LD；不能把 greedy 500 kb grouping 当成 LD clumping，也不能伪造 credible set。
- coloc: 缺 shared-SNP-ready molecular QTL summary。
- TWAS: 缺 tissue/ancestry-matched weights。
- heritability / genetic architecture: 缺 LDSC reference / annotation pack 与真实输出。
- true cell-type enrichment: 现有只有 support-only partial digest，没有真实 LDSC/MAGMA/scDRS/scPagwas 输出。

## 三、single-cell bridge support only

单细胞桥接层当前只作为 downstream support layer：

- `nearest / overlap / marker / DEG` 不是 causal proof。
- `bridge support` 不是 `causal cell state`。
- 4 个 priority modules 保持 `bridge_support_only`，不因 narrative 优先级而越界升级成 causal module。

保守优先级维持为：
1. HLA-DQA1/HLA-DRB1
2. TSLP
3. TMEM232 + DAB1
4. RORA

## 四、genotype-first 分支占位

genotype-first 分支已作为 `workflow contract + not_applicable_current_inputs` 固定在本 root，但本轮不执行，因为当前本地确认主输入是 sumstats。
"""
    path = REPORTS_DIR / "gwas_only_standard_workflow_report_zh_20260710.md"
    write_text(path, report)
    return path


def render_board(board: dict) -> str:
    def render_list(items: list[str]) -> str:
        return "".join(f"<li>{html.escape(item)}</li>" for item in items)

    return f"""<!doctype html>
<html lang="zh-CN">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>{html.escape(board['title'])}</title>
  <style>
    :root {{
      --bg: #f3efe7;
      --panel: #fffaf2;
      --ink: #1f1b16;
      --muted: #655c54;
      --accent: #7c4c22;
      --line: #dccfbc;
      --warn: #8a5a00;
      --ok: #285942;
    }}
    * {{ box-sizing: border-box; }}
    body {{ margin: 0; font-family: "Source Serif 4", "Noto Serif SC", serif; color: var(--ink); background: radial-gradient(circle at top right, rgba(124,76,34,0.18), transparent 28%), linear-gradient(180deg, #fbf7f0 0%, var(--bg) 100%); }}
    main {{ max-width: 1080px; margin: 0 auto; padding: 40px 20px 72px; }}
    .hero, .card {{ background: var(--panel); border: 1px solid var(--line); border-radius: 18px; box-shadow: 0 14px 36px rgba(58, 40, 20, 0.08); }}
    .hero {{ padding: 28px; margin-bottom: 20px; }}
    .grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(280px, 1fr)); gap: 18px; }}
    .card {{ padding: 22px; }}
    h1, h2 {{ margin: 0 0 12px; line-height: 1.1; }}
    h1 {{ font-size: 2rem; }}
    h2 {{ font-size: 1.08rem; }}
    p, li {{ line-height: 1.65; color: var(--muted); }}
    ul {{ margin: 0; padding-left: 20px; }}
    .status {{ display: inline-block; margin-bottom: 12px; padding: 6px 10px; border-radius: 999px; background: rgba(40, 89, 66, 0.12); color: var(--ok); font-size: 0.92rem; }}
    code {{ font-family: "IBM Plex Mono", monospace; color: var(--accent); }}
    a {{ color: var(--accent); text-decoration: none; }}
    .meta {{ margin-top: 12px; font-size: 0.92rem; color: var(--muted); }}
  </style>
</head>
<body>
  <main>
    <section class="hero">
      <div class="status">Status: {html.escape(board['status'])}</div>
      <h1>{html.escape(board['title'])}</h1>
      <p>{html.escape(board['summary'])}</p>
      <p class="meta">Updated: {html.escape(board['updated_at'])}</p>
    </section>
    <section class="grid">
      <article class="card">
        <h2>Milestones</h2>
        <ul>{render_list(board['milestones'])}</ul>
      </article>
      <article class="card">
        <h2>Changed Files</h2>
        <ul>{render_list(board['changedFiles'])}</ul>
      </article>
      <article class="card">
        <h2>Verifications</h2>
        <ul>{render_list(board['verifications'])}</ul>
      </article>
      <article class="card">
        <h2>Blockers</h2>
        <ul>{render_list(board['blockers'])}</ul>
      </article>
      <article class="card">
        <h2>Next Steps</h2>
        <ul>{render_list(board['nextSteps'])}</ul>
      </article>
      <article class="card">
        <h2>Artifacts</h2>
        <ul>{render_list(board['artifacts'])}</ul>
      </article>
    </section>
  </main>
</body>
</html>
"""


def write_board(changed_files: list[Path], artifacts: list[Path]) -> list[Path]:
    board = {
        "title": "GWAS-only 常规流程重计划",
        "updated_at": now_iso(),
        "status": "completed_with_resource_blocked_modules_explicitly_partitioned",
        "summary": "已新建一个独立的 airway GWAS-only continuation root，把 summary-stat 主线、genotype-first 占位分支、optional post-GWAS entry criteria、phase 状态机、bridge 三分层和中文总报告一次性收束到位，同时保留 LD/QTL/TWAS/LDSC/true cell-type enrichment 的 resource-blocked 边界。",
        "milestones": [
            "冻结 primary 6-file lane 与 support-only raw families。",
            "建立新 root 目录、phase 状态机与 session notes 规则。",
            "复用 20260630 / 20260701 / 20260705 三个历史根生成 QC、loci、bridge 结果接口。",
            "为 fine-mapping / coloc / TWAS / h2 / cell-type enrichment 写出显式 blocked or partial readiness outputs。",
            "把 genotype-first 与 optional post-GWAS branches 固定成 workflow contracts。",
        ],
        "changedFiles": [str(path) for path in changed_files],
        "verifications": [
            "新 root 下 6 个 phase 目录、inputs、reports、status、session_notes 已全部生成。",
            "status/ 下已生成分 phase 状态文件，而不是单个总状态文件。",
            "bridge phase 已把 exploratory / unsupported / resource-backed 三类 rows 分开。",
            "fine-mapping / coloc / TWAS / heritability / true cell-type enrichment 都没有被越界写成完成。",
        ],
        "blockers": [
            "No ancestry-matched LD panel is locally confirmed for fine-mapping upgrades.",
            "No shared-SNP-ready QTL summary is locally confirmed for coloc.",
            "No tissue/ancestry-matched TWAS weights are locally confirmed.",
            "No real LDSC/MAGMA/scDRS/scPagwas outputs are locally confirmed.",
        ],
        "nextSteps": [
            "如果后续补到 LD 资源，优先从 TSLP 与 HLA 模块做窄升级。",
            "如果后续补到 airway/immune QTL 资源，再解锁 coloc 与 drug-target/pQTL bridge。",
            "如果后续补到 genotype lane，再从 contract 激活 genotype-first branch，而不是重设计流程。",
        ],
        "artifacts": [str(path) for path in artifacts],
    }
    board_json = BOARD_ROOT / "board.json"
    board_html = BOARD_ROOT / "index.html"
    write_json(board_json, board)
    write_text(board_html, render_board(board))
    return [board_json, board_html]


def main() -> None:
    ensure_dirs()
    std_module = load_standardize_module()

    manifest_rows, header_rows, mapping_rows = build_input_manifest(std_module)
    field_rows = build_field_dictionary(std_module)

    root_files = [write_root_readme(), write_metadata()]
    input_files = write_inputs_contracts(std_module, manifest_rows, field_rows, mapping_rows)
    qc_files = copy_qc_phase(manifest_rows, header_rows)
    loci_files = copy_loci_phase()
    fine_files = build_fine_mapping_phase()
    coloc_files = build_coloc_phase()
    twas_files = build_twas_phase()
    h2_files = build_heritability_phase()
    celltype_files = build_celltype_phase()
    bridge_files = build_bridge_phase()

    phase_outputs = {
        "PHASE1_QC": qc_files,
        "PHASE2_LOCI": loci_files,
        "PHASE3_FINE_MAPPING": fine_files,
        "PHASE4_COLOC_TWAS": coloc_files + twas_files,
        "PHASE5_H2_CELLTYPE": h2_files + celltype_files,
        "PHASE6_BRIDGE": bridge_files,
    }
    phase_notes = {
        "PHASE1_QC": write_session_note("phase1_qc_20260710.md", "Phase 1 QC note", qc_files, "OK", "6 个 primary GWAS 的 QC 与 header/completeness 审计都已 durable 化。"),
        "PHASE2_LOCI": write_session_note("phase2_loci_20260710.md", "Phase 2 loci note", loci_files, "OK", "lead hits / cohort-aware approximate loci / non-causal mapping 已 durable 化。"),
        "PHASE3_FINE_MAPPING": write_session_note("phase3_fine_mapping_20260710.md", "Phase 3 fine-mapping note", fine_files, "BLOCKED", "缺 ancestry-matched LD，故只写 readiness 与 blocker，不生成 credible sets。"),
        "PHASE4_COLOC_TWAS": write_session_note("phase4_coloc_twas_20260710.md", "Phase 4 coloc/twas note", coloc_files + twas_files, "BLOCKED", "缺 shared-SNP-ready QTL 与 tissue-matched weights，故 coloc/TWAS 只写 blocker。"),
        "PHASE5_H2_CELLTYPE": write_session_note("phase5_h2_celltype_20260710.md", "Phase 5 h2/cell-type note", h2_files + celltype_files, "PARTIAL", "support-only cell-type digest 已复用，但 true h2 / true enrichment methods 仍 blocked。"),
        "PHASE6_BRIDGE": write_session_note("phase6_bridge_20260710.md", "Phase 6 bridge note", bridge_files, "OK", "bridge digest、priority module summary 与 overclaim boundary 已完整 durable 化。"),
    }

    status_files = write_status_files(phase_outputs, phase_notes)
    report_file = write_report()

    changed_files = [Path(__file__), WORKLOG_PATH, *root_files, *input_files, *qc_files, *loci_files, *fine_files, *coloc_files, *twas_files, *h2_files, *celltype_files, *bridge_files, *phase_notes.values(), *status_files, report_file]
    board_files = write_board(changed_files, [EXPERIMENT_ROOT, report_file, STATUS_DIR / "gwas_phase_status.tsv", WORKLOG_PATH])

    output = {
        "experiment_root": str(EXPERIMENT_ROOT),
        "report": str(report_file),
        "status_summary": str(STATUS_DIR / "gwas_phase_status.tsv"),
        "board": [str(path) for path in board_files],
    }
    print(json.dumps(output, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
