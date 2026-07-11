from __future__ import annotations

import csv
import hashlib
import math
import os
import shutil
import subprocess
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
from pathlib import Path


REPO_ROOT = Path("/home/h2048")
EXPERIMENT_ROOT = REPO_ROOT / "docs/experiments/airway_gwas_only_standard_workflow_20260710"
INPUTS_DIR = EXPERIMENT_ROOT / "inputs"
RESULTS_DIR = EXPERIMENT_ROOT / "results"
REPORTS_DIR = EXPERIMENT_ROOT / "reports"
STATUS_DIR = EXPERIMENT_ROOT / "status"
SESSION_DIR = EXPERIMENT_ROOT / "session_notes"
WORKLOG_PATH = REPO_ROOT / "docs/experiments/WORKLOG-20260710.md"
SCRIPT_PATH = REPO_ROOT / "script/py/non_unified_airway/workflow/manage_airway_gwas_resource_layers_20260710.py"

RESOURCE_ROOT = REPO_ROOT / "data/gwas/reference_resources"
LAYER_ROOTS = {
    "LayerA": RESOURCE_ROOT / "layer_a_core_unlock",
    "LayerB": RESOURCE_ROOT / "layer_b_eas_extension",
    "LayerC": RESOURCE_ROOT / "layer_c_bulk_reserve",
}

MANIFEST_PATH = INPUTS_DIR / "gwas_reference_resource_manifest.tsv"
RESOURCE_STATUS_PATH = STATUS_DIR / "resource_layer_status.tsv"
REPORT_PATH = REPORTS_DIR / "gwas_reference_resource_acquisition_report_zh_20260710.md"
SESSION_NOTE_PATH = SESSION_DIR / "resource_layer_acquisition_20260710.md"
DOWNLOAD_LOG_PATH = REPORTS_DIR / "gwas_reference_resource_download_attempts_20260710.tsv"

PHASE_STATUS_PATH = STATUS_DIR / "gwas_phase_status.tsv"
PHASE3_EXPLANATION_PATH = STATUS_DIR / "PHASE3_FINE_MAPPING_BLOCKED_BY_LD.md"
PHASE4_EXPLANATION_PATH = STATUS_DIR / "PHASE4_COLOC_TWAS_BLOCKED_BY_QTL_OR_WEIGHTS.md"
PHASE5_EXPLANATION_PATH = STATUS_DIR / "PHASE5_H2_CELLTYPE_BLOCKED_BY_LDSC_REFS.md"

LAYER_A_STATUS_MD = STATUS_DIR / "RESOURCE_LAYER_A_PARTIAL.md"
LAYER_B_STATUS_MD = STATUS_DIR / "RESOURCE_LAYER_B_PENDING.md"
LAYER_C_STATUS_MD = STATUS_DIR / "RESOURCE_LAYER_C_DEFERRED.md"
PHASE5_STATUS_MD = STATUS_DIR / "PHASE5_H2_CELLTYPE_BLOCKED.md"

COLLOC_PATH = RESULTS_DIR / "coloc" / "coloc_readiness.tsv"
COLLOC_BLOCKER_PATH = RESULTS_DIR / "coloc" / "priority_module_qtl_blockers.tsv"
TWAS_PATH = RESULTS_DIR / "twas" / "twas_readiness.tsv"
TWAS_BLOCKER_PATH = RESULTS_DIR / "twas" / "priority_module_twas_blockers.tsv"
FINE_MAPPING_PATH = RESULTS_DIR / "fine_mapping" / "fine_mapping_readiness.tsv"
FINE_MAPPING_BLOCKER_PATH = RESULTS_DIR / "fine_mapping" / "priority_module_ld_blockers.tsv"
H2_PATH = RESULTS_DIR / "heritability" / "heritability_and_genetic_architecture_readiness.tsv"
CELLTYPE_PATH = RESULTS_DIR / "celltype_enrichment" / "celltype_enrichment_method_readiness.tsv"

ROOT_README_PATH = EXPERIMENT_ROOT / "README.md"
METADATA_PATH = EXPERIMENT_ROOT / "metadata.yaml"

COLLOC_INDEX_PATH = RESULTS_DIR / "coloc" / "README_RESULT_INDEX.md"
TWAS_INDEX_PATH = RESULTS_DIR / "twas" / "README_RESULT_INDEX.md"
FINE_MAPPING_INDEX_PATH = RESULTS_DIR / "fine_mapping" / "README_RESULT_INDEX.md"
H2_INDEX_PATH = RESULTS_DIR / "heritability" / "README_RESULT_INDEX.md"
CELLTYPE_INDEX_PATH = RESULTS_DIR / "celltype_enrichment" / "README_RESULT_INDEX.md"

DATE_TAG = "20260710"
AUTHOR = "Codex"
CN_TZ = timezone(timedelta(hours=8))
DOWNLOAD_TIMEOUT_SECONDS = int(os.environ.get("GWAS_DOWNLOAD_TIMEOUT_SECONDS", "7200"))
DOWNLOAD_CONNECT_TIMEOUT_SECONDS = int(os.environ.get("GWAS_DOWNLOAD_CONNECT_TIMEOUT_SECONDS", "30"))
DOWNLOAD_READ_TIMEOUT_SECONDS = int(os.environ.get("GWAS_DOWNLOAD_READ_TIMEOUT_SECONDS", "60"))
DOWNLOAD_RETRY_COUNT = int(os.environ.get("GWAS_DOWNLOAD_RETRY_COUNT", "8"))
DOWNLOAD_WAIT_RETRY_SECONDS = int(os.environ.get("GWAS_DOWNLOAD_WAIT_RETRY_SECONDS", "5"))
DOWNLOAD_LOW_SPEED_LIMIT_BYTES = int(os.environ.get("GWAS_DOWNLOAD_LOW_SPEED_LIMIT_BYTES", "1024"))
DOWNLOAD_LOW_SPEED_TIME_SECONDS = int(os.environ.get("GWAS_DOWNLOAD_LOW_SPEED_TIME_SECONDS", "120"))
DOWNLOAD_PASSES = int(os.environ.get("GWAS_DOWNLOAD_PASSES", "1"))
OFFICIAL_LISTING_COMPLETION_FRACTION = 0.8


@dataclass(frozen=True)
class Resource:
    resource_id: str
    layer: str
    module_target: str
    ancestry: str
    tissue_or_context: str
    source_url: str
    source_type: str
    expected_size_bytes: int | None
    size_class: str
    required_for_phase: str
    storage_relpath: str
    action: str
    notes: str

    @property
    def storage_path(self) -> Path:
        return RESOURCE_ROOT / self.storage_relpath


def now_iso() -> str:
    return datetime.now(timezone.utc).astimezone(CN_TZ).isoformat(timespec="seconds")


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def format_size(num_bytes: int) -> str:
    if num_bytes <= 0:
        return "0 B"
    units = ["B", "KiB", "MiB", "GiB", "TiB"]
    value = float(num_bytes)
    for unit in units:
        if value < 1024 or unit == units[-1]:
            if unit == "B":
                return f"{int(value)} {unit}"
            return f"{value:.2f} {unit}"
        value /= 1024
    return f"{num_bytes} B"


def approx_size_floor_bytes(size_class: str) -> int | None:
    prefix = "official_directory_listing_"
    if not size_class.startswith(prefix):
        return None
    token = size_class[len(prefix) :]
    if not token or token[-1] not in {"K", "M", "G"}:
        return None
    unit = token[-1]
    numeric = token[:-1].replace("_", ".")
    try:
        value = float(numeric)
    except ValueError:
        return None
    multiplier = {
        "K": 1_000,
        "M": 1_000_000,
        "G": 1_000_000_000,
    }[unit]
    return int(value * multiplier * OFFICIAL_LISTING_COMPLETION_FRACTION)


def classify_resource_file(resource: Resource) -> tuple[bool, bool, str, int]:
    if not resource.storage_path.exists():
        return False, False, "not_downloaded", 0

    observed_size = resource.storage_path.stat().st_size
    if resource.action in {"pending_extension", "deferred_not_default", "pending_locus_upgrade", "pending_manual_source_resolution"}:
        return False, False, "placeholder_note_only", observed_size

    if resource.expected_size_bytes is not None:
        if observed_size == resource.expected_size_bytes:
            return True, False, "exact_size_match", observed_size
        return False, True, "size_mismatch_needs_review", observed_size

    approx_floor = approx_size_floor_bytes(resource.size_class)
    if approx_floor is not None:
        if observed_size >= approx_floor:
            return True, False, "downloaded_against_official_listing_size_class", observed_size
        return False, True, "size_mismatch_needs_review", observed_size

    return True, False, "downloaded_without_size_validation", observed_size


def selected_resource_ids() -> set[str]:
    raw = os.environ.get("GWAS_DOWNLOAD_RESOURCE_IDS", "").strip()
    if not raw:
        return set()
    return {token.strip() for token in raw.split(",") if token.strip()}


def preset_resource_ids() -> set[str]:
    preset = os.environ.get("GWAS_DOWNLOAD_PRESET", "").strip().lower()
    presets = {
        "layera_ldsc_core": {
            "ldsc_eur_w_ld_chr",
            "ldsc_eur_baselineLD_v2_2",
            "ldsc_eur_frq",
            "ldsc_eur_weights_hm3_no_mhc",
        },
        "layera_ldsc_fast_first": {
            "ldsc_eur_weights_hm3_no_mhc",
            "ldsc_eur_w_ld_chr",
            "ldsc_eur_frq",
            "ldsc_eur_baselineLD_v2_2",
        },
        "layera_twas_core": {
            "twas_gtex_v8_mashr_eqtl",
            "twas_gtex_v8_mashr_covariance",
        },
        "layera_qtl_core": {
            "qtl_eqtlcatalogue_gtex_lung_cc",
            "qtl_eqtlcatalogue_gencord_fibro_cc",
            "qtl_eqtlcatalogue_blueprint_monocyte_cc",
            "qtl_eqtlcatalogue_cytoimmgen_cd4_cc",
        },
    }
    return presets.get(preset, set())


def should_download_resource(resource: Resource) -> bool:
    explicit_ids = selected_resource_ids()
    if explicit_ids:
        return resource.resource_id in explicit_ids
    preset_ids = preset_resource_ids()
    if preset_ids:
        return resource.resource_id in preset_ids
    return True


def downloader_for(resource: Resource) -> str:
    requested = os.environ.get("GWAS_DOWNLOAD_TOOL", "").strip().lower()
    if requested in {"wget", "curl"} and shutil.which(requested):
        return requested
    if shutil.which("wget"):
        return "wget"
    if shutil.which("curl"):
        return "curl"
    raise RuntimeError("No supported downloader found; expected wget or curl.")


def resource_sort_key(resource: Resource) -> tuple[int, int, str]:
    module_rank = {
        "ldsc_h2": 0,
        "ldsc_partitioned_h2": 1,
        "twas_weights": 2,
        "twas_covariance": 3,
        "coloc_qtl_index": 4,
        "coloc_qtl": 5,
    }.get(resource.module_target, 9)
    _, partial_present, _, observed_size = classify_resource_file(resource)
    partial_rank = 0 if partial_present else 1
    return (module_rank, partial_rank, observed_size, resource.resource_id)


def run_download(resource: Resource) -> str:
    url = resource.source_url
    dest = resource.storage_path
    dest.parent.mkdir(parents=True, exist_ok=True)
    if classify_resource_file(resource)[0]:
        return "downloaded"

    downloader = downloader_for(resource)
    for _ in range(DOWNLOAD_PASSES):
        if downloader == "curl":
            command = [
                "timeout",
                str(DOWNLOAD_TIMEOUT_SECONDS),
                "curl",
                "-L",
                "-C",
                "-",
                "--retry",
                str(DOWNLOAD_RETRY_COUNT),
                "--retry-all-errors",
                "--connect-timeout",
                str(DOWNLOAD_CONNECT_TIMEOUT_SECONDS),
                "--speed-limit",
                str(DOWNLOAD_LOW_SPEED_LIMIT_BYTES),
                "--speed-time",
                str(DOWNLOAD_LOW_SPEED_TIME_SECONDS),
                "--output",
                str(dest),
                url,
            ]
        else:
            command = [
                "timeout",
                str(DOWNLOAD_TIMEOUT_SECONDS),
                "wget",
                "-c",
                "--tries",
                str(DOWNLOAD_RETRY_COUNT),
                "--retry-connrefused",
                "--waitretry",
                str(DOWNLOAD_WAIT_RETRY_SECONDS),
                "--read-timeout",
                str(DOWNLOAD_READ_TIMEOUT_SECONDS),
                "--timeout",
                str(DOWNLOAD_CONNECT_TIMEOUT_SECONDS),
                "-O",
                str(dest),
                url,
            ]
        result = subprocess.run(command, cwd=str(REPO_ROOT))
        downloaded_ok, partial_present, _, _ = classify_resource_file(resource)
        if result.returncode == 0 and downloaded_ok:
            return "downloaded"
        if partial_present:
            continue
        if result.returncode == 0 and resource.storage_path.exists():
            return "partial_download"
    _, partial_present, _, _ = classify_resource_file(resource)
    if partial_present:
        return "partial_download"
    return "failed_download"


def build_download_queue(resources: list[Resource]) -> list[Resource]:
    queue = [
        resource
        for resource in resources
        if resource.action == "download_default" and should_download_resource(resource)
    ]
    return sorted(queue, key=resource_sort_key)


def download_default_resources(resources: list[Resource]) -> dict[str, str]:
    statuses: dict[str, str] = {}
    for resource in build_download_queue(resources):
        statuses[resource.resource_id] = run_download(resource)
    return statuses


def build_resources() -> list[Resource]:
    return [
        Resource(
            "ldsc_eur_w_ld_chr",
            "LayerA",
            "ldsc_h2",
            "EUR",
            "genome_wide_ld_score",
            "https://zenodo.org/records/18749273/files/eur_w_ld_chr.tar.gz?download=1",
            "zenodo_download",
            65933921,
            "exact_bytes_verified",
            "PHASE5_H2_CELLTYPE",
            "layer_a_core_unlock/ldsc/eur_w_ld_chr.tar.gz",
            "download_default",
            "Core EUR LDSC reference pack for univariate h2 and rg scaffolding.",
        ),
        Resource(
            "ldsc_eur_baselineLD_v2_2",
            "LayerA",
            "ldsc_partitioned_h2",
            "EUR",
            "baselineLD_v2.2",
            "https://zenodo.org/records/10515792/files/1000G_Phase3_baselineLD_v2.2_ldscores.tgz?download=1",
            "zenodo_download",
            675845447,
            "exact_bytes_verified",
            "PHASE5_H2_CELLTYPE",
            "layer_a_core_unlock/ldsc/1000G_Phase3_baselineLD_v2.2_ldscores.tgz",
            "download_default",
            "BaselineLD annotations required for partitioned h2.",
        ),
        Resource(
            "ldsc_eur_frq",
            "LayerA",
            "ldsc_partitioned_h2",
            "EUR",
            "1000G_phase3_frequency",
            "https://zenodo.org/records/10515792/files/1000G_Phase3_frq.tgz?download=1",
            "zenodo_download",
            85939688,
            "exact_bytes_verified",
            "PHASE5_H2_CELLTYPE",
            "layer_a_core_unlock/ldsc/1000G_Phase3_frq.tgz",
            "download_default",
            "EUR frequency bundle used by partitioned h2.",
        ),
        Resource(
            "ldsc_eur_weights_hm3_no_mhc",
            "LayerA",
            "ldsc_h2",
            "EUR",
            "weights_hm3_no_mhc",
            "https://zenodo.org/records/10515792/files/1000G_Phase3_weights_hm3_no_MHC.tgz?download=1",
            "zenodo_download",
            12757654,
            "exact_bytes_verified",
            "PHASE5_H2_CELLTYPE",
            "layer_a_core_unlock/ldsc/1000G_Phase3_weights_hm3_no_MHC.tgz",
            "download_default",
            "Regression weights for LDSC no-MHC runs.",
        ),
        Resource(
            "twas_gtex_v8_mashr_eqtl",
            "LayerA",
            "twas_weights",
            "EUR",
            "GTEx_v8_expression_mashr",
            "https://zenodo.org/records/3518299/files/mashr_eqtl.tar?download=1",
            "zenodo_download",
            262092800,
            "exact_bytes_verified",
            "PHASE4_COLOC_TWAS",
            "layer_a_core_unlock/twas/mashr_eqtl.tar",
            "download_default",
            "Minimal GTEx v8 mashr expression model pack for EUR-first TWAS scaffolding.",
        ),
        Resource(
            "twas_gtex_v8_mashr_covariance",
            "LayerA",
            "twas_covariance",
            "EUR",
            "GTEx_v8_expression_mashr_smultixcan_covariance",
            "https://zenodo.org/records/3518299/files/gtex_v8_expression_mashr_snp_smultixcan_covariance.txt.gz?download=1",
            "zenodo_download",
            34851462,
            "exact_bytes_verified",
            "PHASE4_COLOC_TWAS",
            "layer_a_core_unlock/twas/gtex_v8_expression_mashr_snp_smultixcan_covariance.txt.gz",
            "download_default",
            "S-MultiXcan covariance companion for mashr expression models.",
        ),
        Resource(
            "twas_gtex_v8_spredixcan_eqtl_optional",
            "LayerA",
            "twas_weights",
            "EUR",
            "GTEx_v8_spredixcan_optional_heavy",
            "https://zenodo.org/records/3518299/files/spredixcan_eqtl.tar.gz?download=1",
            "zenodo_download",
            4253551993,
            "optional_heavy_approx_4GB",
            "PHASE4_COLOC_TWAS",
            "layer_a_core_unlock/twas/spredixcan_eqtl.tar.gz",
            "deferred_optional_heavy",
            "Explicitly tracked but not part of the default first download wave.",
        ),
        Resource(
            "qtl_eqtlcatalogue_gtex_lung_cc",
            "LayerA",
            "coloc_qtl",
            "EUR",
            "GTEx_lung_cc_level",
            "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000271/QTD000271.cc.tsv.gz",
            "ebi_https_ftp",
            None,
            "official_directory_listing_764M",
            "PHASE4_COLOC_TWAS",
            "layer_a_core_unlock/qtl/QTS000015_QTD000271_lung_cc.tsv.gz",
            "download_default",
            "Targeted lung QTL pack for epithelial-facing modules; region-queryable via companion index.",
        ),
        Resource(
            "qtl_eqtlcatalogue_gtex_lung_cc_tbi",
            "LayerA",
            "coloc_qtl_index",
            "EUR",
            "GTEx_lung_cc_level_tabix_index",
            "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000271/QTD000271.cc.tsv.gz.tbi",
            "ebi_https_ftp",
            None,
            "official_directory_listing_1_4M",
            "PHASE4_COLOC_TWAS",
            "layer_a_core_unlock/qtl/QTS000015_QTD000271_lung_cc.tsv.gz.tbi",
            "download_default",
            "Tabix index for the targeted lung QTL pack.",
        ),
        Resource(
            "qtl_eqtlcatalogue_gencord_fibro_cc",
            "LayerA",
            "coloc_qtl",
            "EUR",
            "GENCORD_fibroblast_cc_level",
            "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000012/QTD000100/QTD000100.cc.tsv.gz",
            "ebi_https_ftp",
            None,
            "official_directory_listing_368M",
            "PHASE4_COLOC_TWAS",
            "layer_a_core_unlock/qtl/QTS000012_QTD000100_fibroblast_cc.tsv.gz",
            "download_default",
            "Targeted fibroblast QTL pack for HLA-DQ/DR fibroblast support.",
        ),
        Resource(
            "qtl_eqtlcatalogue_gencord_fibro_cc_tbi",
            "LayerA",
            "coloc_qtl_index",
            "EUR",
            "GENCORD_fibroblast_cc_level_tabix_index",
            "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000012/QTD000100/QTD000100.cc.tsv.gz.tbi",
            "ebi_https_ftp",
            None,
            "official_directory_listing_920K",
            "PHASE4_COLOC_TWAS",
            "layer_a_core_unlock/qtl/QTS000012_QTD000100_fibroblast_cc.tsv.gz.tbi",
            "download_default",
            "Tabix index for the targeted fibroblast QTL pack.",
        ),
        Resource(
            "qtl_eqtlcatalogue_blueprint_monocyte_cc",
            "LayerA",
            "coloc_qtl",
            "EUR",
            "BLUEPRINT_monocyte_cc_level",
            "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000002/QTD000021/QTD000021.cc.tsv.gz",
            "ebi_https_ftp",
            None,
            "official_directory_listing_1_0G",
            "PHASE4_COLOC_TWAS",
            "layer_a_core_unlock/qtl/QTS000002_QTD000021_monocyte_cc.tsv.gz",
            "download_default",
            "Targeted monocyte QTL pack for myeloid-facing support around HLA and RORA modules.",
        ),
        Resource(
            "qtl_eqtlcatalogue_blueprint_monocyte_cc_tbi",
            "LayerA",
            "coloc_qtl_index",
            "EUR",
            "BLUEPRINT_monocyte_cc_level_tabix_index",
            "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000002/QTD000021/QTD000021.cc.tsv.gz.tbi",
            "ebi_https_ftp",
            None,
            "official_directory_listing_1_5M",
            "PHASE4_COLOC_TWAS",
            "layer_a_core_unlock/qtl/QTS000002_QTD000021_monocyte_cc.tsv.gz.tbi",
            "download_default",
            "Tabix index for the targeted monocyte QTL pack.",
        ),
        Resource(
            "qtl_eqtlcatalogue_cytoimmgen_cd4_cc",
            "LayerA",
            "coloc_qtl",
            "EUR",
            "CytoImmGen_CD4_T_cell_cc_level",
            "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000041/QTD000689/QTD000689.cc.tsv.gz",
            "ebi_https_ftp",
            None,
            "official_directory_listing_186M",
            "PHASE4_COLOC_TWAS",
            "layer_a_core_unlock/qtl/QTS000041_QTD000689_cd4_naive_cc.tsv.gz",
            "download_default",
            "Targeted CD4+ T-cell QTL pack for adaptive-facing RORA support.",
        ),
        Resource(
            "qtl_eqtlcatalogue_cytoimmgen_cd4_cc_tbi",
            "LayerA",
            "coloc_qtl_index",
            "EUR",
            "CytoImmGen_CD4_T_cell_cc_level_tabix_index",
            "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000041/QTD000689/QTD000689.cc.tsv.gz.tbi",
            "ebi_https_ftp",
            None,
            "official_directory_listing_692K",
            "PHASE4_COLOC_TWAS",
            "layer_a_core_unlock/qtl/QTS000041_QTD000689_cd4_naive_cc.tsv.gz.tbi",
            "download_default",
            "Tabix index for the targeted CD4+ T-cell QTL pack.",
        ),
        Resource(
            "ldsc_eas_baselineLD_v2_2",
            "LayerB",
            "ldsc_partitioned_h2",
            "EAS",
            "baselineLD_v2.2",
            "https://zenodo.org/records/10515792/files/1000G_Phase3_EAS_baselineLD_v2.2_ldscores.tgz?download=1",
            "zenodo_download",
            568735046,
            "exact_bytes_verified",
            "PHASE5_H2_CELLTYPE",
            "layer_b_eas_extension/ldsc/1000G_Phase3_EAS_baselineLD_v2.2_ldscores.tgz",
            "pending_extension",
            "EAS partitioned h2 extension reserved for BBJ-native follow-up.",
        ),
        Resource(
            "ldsc_eas_weights_hm3_no_mhc",
            "LayerB",
            "ldsc_h2",
            "EAS",
            "weights_hm3_no_mhc",
            "https://zenodo.org/records/10515792/files/1000G_Phase3_EAS_weights_hm3_no_MHC.tgz?download=1",
            "zenodo_download",
            11470436,
            "exact_bytes_verified",
            "PHASE5_H2_CELLTYPE",
            "layer_b_eas_extension/ldsc/1000G_Phase3_EAS_weights_hm3_no_MHC.tgz",
            "pending_extension",
            "EAS LDSC regression weights reserved for BBJ-native follow-up.",
        ),
        Resource(
            "twas_eas_models_placeholder",
            "LayerB",
            "twas_weights",
            "EAS",
            "BBJ_or_EAS_matched_TWAS_models",
            "",
            "manual_source_resolution_required",
            None,
            "pending_source_resolution",
            "PHASE4_COLOC_TWAS",
            "layer_b_eas_extension/twas/README_PENDING_SOURCE_RESOLUTION.txt",
            "pending_extension",
            "Matched EAS TWAS models are not yet locked to a single official source and remain a tracked gap.",
        ),
        Resource(
            "qtl_eas_placeholder",
            "LayerB",
            "coloc_qtl",
            "EAS",
            "BBJ_or_EAS_cell_context_QTL",
            "",
            "manual_source_resolution_required",
            None,
            "pending_source_resolution",
            "PHASE4_COLOC_TWAS",
            "layer_b_eas_extension/qtl/README_PENDING_SOURCE_RESOLUTION.txt",
            "pending_extension",
            "Matched EAS QTL summaries remain a tracked gap for BBJ-native coloc.",
        ),
        Resource(
            "gtex_all_associations_bulk_reserve",
            "LayerC",
            "coloc_qtl",
            "mixed",
            "GTEx_all_associations_bulk_download",
            "https://gtexportal.org/home/datasets",
            "official_dataset_page",
            None,
            "not_for_default_download_approx_462GB",
            "PHASE4_COLOC_TWAS",
            "layer_c_bulk_reserve/README_GTEx_all_associations_deferred.txt",
            "deferred_not_default",
            "Explicit hard-stop bulk reserve; do not download by default.",
        ),
        Resource(
            "onekgenomes_raw_vcf_bulk_reserve",
            "LayerC",
            "fine_mapping_ld",
            "mixed",
            "1000G_phase3_raw_vcf_bundle",
            "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/",
            "official_directory_page",
            None,
            "locus_targeted_only_multi_10GB_plus",
            "PHASE3_FINE_MAPPING",
            "layer_c_bulk_reserve/README_1000G_raw_vcf_deferred.txt",
            "deferred_not_default",
            "Tracked as a locus-targeted-only reserve, not a default download object.",
        ),
        Resource(
            "eqtl_catalogue_full_mirror_bulk_reserve",
            "LayerC",
            "coloc_qtl",
            "mixed",
            "eQTL_Catalogue_full_mirror",
            "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/",
            "official_directory_page",
            None,
            "study_selective_only",
            "PHASE4_COLOC_TWAS",
            "layer_c_bulk_reserve/README_eqtl_catalogue_full_mirror_deferred.txt",
            "deferred_not_default",
            "Tracked as a study-selective-only reserve; full mirror is not allowed in the default lane.",
        ),
        Resource(
            "finngen_public_finemap_placeholder",
            "LayerC",
            "fine_mapping_ld",
            "EUR",
            "FinnGen_public_fine_mapping_outputs",
            "https://finngen.gitbook.io/documentation/methods/finemapping",
            "official_documentation_page",
            None,
            "pending_source_resolution",
            "PHASE3_FINE_MAPPING",
            "layer_c_bulk_reserve/fine_mapping/README_finngen_finemap_pending.txt",
            "pending_locus_upgrade",
            "Tracked as a priority locus-upgrade input; public FinnGen fine-mapping outputs should precede generic raw VCF escalation when available.",
        ),
    ]


def materialize_pending_readmes(resources: list[Resource]) -> None:
    for resource in resources:
        if resource.action in {"pending_extension", "deferred_not_default", "pending_locus_upgrade"} and not resource.storage_path.exists():
            write_text(
                resource.storage_path,
                "\n".join(
                    [
                        f"resource_id: {resource.resource_id}",
                        f"layer: {resource.layer}",
                        f"source_url: {resource.source_url or 'source_resolution_pending'}",
                        f"status: {resource.action}",
                        f"notes: {resource.notes}",
                        "",
                    ]
                ),
            )

def build_manifest_rows(resources: list[Resource], attempt_statuses: dict[str, str]) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for resource in resources:
        storage_path = resource.storage_path
        exists = storage_path.exists()
        downloaded_ok, partial_present, validation_status, observed_size_value = classify_resource_file(resource)
        observed_size_bytes = observed_size_value if exists else ""
        attempt_status = attempt_statuses.get(resource.resource_id, "")
        checksum = (
            sha256_file(storage_path)
            if exists and storage_path.is_file() and downloaded_ok
            else ""
        )

        if resource.action == "download_default":
            if downloaded_ok:
                download_status = "downloaded"
            elif partial_present:
                download_status = "partial_download_needs_resume"
            else:
                download_status = "missing_expected_download"
        elif resource.action == "deferred_optional_heavy":
            download_status = "deferred_optional_heavy"
        elif resource.action == "pending_extension":
            download_status = "pending_extension"
        elif resource.action == "deferred_not_default":
            download_status = "deferred_not_default"
        elif resource.action == "pending_locus_upgrade":
            download_status = "pending_locus_upgrade"
        else:
            download_status = "pending_manual_source_resolution"

        rows.append(
            {
                "resource_id": resource.resource_id,
                "layer": resource.layer,
                "module_target": resource.module_target,
                "ancestry": resource.ancestry,
                "tissue_or_context": resource.tissue_or_context,
                "source_url": resource.source_url,
                "source_type": resource.source_type,
                "expected_size_bytes": resource.expected_size_bytes or "",
                "size_class": resource.size_class,
                "required_for_phase": resource.required_for_phase,
                "storage_path": str(storage_path),
                "checksum_or_etag": checksum,
                "download_status": download_status,
                "validation_status": validation_status,
                "observed_size_bytes": observed_size_bytes,
                "notes": resource.notes,
            }
        )
    return rows


def build_resource_status_rows(resources: list[Resource]) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for layer in ("LayerA", "LayerB", "LayerC"):
        layer_resources = [r for r in resources if r.layer == layer]
        downloaded = []
        partial = []
        for resource in layer_resources:
            if resource.action != "download_default":
                continue
            downloaded_ok, partial_present, _, observed_size = classify_resource_file(resource)
            if downloaded_ok:
                downloaded.append((resource, observed_size))
            elif partial_present:
                partial.append((resource, observed_size))
        downloaded_bytes = sum(observed_size for _, observed_size in downloaded)
        partial_bytes = sum(observed_size for _, observed_size in partial)
        if layer == "LayerA":
            status = "OK" if len(downloaded) == len([r for r in layer_resources if r.action == "download_default"]) else "PARTIAL"
            note = (
                "Core unlock pack has exact-complete files only in the downloaded count; partial files remain explicit resume targets."
            )
        elif layer == "LayerB":
            status = "PENDING"
            note = "EAS extension stays reserved until Layer A outputs are exercised and BBJ-native sources are locked."
        else:
            status = "DEFERRED"
            note = "Bulk reserve tracked explicitly to prevent accidental large downloads."
        rows.append(
            {
                "layer": layer,
                "status": status,
                "resource_count": len(layer_resources),
                "downloaded_default_count": len(downloaded),
                "partial_default_count": len(partial),
                "downloaded_default_bytes": downloaded_bytes,
                "downloaded_default_size_human": format_size(downloaded_bytes),
                "partial_default_bytes": partial_bytes,
                "partial_default_size_human": format_size(partial_bytes),
                "note": note,
            }
        )
    return rows


def update_coloc_tables(resources: list[Resource]) -> None:
    resource_lookup = {resource.storage_path: resource for resource in resources}

    def has_complete(path: Path) -> bool:
        resource = resource_lookup.get(path)
        return classify_resource_file(resource)[0] if resource else False

    qtl_lookup = {
        "tslp_epithelial_alarm": [
            RESOURCE_ROOT / "layer_a_core_unlock/qtl/QTS000015_QTD000271_lung_cc.tsv.gz",
            RESOURCE_ROOT / "layer_a_core_unlock/qtl/QTS000015_QTD000271_lung_cc.tsv.gz.tbi",
        ],
        "tmem232_dab1_ciliated_epithelial": [
            RESOURCE_ROOT / "layer_a_core_unlock/qtl/QTS000015_QTD000271_lung_cc.tsv.gz",
            RESOURCE_ROOT / "layer_a_core_unlock/qtl/QTS000015_QTD000271_lung_cc.tsv.gz.tbi",
        ],
        "hla_dqa1_hla_drb1_fibro_myeloid": [
            RESOURCE_ROOT / "layer_a_core_unlock/qtl/QTS000012_QTD000100_fibroblast_cc.tsv.gz",
            RESOURCE_ROOT / "layer_a_core_unlock/qtl/QTS000002_QTD000021_monocyte_cc.tsv.gz",
        ],
        "rora_adaptive_vascular": [
            RESOURCE_ROOT / "layer_a_core_unlock/qtl/QTS000041_QTD000689_cd4_naive_cc.tsv.gz",
        ],
    }
    blocker_rows = []
    for module_id, paths in qtl_lookup.items():
        label = {
            "hla_dqa1_hla_drb1_fibro_myeloid": "HLA-DQA1/HLA-DRB1 -> fibro / myeloid support",
            "tslp_epithelial_alarm": "TSLP -> epithelial alarm support",
            "tmem232_dab1_ciliated_epithelial": "TMEM232 + DAB1 -> ciliated epithelial support",
            "rora_adaptive_vascular": "RORA -> adaptive / vascular support",
        }[module_id]
        all_complete = all(has_complete(path) for path in paths)
        blocker_rows.append(
            {
                "module_id": module_id,
                "theme_label": label,
                "required_resource_type": "qtl_resource",
                "resource_path": ";".join(str(path) for path in paths),
                "resource_status": (
                    "targeted_pack_downloaded_execution_pack_pending"
                    if all_complete
                    else "targeted_pack_partial_resume_needed"
                ),
                "verification_note": (
                    "Targeted cc-level QTL files and indexes are complete for this module, but locus-wide shared-SNP harmonization and execution-ready ge/region-query logic still need explicit module runs."
                    if all_complete
                    else "At least one required cc-level QTL file is still partial, so this module stays blocked before shared-SNP harmonization."
                ),
            }
        )
    write_tsv(
        COLLOC_BLOCKER_PATH,
        blocker_rows,
        ["module_id", "theme_label", "required_resource_type", "resource_path", "resource_status", "verification_note"],
    )

    rows = []
    for cohort, trait, build in [
        ("BBJ", "Allergic rhinitis", "GRCh37"),
        ("BBJ", "Chronic sinusitis", "GRCh37"),
        ("BBJ", "Nasal polyp", "GRCh37"),
        ("FinnGen R12", "Allergic rhinitis", "GRCh38"),
        ("FinnGen R12", "Chronic sinusitis", "GRCh38"),
        ("FinnGen R12", "Nasal polyp", "GRCh38"),
    ]:
        if cohort == "FinnGen R12" and all(
            has_complete(path)
            for path in [
                RESOURCE_ROOT / "layer_a_core_unlock/qtl/QTS000015_QTD000271_lung_cc.tsv.gz",
                RESOURCE_ROOT / "layer_a_core_unlock/qtl/QTS000015_QTD000271_lung_cc.tsv.gz.tbi",
                RESOURCE_ROOT / "layer_a_core_unlock/qtl/QTS000012_QTD000100_fibroblast_cc.tsv.gz",
                RESOURCE_ROOT / "layer_a_core_unlock/qtl/QTS000002_QTD000021_monocyte_cc.tsv.gz",
                RESOURCE_ROOT / "layer_a_core_unlock/qtl/QTS000041_QTD000689_cd4_naive_cc.tsv.gz",
            ]
        ):
            rows.append(
                {
                    "cohort": cohort,
                    "trait": trait,
                    "build": build,
                    "coloc_status": "partial",
                    "shared_snp_ready_qtl_available": "yes_targeted_pack",
                    "output_table": "not_generated",
                    "block_reason": "Targeted EUR cell-context QTL packs are local, but full locus-wise harmonization and explicit coloc runs are still pending.",
                }
            )
        else:
            rows.append(
                {
                    "cohort": cohort,
                    "trait": trait,
                    "build": build,
                    "coloc_status": "blocked",
                    "shared_snp_ready_qtl_available": (
                        "partial_resume_needed" if cohort == "FinnGen R12" else "no"
                    ),
                    "output_table": "not_generated",
                    "block_reason": (
                        "Targeted EUR QTL pack is still partial on disk, so FinnGen coloc remains blocked before shared-SNP harmonization."
                        if cohort == "FinnGen R12"
                        else "BBJ-native EAS QTL execution pack is still unresolved; EUR packs are tracked separately and are not promoted across ancestry for coloc."
                    ),
                }
            )
    write_tsv(
        COLLOC_PATH,
        rows,
        ["cohort", "trait", "build", "coloc_status", "shared_snp_ready_qtl_available", "output_table", "block_reason"],
    )


def update_twas_tables(resources: list[Resource]) -> None:
    twas_paths = [
        RESOURCE_ROOT / "layer_a_core_unlock/twas/mashr_eqtl.tar",
        RESOURCE_ROOT / "layer_a_core_unlock/twas/gtex_v8_expression_mashr_snp_smultixcan_covariance.txt.gz",
    ]
    resource_lookup = {resource.storage_path: resource for resource in resources}
    twas_complete = all(classify_resource_file(resource_lookup[path])[0] for path in twas_paths)
    blocker_rows = []
    for module_id, label in [
        ("hla_dqa1_hla_drb1_fibro_myeloid", "HLA-DQA1/HLA-DRB1 -> fibro / myeloid support"),
        ("tslp_epithelial_alarm", "TSLP -> epithelial alarm support"),
        ("tmem232_dab1_ciliated_epithelial", "TMEM232 + DAB1 -> ciliated epithelial support"),
        ("rora_adaptive_vascular", "RORA -> adaptive / vascular support"),
    ]:
        blocker_rows.append(
            {
                "module_id": module_id,
                "theme_label": label,
                "required_resource_type": "twas_resource",
                "resource_path": ";".join(str(path) for path in twas_paths),
                "resource_status": "weights_downloaded_execution_pending" if twas_complete else "weights_partial_resume_needed",
                "verification_note": (
                    "EUR-first mashr models and covariance are complete on disk, but tissue selection, harmonization, and per-module TWAS execution remain pending. HLA/MHC still requires special handling."
                    if twas_complete
                    else "At least one required EUR-first TWAS model file is still partial, so TWAS remains blocked before tissue selection and harmonization."
                ),
            }
        )
    write_tsv(
        TWAS_BLOCKER_PATH,
        blocker_rows,
        ["module_id", "theme_label", "required_resource_type", "resource_path", "resource_status", "verification_note"],
    )

    rows = []
    for cohort, trait, build in [
        ("BBJ", "Allergic rhinitis", "GRCh37"),
        ("BBJ", "Chronic sinusitis", "GRCh37"),
        ("BBJ", "Nasal polyp", "GRCh37"),
        ("FinnGen R12", "Allergic rhinitis", "GRCh38"),
        ("FinnGen R12", "Chronic sinusitis", "GRCh38"),
        ("FinnGen R12", "Nasal polyp", "GRCh38"),
    ]:
        if cohort == "FinnGen R12" and twas_complete:
            rows.append(
                {
                    "cohort": cohort,
                    "trait": trait,
                    "build": build,
                    "twas_status": "partial",
                    "tissue_ancestry_matched_weights_available": "yes_eur_first",
                    "output_table": "not_generated",
                    "block_reason": "GTEx v8 EUR-first mashr models are local, but tissue filtering, harmonization, and actual TWAS runs are still pending.",
                }
            )
        else:
            rows.append(
                {
                    "cohort": cohort,
                    "trait": trait,
                    "build": build,
                    "twas_status": "blocked",
                    "tissue_ancestry_matched_weights_available": (
                        "partial_resume_needed" if cohort == "FinnGen R12" else "no"
                    ),
                    "output_table": "not_generated",
                    "block_reason": (
                        "GTEx v8 EUR-first mashr files are still partial on disk, so FinnGen TWAS remains blocked before harmonization and execution."
                        if cohort == "FinnGen R12"
                        else "Matched EAS TWAS models are still unresolved; EUR models are not promoted to BBJ locus-native interpretation by default."
                    ),
                }
            )
    write_tsv(
        TWAS_PATH,
        rows,
        ["cohort", "trait", "build", "twas_status", "tissue_ancestry_matched_weights_available", "output_table", "block_reason"],
    )


def update_fine_mapping_tables(resources: list[Resource]) -> None:
    global_ref_paths = [
        RESOURCE_ROOT / "layer_a_core_unlock/ldsc/eur_w_ld_chr.tar.gz",
        RESOURCE_ROOT / "layer_a_core_unlock/ldsc/1000G_Phase3_baselineLD_v2.2_ldscores.tgz",
    ]
    resource_lookup = {resource.storage_path: resource for resource in resources}
    global_refs_complete = all(classify_resource_file(resource_lookup[path])[0] for path in global_ref_paths)
    blocker_rows = []
    for module_id, label in [
        ("hla_dqa1_hla_drb1_fibro_myeloid", "HLA-DQA1/HLA-DRB1 -> fibro / myeloid support"),
        ("tslp_epithelial_alarm", "TSLP -> epithelial alarm support"),
        ("tmem232_dab1_ciliated_epithelial", "TMEM232 + DAB1 -> ciliated epithelial support"),
        ("rora_adaptive_vascular", "RORA -> adaptive / vascular support"),
    ]:
        blocker_rows.append(
            {
                "module_id": module_id,
                "theme_label": label,
                "required_resource_type": "ld_resource",
                "resource_path": ";".join(str(path) for path in global_ref_paths),
                "resource_status": (
                    "global_ldsc_refs_downloaded_no_locus_ld"
                    if global_refs_complete
                    else "global_ldsc_refs_partial_resume_needed"
                ),
                "verification_note": (
                    "Global EUR LDSC references are complete on disk, but no locus-targeted ancestry-matched LD asset or FinnGen public fine-mapping output has been materialized for this module."
                    if global_refs_complete
                    else "Global EUR reference files are still partial on disk and no locus-targeted ancestry-matched LD asset or FinnGen public fine-mapping output has been materialized for this module."
                ),
            }
        )
    write_tsv(
        FINE_MAPPING_BLOCKER_PATH,
        blocker_rows,
        ["module_id", "theme_label", "required_resource_type", "resource_path", "resource_status", "verification_note"],
    )

    rows = []
    for cohort, trait, build in [
        ("BBJ", "Allergic rhinitis", "GRCh37"),
        ("BBJ", "Chronic sinusitis", "GRCh37"),
        ("BBJ", "Nasal polyp", "GRCh37"),
        ("FinnGen R12", "Allergic rhinitis", "GRCh38"),
        ("FinnGen R12", "Chronic sinusitis", "GRCh38"),
        ("FinnGen R12", "Nasal polyp", "GRCh38"),
    ]:
        if cohort == "FinnGen R12":
            block_reason = "Genome-wide EUR reference packs are still partial on disk, and locus-targeted LD or FinnGen-native fine-mapping objects are still missing for credible-set execution."
        else:
            block_reason = "BBJ-native EAS locus-level LD remains unresolved; genome-wide EUR references do not substitute for ancestry-matched fine-mapping LD."
        rows.append(
            {
                "cohort": cohort,
                "trait": trait,
                "build": build,
                "input_lane": "primary_6file",
                "fine_mapping_status": "blocked",
                "ancestry_matched_ld_available": "no",
                "credible_set_output": "not_generated",
                "block_reason": block_reason,
                "evidence_boundary": "Existing loci remain approximate grouping only; no credible set is claimed without locus-native LD or public fine-mapping support.",
            }
        )
    write_tsv(
        FINE_MAPPING_PATH,
        rows,
        ["cohort", "trait", "build", "input_lane", "fine_mapping_status", "ancestry_matched_ld_available", "credible_set_output", "block_reason", "evidence_boundary"],
    )


def update_h2_and_celltype_tables(resources: list[Resource]) -> None:
    resource_lookup = {resource.storage_path: resource for resource in resources}
    ldsc_required_paths = [
        RESOURCE_ROOT / "layer_a_core_unlock/ldsc/eur_w_ld_chr.tar.gz",
        RESOURCE_ROOT / "layer_a_core_unlock/ldsc/1000G_Phase3_baselineLD_v2.2_ldscores.tgz",
        RESOURCE_ROOT / "layer_a_core_unlock/ldsc/1000G_Phase3_frq.tgz",
        RESOURCE_ROOT / "layer_a_core_unlock/ldsc/1000G_Phase3_weights_hm3_no_MHC.tgz",
    ]
    ldsc_refs_complete = all(classify_resource_file(resource_lookup[path])[0] for path in ldsc_required_paths)
    write_tsv(
        H2_PATH,
        [
            {
                "analysis_module": "ldsc_h2",
                "status": "partial" if ldsc_refs_complete else "blocked",
                "true_output_present": "no",
                "entry_criteria": "LDSC reference LD scores + matching munged sumstats + intercept/QC pass",
                "current_blocker": (
                    "Layer A EUR LDSC references are complete on disk; munged sumstats, case fraction metadata, and actual LDSC runs are still pending."
                    if ldsc_refs_complete
                    else "Layer A EUR LDSC references are still partial on disk, so h2 remains blocked before munging and execution."
                ),
            },
            {
                "analysis_module": "cross_trait_rg",
                "status": "partial" if ldsc_refs_complete else "blocked",
                "true_output_present": "no",
                "entry_criteria": "Two LDSC-ready munged traits + shared reference pack",
                "current_blocker": (
                    "Shared EUR reference pack is complete on disk, but paired munged traits and explicit rg runs are still pending."
                    if ldsc_refs_complete
                    else "Shared EUR reference pack is still partial on disk, so rg remains blocked before paired trait munging."
                ),
            },
            {
                "analysis_module": "partitioned_h2",
                "status": "partial" if ldsc_refs_complete else "blocked",
                "true_output_present": "no",
                "entry_criteria": "BaselineLD or custom annotation pack + LDSC-ready sumstats",
                "current_blocker": (
                    "BaselineLD EUR pack is complete on disk, but munged sumstats plus case-control prevalence metadata are still pending."
                    if ldsc_refs_complete
                    else "BaselineLD EUR pack is still partial on disk, so partitioned h2 remains blocked before munging and prevalence metadata assembly."
                ),
            },
        ],
        ["analysis_module", "status", "true_output_present", "entry_criteria", "current_blocker"],
    )

    write_tsv(
        CELLTYPE_PATH,
        [
            {
                "method": "ldsc_seg",
                "status": "partial" if ldsc_refs_complete else "blocked",
                "true_output_present": "no",
                "block_reason": (
                    "Official LDSC EUR refs are complete on disk, but no true cell-type LDSC enrichment output has been generated yet."
                    if ldsc_refs_complete
                    else "Official LDSC EUR refs are still partial on disk, so true cell-type LDSC enrichment remains blocked."
                ),
            },
            {
                "method": "magma",
                "status": "blocked",
                "true_output_present": "no",
                "block_reason": "Support-only table exists, but no MAGMA gene-property or cell-type enrichment output is locally confirmed.",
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
        ],
        ["method", "status", "true_output_present", "block_reason"],
    )


def update_phase_status_table(resources: list[Resource]) -> None:
    resource_lookup = {resource.storage_path: resource for resource in resources}
    ldsc_required_paths = [
        RESOURCE_ROOT / "layer_a_core_unlock/ldsc/eur_w_ld_chr.tar.gz",
        RESOURCE_ROOT / "layer_a_core_unlock/ldsc/1000G_Phase3_baselineLD_v2.2_ldscores.tgz",
        RESOURCE_ROOT / "layer_a_core_unlock/ldsc/1000G_Phase3_frq.tgz",
        RESOURCE_ROOT / "layer_a_core_unlock/ldsc/1000G_Phase3_weights_hm3_no_MHC.tgz",
    ]
    ldsc_refs_complete = all(classify_resource_file(resource_lookup[path])[0] for path in ldsc_required_paths)
    write_tsv(
        PHASE_STATUS_PATH,
        [
            {
                "phase": "PHASE1_QC",
                "status": "OK",
                "outputs_exist": "yes",
                "session_note_exists": "yes",
                "status_file": str(STATUS_DIR / "PHASE1_QC_OK.md"),
            },
            {
                "phase": "PHASE2_LOCI",
                "status": "OK",
                "outputs_exist": "yes",
                "session_note_exists": "yes",
                "status_file": str(STATUS_DIR / "PHASE2_LOCI_OK.md"),
            },
            {
                "phase": "PHASE3_FINE_MAPPING",
                "status": "BLOCKED",
                "outputs_exist": "yes",
                "session_note_exists": "yes",
                "status_file": str(STATUS_DIR / "PHASE3_FINE_MAPPING_BLOCKED.md"),
            },
            {
                "phase": "PHASE4_COLOC_TWAS",
                "status": "BLOCKED",
                "outputs_exist": "yes",
                "session_note_exists": "yes",
                "status_file": str(STATUS_DIR / "PHASE4_COLOC_TWAS_BLOCKED.md"),
            },
            {
                "phase": "PHASE5_H2_CELLTYPE",
                "status": "PARTIAL" if ldsc_refs_complete else "BLOCKED",
                "outputs_exist": "yes",
                "session_note_exists": "yes",
                "status_file": str(PHASE5_STATUS_MD),
            },
            {
                "phase": "PHASE6_BRIDGE",
                "status": "OK",
                "outputs_exist": "yes",
                "session_note_exists": "yes",
                "status_file": str(STATUS_DIR / "PHASE6_BRIDGE_OK.md"),
            },
        ],
        ["phase", "status", "outputs_exist", "session_note_exists", "status_file"],
    )


def update_indexes() -> None:
    write_text(
        COLLOC_INDEX_PATH,
        "# Coloc Result Index\n\n"
        "- `coloc_readiness.tsv`: coloc 入口检查。\n"
        "- `priority_module_qtl_blockers.tsv`: priority modules 的 shared-SNP-ready QTL 阻断清单。\n\n"
        "边界:\n"
        "- 当前只落地 targeted QTL discovery/execution scaffold，不把它写成已完成 coloc。\n"
        "- `cc-level` 或 region-queryable pack 仅说明资源已到位，不等于 locus 已经完成 harmonization。\n",
    )
    write_text(
        TWAS_INDEX_PATH,
        "# TWAS Result Index\n\n"
        "- `twas_readiness.tsv`: TWAS 入口检查。\n"
        "- `priority_module_twas_blockers.tsv`: priority modules 的 TWAS 权重阻断清单。\n\n"
        "边界:\n"
        "- 当前只落地 EUR-first mashr model scaffold，不把它写成已完成 TWAS。\n"
        "- BBJ/EAS 仍要求 matched models，不能直接把 EUR 模型提升为同级证据。\n",
    )
    write_text(
        FINE_MAPPING_INDEX_PATH,
        "# Fine-Mapping Result Index\n\n"
        "- `fine_mapping_readiness.tsv`: 6 个 primary trait/cohort/build lane 的 fine-mapping readiness。\n"
        "- `priority_module_ld_blockers.tsv`: 4 个 priority modules 的 LD 资源阻断清单。\n\n"
        "边界:\n"
        "- genome-wide LDSC refs 即使完整也不等于 locus-level fine-mapping LD。\n"
        "- 现有 approximate loci 仍不等于 LD clumping 或 credible set。\n",
    )
    write_text(
        H2_INDEX_PATH,
        "# Heritability Result Index\n\n"
        "- `heritability_and_genetic_architecture_readiness.tsv`: h2 / rg / partitioned h2 的入口与阻断状态。\n\n"
        "边界:\n"
        "- 官方 LDSC refs 只有在完整落地后才解除资源阻断；没有真实 LDSC 输出时，仍不把 heritability 或 partitioned h2 写成完成。\n",
    )
    write_text(
        CELLTYPE_INDEX_PATH,
        "# Cell-Type Enrichment Result Index\n\n"
        "- `celltype_enrichment_support_digest.tsv`: support-only partial digest。\n"
        "- `celltype_enrichment_method_readiness.tsv`: true LDSC/MAGMA/scDRS/scPagwas readiness 与阻断状态。\n\n"
        "边界:\n"
        "- `support_only_partial` 不是 true cell-type genetic enrichment。\n"
        "- 官方 LDSC refs 落地只说明入口打开，不等于已生成 true enrichment output。\n",
    )


def update_readme_and_metadata() -> None:
    write_text(
        ROOT_README_PATH,
        "# Airway GWAS-only Standard Workflow Continuation\n\n"
        "这个 root 只负责 airway GWAS-native 与 post-GWAS 常规流程，不负责单细胞 L3 主线改图。\n\n"
        "上游只读证据:\n"
        "- /home/h2048/docs/experiments/airway_gwas_sc_remote_codex_20260630\n"
        "- /home/h2048/docs/experiments/airway_gwas_sc_full_continue_20260701\n"
        "- /home/h2048/docs/experiments/airway_gwas_sc_target_modules_20260705\n\n"
        "当前主线:\n"
        "- summary-stat based post-GWAS workflow\n\n"
        "预留分支:\n"
        "- genotype-first workflow contract only\n\n"
        "phase status 规则:\n"
        "- 只有 phase durable 结果文件与 session note 同时存在，phase 才允许写 `OK`。\n\n"
        "priority modules:\n"
        "1. HLA-DQA1/HLA-DRB1\n"
        "2. TSLP\n"
        "3. TMEM232 + DAB1\n"
        "4. RORA\n\n"
        "resource layer status:\n"
        "- Layer A / Core unlock: 已落地 resource manifest、状态机与下载目录；当前仅少量 index 文件完成，大体量 `LDSC EUR + TWAS minimal + targeted QTL pack` 仍以 partial/resume 为主。\n"
        "- Layer B / EAS extension: 只落 manifest 与 pending placeholders，不在本轮默认下载。\n"
        "- Layer C / bulk-reserve: 只落 deferred placeholders，明确排除 `GTEx all associations`、整库 eQTL Catalogue mirror、整套 raw 1000G VCF。\n",
    )
    write_text(
        METADATA_PATH,
        "\n".join(
            [
                "exp_id: airway_gwas_only_standard_workflow_20260710",
                "title: Airway GWAS-only standard workflow continuation",
                "mode: experiment",
                "status: in_progress",
                "created_at: 2026-07-10T00:33:22+08:00",
                f"updated_at: {now_iso()}",
                "owner: Codex",
                "journal_root: docs/experiments",
                "script_roots:",
                "  - script/py/non_unified_airway/workflow",
                "output_root: /home/h2048/docs/experiments/airway_gwas_only_standard_workflow_20260710",
                "upstream_roots:",
                "  - /home/h2048/docs/experiments/airway_gwas_sc_remote_codex_20260630",
                "  - /home/h2048/docs/experiments/airway_gwas_sc_full_continue_20260701",
                "  - /home/h2048/docs/experiments/airway_gwas_sc_target_modules_20260705",
                "resource_root: /home/h2048/data/gwas/reference_resources",
                "",
            ]
        ),
    )


def write_status_markdowns(resources: list[Resource], status_rows: list[dict[str, object]]) -> None:
    layer_a_bytes = next(row["downloaded_default_bytes"] for row in status_rows if row["layer"] == "LayerA")
    layer_a_partial_bytes = next(row["partial_default_bytes"] for row in status_rows if row["layer"] == "LayerA")
    resource_lookup = {resource.storage_path: resource for resource in resources}
    eur_ldsc_paths = [
        RESOURCE_ROOT / "layer_a_core_unlock/ldsc/eur_w_ld_chr.tar.gz",
        RESOURCE_ROOT / "layer_a_core_unlock/ldsc/1000G_Phase3_baselineLD_v2.2_ldscores.tgz",
        RESOURCE_ROOT / "layer_a_core_unlock/ldsc/1000G_Phase3_frq.tgz",
        RESOURCE_ROOT / "layer_a_core_unlock/ldsc/1000G_Phase3_weights_hm3_no_MHC.tgz",
    ]
    twas_paths = [
        RESOURCE_ROOT / "layer_a_core_unlock/twas/mashr_eqtl.tar",
        RESOURCE_ROOT / "layer_a_core_unlock/twas/gtex_v8_expression_mashr_snp_smultixcan_covariance.txt.gz",
    ]
    qtl_paths = [
        RESOURCE_ROOT / "layer_a_core_unlock/qtl/QTS000015_QTD000271_lung_cc.tsv.gz",
        RESOURCE_ROOT / "layer_a_core_unlock/qtl/QTS000015_QTD000271_lung_cc.tsv.gz.tbi",
        RESOURCE_ROOT / "layer_a_core_unlock/qtl/QTS000012_QTD000100_fibroblast_cc.tsv.gz",
        RESOURCE_ROOT / "layer_a_core_unlock/qtl/QTS000002_QTD000021_monocyte_cc.tsv.gz",
        RESOURCE_ROOT / "layer_a_core_unlock/qtl/QTS000041_QTD000689_cd4_naive_cc.tsv.gz",
    ]
    eur_ldsc_complete = all(classify_resource_file(resource_lookup[path])[0] for path in eur_ldsc_paths)
    twas_complete = all(classify_resource_file(resource_lookup[path])[0] for path in twas_paths)
    qtl_complete = all(classify_resource_file(resource_lookup[path])[0] for path in qtl_paths)
    for stale_path in [
        STATUS_DIR / "RESOURCE_LAYER_A_OK.md",
        STATUS_DIR / "PHASE5_H2_CELLTYPE_PARTIAL_LDSC_READY.md",
        STATUS_DIR / "PHASE5_H2_CELLTYPE_PARTIAL.md",
    ]:
        if stale_path.exists():
            stale_path.unlink()
    write_text(
        LAYER_A_STATUS_MD,
        "\n".join(
            [
                "# RESOURCE_LAYER_A_PARTIAL",
                "",
                f"- generated_at: {now_iso()}",
                f"- downloaded_default_bytes: {layer_a_bytes}",
                f"- downloaded_default_size_human: {format_size(int(layer_a_bytes))}",
                f"- partial_default_bytes: {layer_a_partial_bytes}",
                f"- partial_default_size_human: {format_size(int(layer_a_partial_bytes))}",
                "- note: Core unlock wave is only partially materialized under `/home/h2048/data/gwas/reference_resources/layer_a_core_unlock/`; resume is still required for the large bundles.",
                "",
            ]
        ),
    )
    write_text(
        LAYER_B_STATUS_MD,
        "\n".join(
            [
                "# RESOURCE_LAYER_B_PENDING",
                "",
                f"- generated_at: {now_iso()}",
                "- note: EAS extension remains tracked but intentionally not downloaded in this wave.",
                "",
            ]
        ),
    )
    write_text(
        LAYER_C_STATUS_MD,
        "\n".join(
            [
                "# RESOURCE_LAYER_C_DEFERRED",
                "",
                f"- generated_at: {now_iso()}",
                "- note: Bulk reserve remains deferred by policy to avoid accidental large downloads.",
                "",
            ]
        ),
    )
    write_text(
        PHASE3_EXPLANATION_PATH,
        "\n".join(
            [
                "# PHASE3 fine-mapping blocked by LD",
                "",
                f"- generated_at: {now_iso()}",
                "- state: Genome-wide EUR reference packs are only partially materialized on disk, and locus-targeted ancestry-matched LD plus FinnGen-native fine-mapping objects are still missing.",
                "- boundary: Do not promote approximate loci to credible sets.",
                "",
            ]
        ),
    )
    write_text(
        PHASE4_EXPLANATION_PATH,
        "\n".join(
            [
                "# PHASE4 coloc/TWAS blocked by QTL or weights",
                "",
                f"- generated_at: {now_iso()}",
                "- state: EUR-first TWAS weights and targeted QTL packs are still partial on disk, while BBJ-native EAS resources, full locus harmonization, and actual coloc/TWAS runs are also still pending.",
                f"- local_completion_snapshot: twas_complete={'yes' if twas_complete else 'no'}; qtl_complete={'yes' if qtl_complete else 'no'}; eur_ldsc_complete={'yes' if eur_ldsc_complete else 'no'}.",
                "- boundary: Discovery pack and execution pack remain separate; local files do not imply completed coloc/TWAS.",
                "",
            ]
        ),
    )
    write_text(
        PHASE5_STATUS_MD,
        "\n".join(
            [
                "# PHASE5_H2_CELLTYPE_BLOCKED",
                "",
                f"- generated_at: {now_iso()}",
                "- note: PHASE5 remains blocked because the required Layer A LDSC EUR reference files are still partial on disk.",
                "",
            ]
        ),
    )
    write_text(
        PHASE5_EXPLANATION_PATH,
        "\n".join(
            [
                "# PHASE5 h2/cell-type blocked by incomplete LDSC refs",
                "",
                f"- generated_at: {now_iso()}",
                "- state: Official EUR LDSC refs are only partially materialized on disk, so the reference-pack blocker is not yet cleared.",
                "- boundary: Partial files do not unlock munging, LDSC h2, partitioned h2, or true cell-type enrichment execution.",
                "",
            ]
        ),
    )


def write_report(resources: list[Resource], status_rows: list[dict[str, object]]) -> None:
    layer_a_downloaded = [r for r in resources if r.layer == "LayerA" and r.action == "download_default"]
    exact_complete_resources = [r for r in layer_a_downloaded if classify_resource_file(r)[0]]
    partial_resources = [r for r in layer_a_downloaded if classify_resource_file(r)[1]]
    exact_complete_bytes = sum(r.storage_path.stat().st_size for r in exact_complete_resources)
    partial_bytes = sum(r.storage_path.stat().st_size for r in partial_resources)
    downloaded_lines = "\n".join(
        [
            f"- `{r.resource_id}` -> `{r.storage_path}` ({format_size(r.storage_path.stat().st_size)})"
            for r in exact_complete_resources
        ]
    )
    partial_lines = "\n".join(
        [
            f"- `{r.resource_id}` -> `{r.storage_path}` ({format_size(r.storage_path.stat().st_size)})"
            for r in partial_resources
        ]
    )
    write_text(
        REPORT_PATH,
        "\n".join(
            [
                "# GWAS reference resource acquisition report",
                "",
                f"- generated_at: {now_iso()}",
                f"- author: {AUTHOR}",
                f"- Layer A exact-complete bytes: {format_size(exact_complete_bytes)}",
                f"- Layer A partial bytes: {format_size(partial_bytes)}",
                "- strategy: EUR-first genome-wide execution pack plus targeted QTL discovery/execution scaffold; BBJ/EAS and bulk reserve remain explicit but deferred.",
                "",
                "## Layer A exact-complete local files",
                downloaded_lines or "- none",
                "",
                "## Layer A partial files needing resume",
                partial_lines or "- none",
                "",
                "## Key boundaries",
                "- `GTEx all associations` stayed deferred and was not downloaded.",
                "- Full eQTL Catalogue mirror stayed deferred and was not downloaded.",
                "- Full 1000G raw VCF stayed deferred and was not downloaded.",
                "- Fine-mapping remains blocked until locus-targeted LD or FinnGen-native fine-mapping objects are materialized.",
                "",
                "## Biology-safe corrections applied",
                "- Added explicit GRCh37/GRCh38 harmonization requirement to the resource-layer contract.",
                "- Kept BBJ/EAS as a first-class locus lane in the contract, even though this wave only downloads EUR-first execution resources.",
                "- Separated targeted QTL discovery/execution scaffold from bulk GTEx all-associations downloads.",
                "- Flagged HLA/MHC as special handling rather than a naive default coloc/fine-mapping target.",
                "",
            ]
        ),
    )


def write_session_note(resources: list[Resource], attempt_statuses: dict[str, str]) -> None:
    outputs = [
        MANIFEST_PATH,
        RESOURCE_STATUS_PATH,
        REPORT_PATH,
        COLLOC_PATH,
        TWAS_PATH,
        FINE_MAPPING_PATH,
        H2_PATH,
        CELLTYPE_PATH,
    ]
    downloaded_now = sum(v == "downloaded" for v in attempt_statuses.values())
    partial_now = sum(v == "partial_download" for v in attempt_statuses.values())
    failed_now = sum(v == "failed_download" for v in attempt_statuses.values())
    if attempt_statuses:
        download_summary = (
            f"{downloaded_now} downloaded / {partial_now} partial / {failed_now} failed within bounded attempts."
        )
    else:
        download_summary = "refresh_only_no_new_transfers; existing files were reclassified without starting new downloads."
    write_text(
        SESSION_NOTE_PATH,
        "\n".join(
            [
                "# GWAS resource layer acquisition note",
                "",
                f"- generated_at: {now_iso()}",
                f"- author: {AUTHOR}",
                "- scope: Materialize Layer A core resources, track Layer B/C explicitly, and refresh phase blocker tables without over-promoting downstream results.",
                "- outputs:",
                *[f"  - {path}" for path in outputs],
                "- decisions:",
                "  - Layer A is executed as `LDSC EUR + TWAS minimal + targeted QTL pack` with best-effort bounded transfer attempts.",
                "  - BBJ/EAS remains a formal lane in the manifest but not a default download wave.",
                "  - `GTEx all associations`, full eQTL Catalogue mirror, and full raw 1000G VCF remain deferred by policy.",
                "  - HLA/MHC stays special-handling only; local resources do not upgrade it to naive default coloc/fine-mapping.",
                f"  - download_attempt_summary: {download_summary}",
                "",
            ]
        ),
    )


def write_download_attempt_log(resources: list[Resource], attempt_statuses: dict[str, str]) -> None:
    rows = []
    for resource in resources:
        if resource.action == "download_default":
            size_bytes = resource.storage_path.stat().st_size if resource.storage_path.exists() else ""
            downloaded_ok, partial_present, _, _ = classify_resource_file(resource)
            inferred_status = (
                "refresh_only_existing_downloaded"
                if downloaded_ok
                else "refresh_only_existing_partial"
                if partial_present
                else "refresh_only_missing"
            )
            rows.append(
                {
                    "resource_id": resource.resource_id,
                    "status": attempt_statuses.get(resource.resource_id, inferred_status),
                    "storage_path": str(resource.storage_path),
                    "observed_size_bytes": size_bytes,
                    "observed_size_human": format_size(size_bytes) if isinstance(size_bytes, int) else "",
                    "attempt_window_seconds": DOWNLOAD_TIMEOUT_SECONDS,
                }
            )
    write_tsv(
        DOWNLOAD_LOG_PATH,
        rows,
        ["resource_id", "status", "storage_path", "observed_size_bytes", "observed_size_human", "attempt_window_seconds"],
    )


def main() -> None:
    for path in [RESOURCE_ROOT, *LAYER_ROOTS.values(), INPUTS_DIR, REPORTS_DIR, STATUS_DIR, SESSION_DIR]:
        path.mkdir(parents=True, exist_ok=True)

    resources = build_resources()
    materialize_pending_readmes(resources)
    if os.environ.get("GWAS_RESOURCE_SKIP_DOWNLOADS") == "1":
        attempt_statuses = {}
    else:
        attempt_statuses = download_default_resources(resources)

    manifest_rows = build_manifest_rows(resources, attempt_statuses)
    write_tsv(
        MANIFEST_PATH,
        manifest_rows,
        [
            "resource_id",
            "layer",
            "module_target",
            "ancestry",
            "tissue_or_context",
            "source_url",
            "source_type",
            "expected_size_bytes",
            "size_class",
            "required_for_phase",
            "storage_path",
            "checksum_or_etag",
            "download_status",
            "validation_status",
            "observed_size_bytes",
            "notes",
        ],
    )

    status_rows = build_resource_status_rows(resources)
    write_tsv(
        RESOURCE_STATUS_PATH,
        status_rows,
        [
            "layer",
            "status",
            "resource_count",
            "downloaded_default_count",
            "partial_default_count",
            "downloaded_default_bytes",
            "downloaded_default_size_human",
            "partial_default_bytes",
            "partial_default_size_human",
            "note",
        ],
    )

    update_coloc_tables(resources)
    update_twas_tables(resources)
    update_fine_mapping_tables(resources)
    update_h2_and_celltype_tables(resources)
    update_phase_status_table(resources)
    update_indexes()
    update_readme_and_metadata()
    write_status_markdowns(resources, status_rows)
    write_report(resources, status_rows)
    write_session_note(resources, attempt_statuses)
    write_download_attempt_log(resources, attempt_statuses)


if __name__ == "__main__":
    main()
