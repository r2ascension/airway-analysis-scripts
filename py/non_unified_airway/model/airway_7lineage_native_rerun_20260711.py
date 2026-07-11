#!/usr/bin/env python3
"""Native single-object scVI/scANVI rerun for the 2026-07-11 airway 7-lineage pass."""

from __future__ import annotations

import argparse
import gc
import json
import math
import os
import site
import sys
import time
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

USER_SITE = site.getusersitepackages()
sys.path = [p for p in sys.path if p != USER_SITE and "/.local/lib/python3.10/site-packages" not in p]

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scvi
import torch
from matplotlib.colors import Normalize
from scipy import sparse
from sklearn.neighbors import KNeighborsClassifier


DATE_TAG = "20260711"
EXP_ROOT = Path("/home/h2048/docs/experiments/EXP-20260711-airway-7lineage-native-rerun")
TABLE_DIR = EXP_ROOT / "tables"
FIG_DIR = EXP_ROOT / "figures"
OUTPUT_ROOT = Path("/home/h2048/data/py/0711/airway_7lineage_native_rerun_20260711")
LOG_ROOT = Path("/home/h2048/logs/20260711/airway_7lineage_native_rerun")
REVIEW_OVERRIDE_SOURCE = Path(
    "/home/h2048/docs/experiments/EXP-20260708-airway-nonstromal-l2-rerun-after-review/tables/"
    "review_override_cells_20260708.tsv"
)
UNKNOWN = "Unknown"
RANDOM_SEED = 42
TARGET_SUM = 1e4

for _key in [
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
]:
    os.environ.setdefault(_key, "8")


EPITHELIAL_MARKERS = [
    "EPCAM", "KRT8", "KRT18", "KRT19", "KRT5", "KRT15", "SCGB1A1", "BPIFA1",
    "FOXJ1", "PIFO", "MUC1", "SFTPA1", "MUC5AC", "MUC5B", "POU2F3", "TRPM5",
    "FOXI1", "CFTR", "ATP6V1B1", "CHGA", "CHGB", "CALCA", "ASCL1", "INSM1",
    "CDC20B", "CCNO", "MCIDAS", "DEUP1", "SCGB3A1", "SCGB3A2",
]
MYELOID_MARKERS = [
    "LYZ", "FCER1G", "TYMP", "CTSS", "AIF1", "MS4A7", "FCN1", "S100A8", "S100A9",
    "C1QC", "HLA-DRA", "FCER1A", "CXCL8", "LST1", "MNDA", "VCAN", "CTSL",
]
TNK_MARKERS = [
    "CD3D", "CD3E", "TRBC1", "IL7R", "LTB", "NKG7", "GNLY", "KLRD1", "CTSW",
    "PRF1", "CCL5", "TRAC", "TYROBP", "GZMB", "GZMK", "MKI67", "TRGC1",
]
BCELL_MARKERS = [
    "CD79A", "CD79B", "MS4A1", "CD19", "CD74", "HLA-DRA", "CD22", "BANK1",
    "BLNK", "CD37", "TCL1A", "IGHD", "FCER2", "CD27", "AICDA", "BCL6", "XBP1",
    "PRDM1", "JCHAIN", "MZB1", "ITGAX", "TBX21",
]
ENDOTHELIAL_MARKERS = [
    "PECAM1", "CDH5", "KDR", "FLT1", "EMCN", "ESAM", "CLDN5", "RAMP2", "VWF",
    "PLVAP", "CA4", "ACKR1", "PROX1", "CCL21",
]
FIBROBLAST_MARKERS = [
    "COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "COL6A1", "COL6A2", "PDGFRA",
    "DPT", "C7", "CFD", "ACTA2", "TAGLN", "POSTN", "CXCL14",
]
SMC_MARKERS = [
    "ACTA2", "TAGLN", "MYH11", "CNN1", "MYLK", "DES", "RGS5", "CSPG4", "MCAM",
    "PDGFRB", "NOTCH3", "ABCC9", "KCNJ8", "COL4A1", "COL4A2",
]

STRESS_SIGNATURE_GENES = [
    "ALDH18A1", "ARFGAP1", "ASNS", "ATF3", "ATF4", "ATF6", "ATP6V0D1", "BAG3", "BANF1",
    "CALR", "CCL2", "CEBPB", "CEBPG", "CHAC1", "CKS1B", "CNOT2", "CNOT4", "CNOT6",
    "CXXC1", "DCP1A", "DCP2", "DCTN1", "DDIT4", "DDX10", "DKC1", "DNAJA4", "DNAJB9",
    "DNAJC3", "EDC4", "EDEM1", "EEF2", "EIF2AK3", "EIF2S1", "EIF4A1", "EIF4A2", "EIF4A3",
    "EIF4E", "EIF4EBP1", "EIF4G1", "ERN1", "ERO1A", "EXOC2", "EXOSC1", "EXOSC10",
    "EXOSC2", "EXOSC4", "EXOSC5", "EXOSC9", "FKBP14", "FUS", "GEMIN4", "GOSR2", "H2AX",
    "HERPUD1", "HSP90B1", "HSPA5", "HSPA9", "HYOU1", "IARS1", "IFIT1", "IGFBP1", "IMP3",
    "KDELR3", "KHSRP", "KIF5B", "LSM1", "LSM4", "MTHFD2", "NFYA", "NFYB", "NHP2", "NOLC1",
    "NOP14", "NOP56", "NPM1", "NABP1", "PAIP1", "PARN", "PDIA5", "PDIA6", "POP4", "PREB",
    "PSAT1", "RPS14", "RRP9", "SDAD1", "SEC11A", "SEC31A", "SERP1", "SHC1", "MTREX",
    "SLC1A4", "SLC30A5", "SLC7A5", "SPCS1", "SPCS3", "SRPRA", "SRPRB", "SSR1", "STC2",
    "TARS1", "TATDN2", "TSPYL2", "SKIC3", "TUBB2A", "VEGFA", "WFS1", "WIPI1", "XBP1",
    "XPOT", "YIF1A", "YWHAZ", "ZBTB17",
]
S_GENES = [
    "MCM5", "PCNA", "TYMS", "FEN1", "MCM2", "MCM4", "RRM1", "UNG", "GINS2", "MCM6",
    "CDCA7", "DTL", "PRIM1", "UHRF1", "MLF1IP", "HELLS", "RFC2", "RPA2", "NASP",
    "RAD51AP1", "GMNN", "WDR76", "SLBP", "CCNE2", "UBR7", "POLD3", "MSH2", "ATAD2",
    "RAD51", "RRM2", "CDC45", "CDC6", "EXO1", "TIPIN", "DSCC1", "BLM", "CASP8AP2",
    "USP1", "CLSPN", "POLA1", "CHAF1B", "BRIP1", "E2F8",
]
G2M_GENES = [
    "HMGB2", "CDK1", "NUSAP1", "UBE2C", "BIRC5", "TPX2", "TOP2A", "NDC80", "CKS2",
    "NUF2", "CKS1B", "MKI67", "TMPO", "CENPF", "TACC3", "FAM64A", "SMC4", "CCNB2",
    "CKAP2L", "CKAP2", "AURKB", "BUB1", "KIF11", "ANP32E", "TUBB4B", "GTSE1", "KIF20B",
    "HJURP", "CDCA3", "HN1", "CDC20", "TTK", "CDC25C", "KIF2C", "RANGAP1", "NCAPD2",
    "DLGAP5", "CDCA2", "CDCA8", "ECT2", "KIF23", "HMMR", "AURKA", "PSRC1", "ANLN",
    "LBR", "CKAP5", "CENPE", "CTCF", "NEK2", "G2E3", "GAS2L3", "CBX5", "CENPA",
]


@dataclass
class LineageConfig:
    lineage: str
    display_name: str
    input_h5ad: str
    count_carrier_h5ad: str | None
    base_script_path: str
    base_output_reference: str
    source_l2_col: str
    source_l3_col: str
    supervision_level: str
    markers: list[str]
    batch_key: str = "sample"
    categorical_covariates: list[str] = field(default_factory=lambda: ["tissue"])
    continuous_covariates: list[str] = field(default_factory=lambda: ["pct_counts_mt", "stress_score", "S_score", "G2M_score"])
    n_hvg: int = 4000
    n_latent: int = 75
    n_layers: int = 2
    n_hidden: int = 128
    dropout_rate: float = 0.2
    max_epochs_scvi: int = 400
    max_epochs_scanvi: int = 200
    batch_size: int = 256
    scvi_lr: float = 1e-3
    scanvi_lr: float = 5e-4
    encode_covariates: bool = True
    use_layer_norm: str = "both"
    use_batch_norm: str = "none"
    display_machine_name: str | None = None
    branch_display_name: str | None = None

    @property
    def output_dir(self) -> Path:
        return OUTPUT_ROOT / self.lineage

    @property
    def final_h5ad(self) -> Path:
        return self.output_dir / f"{self.lineage}_native_single_object_{DATE_TAG}.h5ad"

    @property
    def smoke_dir(self) -> Path:
        return OUTPUT_ROOT / f"{self.lineage}_smoke_test"

    @property
    def smoke_h5ad(self) -> Path:
        return self.smoke_dir / f"{self.lineage}_native_single_object_smoke_{DATE_TAG}.h5ad"


LINEAGE_CONFIGS: dict[str, LineageConfig] = {
    "bcell": LineageConfig(
        lineage="bcell",
        display_name="B cell",
        input_h5ad="/home/h2048/data/py/0508/bcell_scvi_scanvi_ref_c22_c13_c25_c14drop_20260508/bcell_reference_c22_c13_c25_c14drop_scanvi_L3_ref_20260508.h5ad",
        count_carrier_h5ad=None,
        base_script_path="/home/h2048/script/py/bcell_scvi_scanvi_ref_c22_c13_c25_c14drop_20260508.py",
        base_output_reference="/home/h2048/data/py/0508/bcell_scvi_scanvi_ref_c22_c13_c25_c14drop_20260508",
        source_l2_col="Cell_Type_L2",
        source_l3_col="cell_type_scanvi_pred",
        supervision_level="L2",
        markers=BCELL_MARKERS,
        categorical_covariates=["tissue"],
        n_latent=50,
        batch_size=256,
        max_epochs_scanvi=60,
        scanvi_lr=1e-3,
    ),
    "tnk": LineageConfig(
        lineage="tnk",
        display_name="TNK",
        input_h5ad="/home/h2048/data/py/0508/tnk_scvi_scanvi_refined_rerun_rm_choir23_28_31_41_ofa41_66_20260508/adata_tnk_scanvi_refined_rerun_rm_choir23_28_31_41_ofa41_66_20260508.h5ad",
        count_carrier_h5ad="/home/h2048/data/py/0129/tnk_analysis_unified/results/subcluster_unified_v2_20260129/adata_tnk_subclustered_FINAL_v2_0_1_20260129.h5ad",
        base_script_path="/home/h2048/script/py/tnk_scvi_scanvi_refined_rerun_rm_choir23_28_31_41_ofa41_66_20260508.py",
        base_output_reference="/home/h2048/data/py/0508/tnk_scvi_scanvi_refined_rerun_rm_choir23_28_31_41_ofa41_66_20260508",
        source_l2_col="cell_type_L2",
        source_l3_col="scanvi_label_refined",
        supervision_level="L2",
        markers=TNK_MARKERS,
        categorical_covariates=["tissue", "disease_status", "sex"],
        n_latent=75,
        batch_size=256,
    ),
    "myeloid": LineageConfig(
        lineage="myeloid",
        display_name="Myeloid",
        input_h5ad="/home/h2048/data/py/0416/myeloid_validation_optimized_cpu_rerun/adata_myeloid_refined_FINAL.h5ad",
        count_carrier_h5ad="/home/h2048/data/py/0128/myeloid_analysis_unified/results/subcluster_unified_v2_20260128/adata_myeloid_subclustered_FINAL_v2_20260128.h5ad",
        base_script_path="/home/h2048/script/py/myeloid_scvi_scanvi_v2_4_20260322.py",
        base_output_reference="/home/h2048/data/py/0416/myeloid_validation_optimized_cpu_rerun",
        source_l2_col="cell_type_L2",
        source_l3_col="cell_type_L3_refined",
        supervision_level="L2",
        markers=MYELOID_MARKERS,
        categorical_covariates=["tissue"],
        n_latent=150,
        batch_size=256,
    ),
    "endothelial": LineageConfig(
        lineage="endothelial",
        display_name="Endothelial",
        input_h5ad="/home/h2048/data/py/0508/stromal_branch_rerun_rm_endothelial6_52_20260508/endothelial/adata_endothelial_reference_v1_5_branchwise.h5ad",
        count_carrier_h5ad=None,
        base_script_path="/home/h2048/script/py/stromal_reintegration_branchwise_scvi_scanvi_20260407_v1_5.py",
        base_output_reference="/home/h2048/data/py/0508/stromal_branch_rerun_rm_endothelial6_52_20260508/endothelial",
        source_l2_col="cell_type_L2",
        source_l3_col="cell_type_L3",
        supervision_level="L3",
        markers=ENDOTHELIAL_MARKERS,
        categorical_covariates=["tissue"],
        n_latent=75,
        batch_size=256,
    ),
    "fibroblast": LineageConfig(
        lineage="fibroblast",
        display_name="Fibroblast",
        input_h5ad="/home/h2048/data/py/0508/stromal_branch_rerun_rm_endothelial6_52_20260508/fibroblast/adata_fibroblast_reference_v1_5_branchwise.h5ad",
        count_carrier_h5ad=None,
        base_script_path="/home/h2048/script/py/stromal_reintegration_branchwise_scvi_scanvi_20260407_v1_5.py",
        base_output_reference="/home/h2048/data/py/0508/stromal_branch_rerun_rm_endothelial6_52_20260508/fibroblast",
        source_l2_col="cell_type_L2",
        source_l3_col="cell_type_L3",
        supervision_level="L3",
        markers=FIBROBLAST_MARKERS,
        categorical_covariates=["tissue"],
        n_latent=75,
        batch_size=256,
    ),
    "smc": LineageConfig(
        lineage="smc",
        display_name="Mural (Smooth Muscle / Pericyte)",
        input_h5ad="/home/h2048/data/py/0508/stromal_branch_rerun_rm_endothelial6_52_20260508/smc/adata_smc_reference_v1_5_branchwise.h5ad",
        count_carrier_h5ad=None,
        base_script_path="/home/h2048/script/py/stromal_reintegration_branchwise_scvi_scanvi_20260407_v1_5.py",
        base_output_reference="/home/h2048/data/py/0508/stromal_branch_rerun_rm_endothelial6_52_20260508/smc",
        source_l2_col="cell_type_L2",
        source_l3_col="cell_type_L3",
        supervision_level="L3",
        markers=SMC_MARKERS,
        categorical_covariates=["tissue"],
        n_latent=75,
        batch_size=256,
    ),
    "epithelial": LineageConfig(
        lineage="epithelial",
        display_name="Epithelial",
        input_h5ad="/home/h2048/data/py/0508/epithelial_scanvi_rm_leiden14_17_20260508/epithelial_scanvi_rm_leiden14_17_SELF_for_R.h5ad",
        count_carrier_h5ad="/home/h2048/data/py/0508/epithelial_input_rm_leiden14_17_20260508/epithelial_with_subclusters_rm_leiden14_17_20260508.h5ad",
        base_script_path="/home/h2048/script/py/epithelial_scvi_scanvi_20260417_v2_8_gpu_for_r.py",
        base_output_reference="/home/h2048/data/py/0508/epithelial_scanvi_rm_leiden14_17_20260508",
        source_l2_col="cell_type_L2",
        source_l3_col="cell_type_L3",
        supervision_level="L2",
        markers=EPITHELIAL_MARKERS,
        categorical_covariates=["tissue"],
        n_latent=150,
        batch_size=1024,
        max_epochs_scvi=300,
        max_epochs_scanvi=120,
    ),
}

LINEAGE_ORDER = [
    "bcell", "tnk", "myeloid", "endothelial", "fibroblast", "smc", "epithelial",
]


def set_seed(seed: int = RANDOM_SEED) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)
    sc.settings.verbosity = 2
    sc.settings.n_jobs = 16
    sc.settings.set_figure_params(dpi=100, facecolor="white")
    scvi.settings.seed = seed
    scvi.settings.dl_num_workers = 0


def ensure_dirs(root: Path) -> dict[str, Path]:
    dirs = {
        "root": root,
        "scvi_model": root / "scvi_model",
        "scanvi_model": root / "scanvi_model",
        "tables": root / "tables",
        "fig_png": root / "figures" / "png",
        "fig_pdf": root / "figures" / "pdf",
        "logs": root / "logs",
    }
    for path in dirs.values():
        path.mkdir(parents=True, exist_ok=True)
    return dirs


def sparse_float32(x: Any) -> sparse.csr_matrix:
    if sparse.issparse(x):
        return x.tocsr().astype(np.float32)
    return sparse.csr_matrix(np.asarray(x, dtype=np.float32))


def compute_log1p2_full(counts: sparse.csr_matrix, target_sum: float = TARGET_SUM) -> sparse.csr_matrix:
    counts = counts.tocsr().astype(np.float32)
    cell_sums = np.asarray(counts.sum(axis=1)).ravel()
    scale = np.divide(target_sum, np.maximum(cell_sums, 1.0), out=np.ones_like(cell_sums, dtype=np.float32), where=cell_sums > 0)
    norm = sparse.diags(scale.astype(np.float32)) @ counts
    norm = norm.tocsr()
    if norm.nnz:
        norm.data = np.log1p(norm.data) / np.log(2.0)
    return norm.astype(np.float32)


def _sample_is_integer_like(x: Any) -> bool:
    block = x[: min(20, x.shape[0]), : min(20, x.shape[1])]
    if hasattr(block, "toarray"):
        block = block.toarray()
    arr = np.asarray(block)
    return bool(np.allclose(arr, np.round(arr)))


def _resolve_fullgene_counts_from_carrier(src: ad.AnnData, lineage: str) -> tuple[Any, pd.DataFrame]:
    if src.raw is not None and _sample_is_integer_like(src.raw.X):
        return src.raw.X, src.raw.var.copy()
    if "counts" in src.layers and src.layers["counts"].shape[1] == src.n_vars and _sample_is_integer_like(src.layers["counts"]):
        return src.layers["counts"], src.var.copy()
    if _sample_is_integer_like(src.X):
        return src.X, src.var.copy()
    raise ValueError(f"{lineage}: cannot identify full-gene integer counts source from count carrier")


def read_single_object_input(cfg: LineageConfig) -> ad.AnnData:
    src_ann = sc.read_h5ad(cfg.input_h5ad)
    count_path = cfg.count_carrier_h5ad or cfg.input_h5ad
    src_count = sc.read_h5ad(count_path)
    count_matrix, var_full = _resolve_fullgene_counts_from_carrier(src_count, cfg.lineage)
    target_obs = pd.Index(src_ann.obs_names.astype(str))
    count_obs = pd.Index(src_count.obs_names.astype(str))
    target_positions = count_obs.get_indexer(target_obs)
    if (target_positions < 0).any():
        missing = target_obs[target_positions < 0][:10].tolist()
        raise KeyError(f"{cfg.lineage}: count carrier missing annotation cells, examples={missing}")
    counts_full = sparse_float32(count_matrix[target_positions, :])
    obs = src_ann.obs.loc[target_obs].copy()
    full = ad.AnnData(X=counts_full.copy(), obs=obs, var=var_full.copy())
    full.var_names = pd.Index(var_full.index.astype(str))
    full.obs_names = pd.Index(obs.index.astype(str))
    full.layers["counts"] = counts_full.copy()
    full.layers["log1p2_full"] = compute_log1p2_full(full.layers["counts"])
    full.X = full.layers["log1p2_full"].copy()
    full.uns["native_single_object_source_20260711"] = {
        "annotation_h5ad": cfg.input_h5ad,
        "count_carrier_h5ad": count_path,
        "raw_present_in_annotation": bool(src_ann.raw is not None),
        "raw_present_in_count_carrier": bool(src_count.raw is not None),
        "annotation_n_obs": int(src_ann.n_obs),
        "annotation_n_vars": int(src_ann.n_vars),
        "count_carrier_n_obs": int(src_count.n_obs),
        "count_carrier_n_vars": int(src_count.n_vars),
        "fullgene_n_vars": int(full.n_vars),
    }
    return full


def load_override_table() -> pd.DataFrame:
    if not REVIEW_OVERRIDE_SOURCE.exists():
        return pd.DataFrame(
            columns=[
                "cell_id", "lineage", "review_cluster",
                "pre_review_l3_20260708", "pre_review_l2_20260708",
                "reviewed_l3_hard_20260708", "reviewed_l2_20260708",
                "review_override_cluster_20260708", "review_decision_source_20260708",
            ]
        )
    df = pd.read_csv(REVIEW_OVERRIDE_SOURCE, sep="\t")
    df["cell_id"] = df["cell_id"].astype(str)
    return df


def build_manifests() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    TABLE_DIR.mkdir(parents=True, exist_ok=True)
    override_df = load_override_table()
    manifest_rows: list[dict[str, Any]] = []
    audit_rows: list[dict[str, Any]] = []
    resolved_override_rows: list[pd.DataFrame] = []
    for lineage in LINEAGE_ORDER:
        cfg = LINEAGE_CONFIGS[lineage]
        manifest_rows.append(
            {
                "lineage": lineage,
                "display_name": cfg.display_name,
                "input_h5ad": cfg.input_h5ad,
                "count_carrier_h5ad": cfg.count_carrier_h5ad or cfg.input_h5ad,
                "base_script_path": cfg.base_script_path,
                "base_output_reference": cfg.base_output_reference,
                "source_l2_col": cfg.source_l2_col,
                "source_l3_col": cfg.source_l3_col,
                "supervision_level": cfg.supervision_level,
                "n_hvg": cfg.n_hvg,
                "n_latent": cfg.n_latent,
                "max_epochs_scvi": cfg.max_epochs_scvi,
                "max_epochs_scanvi": cfg.max_epochs_scanvi,
                "batch_size": cfg.batch_size,
            }
        )
        lineage_overrides = override_df[override_df["lineage"] == lineage].copy()
        src = sc.read_h5ad(cfg.input_h5ad, backed="r")
        obs_names = pd.Index(src.obs_names.astype(str))
        matched = pd.Index([])
        if not lineage_overrides.empty:
            matched = obs_names.intersection(lineage_overrides["cell_id"])
            lineage_overrides = lineage_overrides[lineage_overrides["cell_id"].isin(matched)].copy()
            lineage_overrides["review_override_flag_20260711"] = True
            lineage_overrides["review_override_cluster_20260711"] = lineage_overrides["review_override_cluster_20260708"].astype(str)
            lineage_overrides["review_decision_source_20260711"] = lineage_overrides["review_decision_source_20260708"].astype(str)
            lineage_overrides["cell_type_L2_reviewed_20260711"] = lineage_overrides["reviewed_l2_20260708"].astype(str)
            lineage_overrides["cell_type_L3_reviewed_20260711"] = lineage_overrides["reviewed_l3_hard_20260708"].astype(str)
            lineage_overrides["old_label_l3_20260711"] = lineage_overrides["pre_review_l3_20260708"].astype(str)
            lineage_overrides["old_label_l2_20260711"] = lineage_overrides["pre_review_l2_20260708"].astype(str)
            resolved_override_rows.append(
                lineage_overrides[
                    [
                        "cell_id",
                        "lineage",
                        "review_cluster",
                        "old_label_l3_20260711",
                        "old_label_l2_20260711",
                        "cell_type_L3_reviewed_20260711",
                        "cell_type_L2_reviewed_20260711",
                        "review_override_flag_20260711",
                        "review_override_cluster_20260711",
                        "review_decision_source_20260711",
                        "tissue",
                    ]
                ].copy()
            )
        audit_rows.append(
            {
                "lineage": lineage,
                "input_h5ad": cfg.input_h5ad,
                "n_input_cells": int(src.n_obs),
                "n_override_cells": int(override_df[override_df["lineage"] == lineage].shape[0]),
                "n_matched_override_cells": int(len(matched)),
                "n_missing_override_cells": int(override_df[override_df["lineage"] == lineage].shape[0] - len(matched)),
                "override_match_fraction": float(len(matched) / max(override_df[override_df["lineage"] == lineage].shape[0], 1)),
                "block_rerun": bool(
                    lineage in {"epithelial", "myeloid", "tnk"}
                    and override_df[override_df["lineage"] == lineage].shape[0] != len(matched)
                ),
            }
        )
        src.file.close()
    manifest_df = pd.DataFrame(manifest_rows)
    override_export = (
        pd.concat(resolved_override_rows, ignore_index=True)
        if resolved_override_rows
        else pd.DataFrame(
            columns=[
                "cell_id", "lineage", "review_cluster", "old_label_l3_20260711", "old_label_l2_20260711",
                "cell_type_L3_reviewed_20260711", "cell_type_L2_reviewed_20260711",
                "review_override_flag_20260711", "review_override_cluster_20260711",
                "review_decision_source_20260711", "tissue",
            ]
        )
    )
    audit_df = pd.DataFrame(audit_rows)
    manifest_df.to_csv(TABLE_DIR / "lineage_input_manifest_20260711.tsv", sep="\t", index=False)
    override_export.to_csv(TABLE_DIR / "review_override_cells_20260711.tsv", sep="\t", index=False)
    audit_df.to_csv(TABLE_DIR / "review_override_match_audit_20260711.tsv", sep="\t", index=False)
    return manifest_df, override_export, audit_df


def compute_qc_covariates(adata: ad.AnnData) -> None:
    adata.var["mt_20260711"] = adata.var_names.str.upper().str.startswith("MT-")
    counts = adata.layers["counts"]
    total = np.asarray(counts.sum(axis=1)).ravel()
    mt = np.asarray(counts[:, adata.var["mt_20260711"].values].sum(axis=1)).ravel() if adata.var["mt_20260711"].any() else np.zeros(adata.n_obs, dtype=np.float32)
    adata.obs["pct_counts_mt"] = np.divide(mt * 100.0, np.maximum(total, 1.0))
    stress_genes = [g for g in STRESS_SIGNATURE_GENES if g in adata.var_names]
    if len(stress_genes) >= 3:
        sc.tl.score_genes(adata, gene_list=stress_genes, score_name="stress_score", use_raw=False)
    else:
        adata.obs["stress_score"] = 0.0
    s_genes = [g for g in S_GENES if g in adata.var_names]
    g2m_genes = [g for g in G2M_GENES if g in adata.var_names]
    if len(s_genes) >= 5 and len(g2m_genes) >= 5:
        sc.tl.score_genes_cell_cycle(adata, s_genes=s_genes, g2m_genes=g2m_genes, use_raw=False)
    else:
        adata.obs["S_score"] = 0.0
        adata.obs["G2M_score"] = 0.0
        adata.obs["phase"] = "NA"


def prepare_annotations(adata: ad.AnnData, cfg: LineageConfig, overrides_20260711: pd.DataFrame) -> None:
    if cfg.source_l2_col not in adata.obs.columns:
        raise KeyError(f"{cfg.lineage}: missing source L2 column {cfg.source_l2_col}")
    if cfg.source_l3_col not in adata.obs.columns:
        raise KeyError(f"{cfg.lineage}: missing source L3 column {cfg.source_l3_col}")
    source_l2 = adata.obs[cfg.source_l2_col].astype(str).copy()
    source_l3 = adata.obs[cfg.source_l3_col].astype(str).copy()
    adata.obs["cell_type_L2_reviewed_20260711"] = source_l2.values
    adata.obs["cell_type_L3_reviewed_20260711"] = source_l3.values
    adata.obs["review_override_flag_20260711"] = False
    adata.obs["review_override_cluster_20260711"] = ""
    adata.obs["review_decision_source_20260711"] = "production_input"
    if cfg.lineage in {"epithelial", "myeloid", "tnk"}:
        override_df = overrides_20260711[overrides_20260711["lineage"] == cfg.lineage].copy()
        override_df["cell_id"] = override_df["cell_id"].astype(str)
        override_df = override_df.set_index("cell_id")
        matched = pd.Index(adata.obs_names.astype(str)).intersection(override_df.index)
        if matched.empty:
            raise RuntimeError(f"{cfg.lineage}: expected review overrides but found zero matches")
        adata.obs.loc[matched, "cell_type_L2_reviewed_20260711"] = override_df.loc[matched, "cell_type_L2_reviewed_20260711"].astype(str).values
        adata.obs.loc[matched, "cell_type_L3_reviewed_20260711"] = override_df.loc[matched, "cell_type_L3_reviewed_20260711"].astype(str).values
        adata.obs.loc[matched, "review_override_flag_20260711"] = True
        adata.obs.loc[matched, "review_override_cluster_20260711"] = override_df.loc[matched, "review_override_cluster_20260711"].astype(str).values
        adata.obs.loc[matched, "review_decision_source_20260711"] = override_df.loc[matched, "review_decision_source_20260711"].astype(str).values
    adata.obs["cell_type_L2"] = adata.obs["cell_type_L2_reviewed_20260711"].astype(str).values
    adata.obs["cell_type_L3"] = adata.obs["cell_type_L3_reviewed_20260711"].astype(str).values
    if (adata.obs["cell_type_L2"].astype(str) == UNKNOWN).any() or (adata.obs["cell_type_L3"].astype(str) == UNKNOWN).any():
        raise ValueError(f"{cfg.lineage}: final official labels contain Unknown")


def build_training_labels(adata: ad.AnnData, cfg: LineageConfig) -> None:
    adata.obs["scanvi_train_label_L2_20260711"] = adata.obs["cell_type_L2_reviewed_20260711"].astype(str).values
    adata.obs["scanvi_train_label_L3_20260711"] = adata.obs["cell_type_L3_reviewed_20260711"].astype(str).values
    adata.obs["unknown_gate_flag_20260711"] = False
    adata.obs["unknown_gate_reason_20260711"] = ""
    label_col = "scanvi_train_label_L2_20260711" if cfg.supervision_level == "L2" else "scanvi_train_label_L3_20260711"
    bad = adata.obs[label_col].astype(str).isin(["", "nan", "None"])
    if bad.any():
        adata.obs.loc[bad, label_col] = UNKNOWN
        adata.obs.loc[bad, "unknown_gate_flag_20260711"] = True
        adata.obs.loc[bad, "unknown_gate_reason_20260711"] = "missing_label"
    for col in [
        "cell_type_L2_reviewed_20260711",
        "cell_type_L3_reviewed_20260711",
        "scanvi_train_label_L2_20260711",
        "scanvi_train_label_L3_20260711",
        "cell_type_L2",
        "cell_type_L3",
    ]:
        adata.obs[col] = pd.Categorical(adata.obs[col].astype(str))


def select_hvgs(adata: ad.AnnData, cfg: LineageConfig) -> np.ndarray:
    n_top = min(cfg.n_hvg, adata.n_vars)
    cat_covariates = [x for x in [cfg.batch_key] if x in adata.obs.columns]
    hvg_method = "cell_ranger"
    try:
        if cat_covariates:
            sc.pp.highly_variable_genes(
                adata,
                layer="counts",
                batch_key=cfg.batch_key,
                n_top_genes=n_top,
                flavor="seurat_v3",
                subset=False,
            )
            hvg_method = "seurat_v3_batch"
        else:
            raise ValueError("no batch covariate")
    except Exception:
        try:
            sc.pp.highly_variable_genes(
                adata,
                layer="counts",
                n_top_genes=n_top,
                flavor="seurat_v3",
                subset=False,
            )
            hvg_method = "seurat_v3"
        except Exception:
            sc.pp.highly_variable_genes(
                adata,
                layer="counts",
                n_top_genes=n_top,
                flavor="cell_ranger",
                subset=False,
            )
            hvg_method = "cell_ranger"
    hv_col = adata.var["highly_variable"].astype(bool).copy()
    for gene in cfg.markers:
        if gene in adata.var_names:
            hv_col.loc[gene] = True
    adata.var["highly_variable_20260711"] = hv_col.values
    rank_col = pd.Series(np.nan, index=adata.var_names, dtype=float)
    if "highly_variable_rank" in adata.var.columns:
        rank_col.loc[adata.var.index] = pd.to_numeric(adata.var["highly_variable_rank"], errors="coerce").values
    else:
        selected = adata.var_names[hv_col.values]
        rank_col.loc[selected] = np.arange(len(selected), dtype=float)
    adata.var["highly_variable_rank_20260711"] = rank_col.values
    adata.uns["hvg_contract_20260711"] = {
        "method": hvg_method,
        "n_hvg_requested": int(cfg.n_hvg),
        "n_hvg_selected": int(hv_col.sum()),
        "forced_markers_present": int(sum(g in adata.var_names for g in cfg.markers)),
        "forced_markers_selected": int(sum(g in adata.var_names and bool(hv_col.loc[g]) for g in cfg.markers)),
    }
    return hv_col.values


def build_hvg_training_object(adata: ad.AnnData, hv_mask: np.ndarray) -> ad.AnnData:
    hvg = adata[:, hv_mask].copy()
    hvg.layers["counts"] = sparse_float32(hvg.layers["counts"])
    hvg.layers["log1p2_full"] = sparse_float32(hvg.layers["log1p2_full"])
    hvg.X = hvg.layers["log1p2_full"].copy()
    return hvg


def get_train_device() -> tuple[str, bool]:
    use_gpu = bool(torch.cuda.is_available())
    return ("gpu" if use_gpu else "cpu"), use_gpu


def train_models(hvg: ad.AnnData, cfg: LineageConfig, dirs: dict[str, Path], smoke_test: bool) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    label_col = "scanvi_train_label_L2_20260711" if cfg.supervision_level == "L2" else "scanvi_train_label_L3_20260711"
    hvg.obs[label_col] = pd.Categorical(hvg.obs[label_col].astype(str))
    if UNKNOWN not in hvg.obs[label_col].cat.categories:
        hvg.obs[label_col] = hvg.obs[label_col].cat.add_categories([UNKNOWN])
    categorical_covariates = [x for x in cfg.categorical_covariates if x in hvg.obs.columns]
    continuous_covariates = [x for x in cfg.continuous_covariates if x in hvg.obs.columns]
    scvi.model.SCVI.setup_anndata(
        hvg,
        layer="counts",
        batch_key=cfg.batch_key if cfg.batch_key in hvg.obs.columns else None,
        categorical_covariate_keys=categorical_covariates or None,
        continuous_covariate_keys=continuous_covariates or None,
    )
    accelerator, use_gpu = get_train_device()
    scvi_epochs = 3 if smoke_test else cfg.max_epochs_scvi
    scanvi_epochs = 3 if smoke_test else cfg.max_epochs_scanvi
    vae = scvi.model.SCVI(
        hvg,
        n_latent=cfg.n_latent,
        n_hidden=cfg.n_hidden,
        n_layers=cfg.n_layers,
        dropout_rate=cfg.dropout_rate,
        gene_likelihood="nb",
        encode_covariates=cfg.encode_covariates,
        use_layer_norm=cfg.use_layer_norm,
        use_batch_norm=cfg.use_batch_norm,
    )
    vae.train(
        max_epochs=scvi_epochs,
        batch_size=cfg.batch_size,
        train_size=0.9,
        early_stopping=not smoke_test,
        early_stopping_patience=20,
        plan_kwargs={"lr": cfg.scvi_lr},
        use_gpu=use_gpu,
    )
    x_scvi = vae.get_latent_representation()
    vae.save(str(dirs["scvi_model"]), overwrite=True)

    lvae = scvi.model.SCANVI.from_scvi_model(
        vae,
        adata=hvg,
        labels_key=label_col,
        unlabeled_category=UNKNOWN,
    )
    lvae.train(
        max_epochs=scanvi_epochs,
        batch_size=cfg.batch_size,
        train_size=0.9,
        early_stopping=not smoke_test,
        early_stopping_patience=15,
        plan_kwargs={"lr": cfg.scanvi_lr},
        use_gpu=use_gpu,
    )
    x_scanvi = lvae.get_latent_representation(hvg)
    pred = np.asarray(lvae.predict(hvg).astype(str))
    soft = lvae.predict(hvg, soft=True)
    if isinstance(soft, pd.DataFrame):
        prob = soft.values.max(axis=1).astype(np.float32)
    else:
        prob = np.asarray(soft).max(axis=1).astype(np.float32)
    lvae.save(str(dirs["scanvi_model"]), overwrite=True)

    run_meta = {
        "accelerator": accelerator,
        "use_gpu": use_gpu,
        "scvi_epochs": scvi_epochs,
        "scanvi_epochs": scanvi_epochs,
        "labels_key": label_col,
    }
    (dirs["logs"] / "train_meta.json").write_text(json.dumps(run_meta, indent=2, ensure_ascii=False), encoding="utf-8")
    return x_scvi, x_scanvi, pred, prob


def derive_pred_l3_from_latent(
    adata: ad.AnnData,
    pred_l2: np.ndarray,
    latent: np.ndarray,
    l2_col: str,
    l3_col: str,
) -> np.ndarray:
    pred_l3 = np.empty(adata.n_obs, dtype=object)
    train_l2 = adata.obs[l2_col].astype(str).to_numpy()
    train_l3 = adata.obs[l3_col].astype(str).to_numpy()
    for current_l2 in pd.unique(pred_l2):
        target_idx = np.where(pred_l2 == current_l2)[0]
        ref_idx = np.where(train_l2 == current_l2)[0]
        if len(target_idx) == 0:
            continue
        if len(ref_idx) == 0:
            pred_l3[target_idx] = train_l3[target_idx]
            continue
        ref_l3_unique = pd.unique(train_l3[ref_idx])
        if len(ref_l3_unique) == 1:
            pred_l3[target_idx] = ref_l3_unique[0]
            continue
        k = min(15, len(ref_idx))
        clf = KNeighborsClassifier(n_neighbors=max(1, k), weights="distance")
        clf.fit(latent[ref_idx], train_l3[ref_idx])
        pred_l3[target_idx] = clf.predict(latent[target_idx])
    return pred_l3.astype(str)


def map_pred_l2_from_l3(adata: ad.AnnData, pred_l3: np.ndarray, l3_col: str, l2_col: str) -> np.ndarray:
    l3_to_l2 = (
        adata.obs[[l3_col, l2_col]]
        .astype(str)
        .drop_duplicates()
        .dropna()
        .groupby(l3_col)[l2_col]
        .agg(lambda x: x.value_counts().index[0])
        .to_dict()
    )
    pred_l2 = pd.Series(pred_l3).map(l3_to_l2).fillna("NA_unmapped")
    return pred_l2.astype(str).to_numpy()


def compute_embedding_outputs(adata: ad.AnnData) -> None:
    sc.pp.neighbors(adata, use_rep="X_scanvi", n_neighbors=30, key_added="neighbors_20260711")
    sc.tl.umap(adata, neighbors_key="neighbors_20260711", random_state=RANDOM_SEED)
    sc.tl.leiden(
        adata,
        neighbors_key="neighbors_20260711",
        resolution=1.0,
        key_added="leiden_r1_0_review_20260711",
        random_state=RANDOM_SEED,
        flavor="igraph",
        directed=False,
        n_iterations=2,
    )


def save_umap(adata: ad.AnnData, color: str, title: str, png_path: Path, pdf_path: Path) -> None:
    fig, ax = plt.subplots(figsize=(8, 7))
    sc.pl.umap(
        adata,
        color=color,
        show=False,
        ax=ax,
        title=title,
        legend_loc="right margin",
        legend_fontsize=7,
    )
    fig.savefig(png_path, bbox_inches="tight", dpi=250)
    fig.savefig(pdf_path, bbox_inches="tight")
    plt.close(fig)


def save_heatmap(df: pd.DataFrame, title: str, png_path: Path, pdf_path: Path) -> None:
    fig, ax = plt.subplots(figsize=(max(5, df.shape[1] * 0.45), max(4, df.shape[0] * 0.35)))
    im = ax.imshow(df.values, aspect="auto", cmap="viridis", norm=Normalize(vmin=0, vmax=max(df.values.max(), 1e-6)))
    ax.set_xticks(np.arange(df.shape[1]))
    ax.set_xticklabels(df.columns.tolist(), rotation=45, ha="right", fontsize=8)
    ax.set_yticks(np.arange(df.shape[0]))
    ax.set_yticklabels(df.index.tolist(), fontsize=8)
    ax.set_title(title)
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    fig.tight_layout()
    fig.savefig(png_path, bbox_inches="tight", dpi=250)
    fig.savefig(pdf_path, bbox_inches="tight")
    plt.close(fig)


def export_marker_dotplot(adata: ad.AnnData, cfg: LineageConfig, dirs: dict[str, Path]) -> None:
    markers = [g for g in cfg.markers if g in adata.var_names]
    audit_rows = []
    for gene in cfg.markers:
        audit_rows.append(
            {
                "gene": gene,
                "present_fullgene": bool(gene in adata.var_names),
                "selected_hvg": bool(gene in adata.var_names and bool(adata.var.loc[gene, "highly_variable_20260711"])),
                "hvg_rank_20260711": (
                    float(adata.var.loc[gene, "highly_variable_rank_20260711"])
                    if gene in adata.var_names and pd.notna(adata.var.loc[gene, "highly_variable_rank_20260711"])
                    else np.nan
                ),
            }
        )
    pd.DataFrame(audit_rows).to_csv(dirs["tables"] / "marker_coverage_audit.tsv", sep="\t", index=False)
    if not markers:
        return
    groupby = "cell_type_L3" if adata.obs["cell_type_L3"].astype(str).nunique() <= 20 else "cell_type_L2"
    fig = sc.pl.dotplot(
        adata,
        var_names=markers,
        groupby=groupby,
        use_raw=False,
        show=False,
        return_fig=True,
        standard_scale="var",
    )
    fig.savefig(dirs["fig_png"] / "marker_dotplot.png", dpi=250, bbox_inches="tight")
    fig.savefig(dirs["fig_pdf"] / "marker_dotplot.pdf", bbox_inches="tight")
    plt.close("all")


def export_tables_and_figures(adata: ad.AnnData, cfg: LineageConfig, dirs: dict[str, Path]) -> None:
    for color, suffix in [
        ("cell_type_L2", "official_l2"),
        ("cell_type_L3", "official_l3"),
        ("scanvi_pred_L2_20260711", "pred_l2"),
        ("sample", "sample"),
        ("tissue", "tissue"),
        ("leiden_r1_0_review_20260711", "leiden_r1_0"),
    ]:
        if color in adata.obs.columns:
            save_umap(
                adata,
                color=color,
                title=f"{cfg.lineage} {suffix}",
                png_path=dirs["fig_png"] / f"{cfg.lineage}_{suffix}.png",
                pdf_path=dirs["fig_pdf"] / f"{cfg.lineage}_{suffix}.pdf",
            )
    official_vs_pred = pd.crosstab(
        adata.obs["cell_type_L2"].astype(str),
        adata.obs["scanvi_pred_L2_20260711"].astype(str),
        normalize="index",
    )
    official_vs_pred.to_csv(dirs["tables"] / "official_vs_prediction_heatmap_values.tsv", sep="\t")
    save_heatmap(
        official_vs_pred,
        title=f"{cfg.lineage} official vs prediction",
        png_path=dirs["fig_png"] / f"{cfg.lineage}_official_vs_prediction_heatmap.png",
        pdf_path=dirs["fig_pdf"] / f"{cfg.lineage}_official_vs_prediction_heatmap.pdf",
    )
    pd.crosstab(adata.obs["leiden_r1_0_review_20260711"].astype(str), adata.obs["cell_type_L2"].astype(str)).to_csv(
        dirs["tables"] / "leiden_r1_0_by_reviewed_L2.tsv", sep="\t"
    )
    pd.crosstab(adata.obs["leiden_r1_0_review_20260711"].astype(str), adata.obs["tissue"].astype(str)).to_csv(
        dirs["tables"] / "leiden_r1_0_by_tissue.tsv", sep="\t"
    )
    if "organ" in adata.obs.columns:
        pd.crosstab(adata.obs["leiden_r1_0_review_20260711"].astype(str), adata.obs["organ"].astype(str)).to_csv(
            dirs["tables"] / "leiden_r1_0_by_organ.tsv", sep="\t"
        )
    else:
        pd.DataFrame(columns=["leiden", "organ"]).to_csv(dirs["tables"] / "leiden_r1_0_by_organ.tsv", sep="\t", index=False)
    qc_gate = adata.obs[["unknown_gate_flag_20260711", "unknown_gate_reason_20260711"]].copy()
    qc_gate.to_csv(dirs["tables"] / "qc_gate_summary_table.tsv", sep="\t")
    concordance = adata.obs[
        [
            "cell_type_L2",
            "cell_type_L3",
            "cell_type_L2_reviewed_20260711",
            "cell_type_L3_reviewed_20260711",
            "scanvi_pred_L2_20260711",
            "scanvi_pred_L3_20260711",
            "scanvi_pred_prob_20260711",
            "review_override_flag_20260711",
            "tissue",
        ]
    ].copy()
    concordance["prediction_matches_official_l2"] = (
        concordance["cell_type_L2"].astype(str) == concordance["scanvi_pred_L2_20260711"].astype(str)
    )
    concordance.to_csv(dirs["tables"] / "prediction_concordance.tsv", sep="\t")
    for col in ["cell_type_L2", "cell_type_L3", "scanvi_pred_L2_20260711", "scanvi_pred_L3_20260711", "scanvi_train_label_L2_20260711", "scanvi_train_label_L3_20260711"]:
        if col in adata.obs.columns:
            adata.obs[col].astype(str).value_counts().rename_axis(col).reset_index(name="n_cells").to_csv(
                dirs["tables"] / f"{col}_distribution.tsv", sep="\t", index=False
            )
    export_marker_dotplot(adata, cfg, dirs)


def write_status_and_summary(
    adata: ad.AnnData,
    cfg: LineageConfig,
    dirs: dict[str, Path],
    smoke_test: bool,
    start_time: float,
) -> None:
    duration_sec = time.time() - start_time
    override_cells = int(adata.obs["review_override_flag_20260711"].astype(bool).sum())
    run_summary = {
        "lineage": cfg.lineage,
        "display_name": cfg.display_name,
        "smoke_test": smoke_test,
        "input_h5ad": cfg.input_h5ad,
        "final_h5ad": str(cfg.smoke_h5ad if smoke_test else cfg.final_h5ad),
        "n_obs": int(adata.n_obs),
        "n_vars_fullgene": int(adata.n_vars),
        "n_hvg": int(adata.var["highly_variable_20260711"].sum()),
        "supervision_level": cfg.supervision_level,
        "labels_key_used": "scanvi_train_label_L2_20260711" if cfg.supervision_level == "L2" else "scanvi_train_label_L3_20260711",
        "override_cells": override_cells,
        "unknown_gate_cells": int(adata.obs["unknown_gate_flag_20260711"].astype(bool).sum()),
        "runtime_seconds": duration_sec,
        "base_script_path": cfg.base_script_path,
        "base_output_reference": cfg.base_output_reference,
        "qc_filtering_applied": False,
    }
    (dirs["root"] / "run_summary.json").write_text(json.dumps(run_summary, indent=2, ensure_ascii=False), encoding="utf-8")
    lines = [
        f"# {cfg.lineage} native single-object rerun status",
        "",
        "- 状态: completed",
        f"- lineage: {cfg.lineage}",
        f"- display_name: {cfg.display_name}",
        f"- smoke_test: {smoke_test}",
        f"- input_h5ad: {cfg.input_h5ad}",
        f"- final_h5ad: {cfg.smoke_h5ad if smoke_test else cfg.final_h5ad}",
        f"- base_script_path: {cfg.base_script_path}",
        f"- base_output_reference: {cfg.base_output_reference}",
        f"- supervision_level: {cfg.supervision_level}",
        f"- labels_key_used: {run_summary['labels_key_used']}",
        f"- n_obs: {adata.n_obs}",
        f"- n_vars_fullgene: {adata.n_vars}",
        f"- n_hvg: {run_summary['n_hvg']}",
        f"- override_cells: {override_cells}",
        f"- unknown_gate_cells: {run_summary['unknown_gate_cells']}",
        f"- runtime_seconds: {duration_sec:.1f}",
        "- note: QC 不做细胞过滤，仅做协变量/审计/训练 gate。",
        "- note: 最终正式注释位于 `cell_type_L2` 和 `cell_type_L3`；Unknown 不会写入这两列。",
    ]
    (dirs["root"] / "status_zh.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def update_global_runtime_outputs() -> None:
    TABLE_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    status_rows = []
    contact_paths = []
    for lineage in LINEAGE_ORDER:
        cfg = LINEAGE_CONFIGS[lineage]
        for root in [cfg.output_dir, cfg.smoke_dir]:
            summary_path = root / "run_summary.json"
            if summary_path.exists():
                payload = json.loads(summary_path.read_text(encoding="utf-8"))
                payload["output_root"] = str(root)
                status_rows.append(payload)
                png = root / "figures" / "png" / f"{lineage}_official_l2.png"
                contact_paths.append((lineage + ("_smoke" if root == cfg.smoke_dir else ""), png))
    status_df = pd.DataFrame(status_rows)
    if status_df.empty:
        status_df = pd.DataFrame(columns=["lineage", "display_name", "smoke_test", "final_h5ad", "n_obs", "n_vars_fullgene"])
    status_df.to_csv(TABLE_DIR / "lineage_status_matrix_20260711.tsv", sep="\t", index=False)
    status_df.to_csv(TABLE_DIR / "lineage_runtime_manifest_20260711.tsv", sep="\t", index=False)
    if not contact_paths:
        return
    n = len(contact_paths)
    ncols = 2
    nrows = math.ceil(n / ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(12, max(4, 4 * nrows)))
    axes = np.atleast_1d(axes).ravel()
    for ax, (label, path) in zip(axes, contact_paths):
        if path.exists():
            ax.imshow(plt.imread(path))
            ax.set_title(label)
            ax.axis("off")
        else:
            ax.text(0.5, 0.5, f"{label}\nmissing preview", ha="center", va="center")
            ax.axis("off")
    for ax in axes[len(contact_paths):]:
        ax.axis("off")
    fig.tight_layout()
    (FIG_DIR).mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / "all_lineages_contact_sheet_20260711.png", dpi=250, bbox_inches="tight")
    fig.savefig(FIG_DIR / "all_lineages_contact_sheet_20260711.pdf", bbox_inches="tight")
    plt.close(fig)
    closeout_lines = [
        "# Airway 7-lineage native rerun closeout",
        "",
        f"- updated_at: {pd.Timestamp.now(tz='Asia/Shanghai').isoformat()}",
        f"- completed_entries: {len(status_rows)}",
        f"- table: {TABLE_DIR / 'lineage_status_matrix_20260711.tsv'}",
        f"- contact_sheet_png: {FIG_DIR / 'all_lineages_contact_sheet_20260711.png'}",
        f"- contact_sheet_pdf: {FIG_DIR / 'all_lineages_contact_sheet_20260711.pdf'}",
    ]
    (EXP_ROOT / "closeout_20260711.md").write_text("\n".join(closeout_lines) + "\n", encoding="utf-8")


def run_lineage(lineage: str, smoke_test: bool) -> None:
    set_seed()
    _, overrides_20260711, audit_df = build_manifests()
    cfg = LINEAGE_CONFIGS[lineage]
    block_row = audit_df.loc[audit_df["lineage"] == lineage]
    if not block_row.empty and bool(block_row.iloc[0]["block_rerun"]):
        raise RuntimeError(f"{lineage}: override audit blocks rerun")
    root = cfg.smoke_dir if smoke_test else cfg.output_dir
    dirs = ensure_dirs(root)
    start_time = time.time()
    adata = read_single_object_input(cfg)
    n_input_obs = int(adata.n_obs)
    compute_qc_covariates(adata)
    prepare_annotations(adata, cfg, overrides_20260711)
    build_training_labels(adata, cfg)
    hv_mask = select_hvgs(adata, cfg)
    hvg = build_hvg_training_object(adata, hv_mask)
    x_scvi, x_scanvi, pred, prob = train_models(hvg, cfg, dirs, smoke_test=smoke_test)
    adata.obsm["X_scvi"] = np.asarray(x_scvi, dtype=np.float32)
    adata.obsm["X_scanvi"] = np.asarray(x_scanvi, dtype=np.float32)
    if cfg.supervision_level == "L2":
        pred_l2 = pred.astype(str)
        pred_l3 = derive_pred_l3_from_latent(
            adata=adata,
            pred_l2=pred_l2,
            latent=np.asarray(x_scanvi, dtype=np.float32),
            l2_col="cell_type_L2",
            l3_col="cell_type_L3",
        )
    else:
        pred_l3 = pred.astype(str)
        pred_l2 = map_pred_l2_from_l3(adata, pred_l3=pred_l3, l3_col="cell_type_L3", l2_col="cell_type_L2")
    adata.obs["scanvi_pred_L2_20260711"] = pd.Categorical(pred_l2)
    adata.obs["scanvi_pred_L3_20260711"] = pd.Categorical(pred_l3)
    adata.obs["scanvi_pred_prob_20260711"] = prob.astype(np.float32)
    compute_embedding_outputs(adata)
    adata.uns["rerun_context_20260708"] = {
        "lineage": cfg.lineage,
        "base_script_path": cfg.base_script_path,
        "base_input_h5ad": cfg.input_h5ad,
        "base_output_reference": cfg.base_output_reference,
        "labels_key_used": "scanvi_train_label_L2_20260711" if cfg.supervision_level == "L2" else "scanvi_train_label_L3_20260711",
        "supervision_level": cfg.supervision_level,
        "review_override_table_path": str(TABLE_DIR / "review_override_cells_20260711.tsv"),
    }
    adata.uns["base_script_path"] = cfg.base_script_path
    adata.uns["base_input_h5ad"] = cfg.input_h5ad
    adata.uns["base_output_reference"] = cfg.base_output_reference
    adata.uns["labels_key_used"] = "scanvi_train_label_L2_20260711" if cfg.supervision_level == "L2" else "scanvi_train_label_L3_20260711"
    adata.uns["supervision_level"] = cfg.supervision_level
    adata.uns["review_override_table_path"] = str(TABLE_DIR / "review_override_cells_20260711.tsv")
    adata.write_h5ad(cfg.smoke_h5ad if smoke_test else cfg.final_h5ad, compression="gzip")
    verify = sc.read_h5ad(cfg.smoke_h5ad if smoke_test else cfg.final_h5ad, backed="r")
    if int(verify.n_obs) != n_input_obs:
        verify.file.close()
        raise RuntimeError(f"{cfg.lineage}: n_obs changed from {n_input_obs} to {verify.n_obs}")
    verify.file.close()
    export_tables_and_figures(adata, cfg, dirs)
    write_status_and_summary(adata, cfg, dirs, smoke_test=smoke_test, start_time=start_time)
    update_global_runtime_outputs()
    del hvg
    del adata
    gc.collect()


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lineage", choices=LINEAGE_ORDER)
    parser.add_argument("--smoke-test", action="store_true")
    parser.add_argument("--build-manifests-only", action="store_true")
    args = parser.parse_args()
    if not args.build_manifests_only and not args.lineage:
        parser.error("--lineage is required unless --build-manifests-only is used")
    return args


def main() -> None:
    args = parse_args()
    if args.build_manifests_only:
        build_manifests()
        update_global_runtime_outputs()
        return
    run_lineage(args.lineage, smoke_test=bool(args.smoke_test))


if __name__ == "__main__":
    main()
