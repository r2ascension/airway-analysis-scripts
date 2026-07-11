#!/usr/bin/env bash
set -euo pipefail

# =============================================================================
# Per-Lineage Cell Communication Multimethod Pipeline (2026-06-08)
#
# For each of the 7 major lineages, runs:
#   1. Prepare (subset h5ad per contrast × level)
#   2. LIANA pairwise
#   3. CellPhoneDB pairwise
#   4. CellChat pairwise
#   5. Consensus collection
#   6. Summary visualization (R)
# =============================================================================

REPO_ROOT="/home/h2048"
TIMESTAMP="20260608"
DATE_DIR="${REPO_ROOT}/data/py/${TIMESTAMP}/lineage_ccc"
R_DATE_DIR="${REPO_ROOT}/data/R/${TIMESTAMP}/lineage_ccc"
LOG_BASE="${REPO_ROOT}/logs/${TIMESTAMP}/lineage_ccc"

BASE_ENV="${REPO_ROOT}/miniconda3/envs/scarches_stable"
OVERLAY="${REPO_ROOT}/temp/cellcomm_overlay_20260526/site-packages"
WRAPBIN="${REPO_ROOT}/temp/cellcomm_overlay_20260526/bin"
PYTHON_BIN="${BASE_ENV}/bin/python"
RSCRIPT_BIN="/usr/bin/Rscript"

# ---- lineage h5ad registry ----
declare -A LINEAGE_H5ADS
LINEAGE_H5ADS["bcell"]="${REPO_ROOT}/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/bcell_tissue_comparison_final_fullgene.h5ad"
LINEAGE_H5ADS["tnk"]="${REPO_ROOT}/data/R/0508/tnk_tissue_comparison_v2_6_4_rm_choir23_28_31_41_ofa41_66_20260508/tnk_tissue_comparison_final_fullgene.h5ad"
LINEAGE_H5ADS["myeloid"]="${REPO_ROOT}/data/R/0416/myeloid_tissue_comparison_v1_2_3_20260416/myeloid_tissue_comparison_final_fullgene.h5ad"
LINEAGE_H5ADS["epithelial"]="${REPO_ROOT}/data/py/20260531/main_lineage_h5ad_cleanup_20260531/epithelial/epithelial_tissue_comparison_final_fullgene_cleaned_l3refined_20260531.h5ad"
LINEAGE_H5ADS["endothelial"]="${REPO_ROOT}/data/R/0508/stromal_endothelial_tissue_comparison_v1_1_2_rm_choir6_52_20260508/stromal_endothelial_tissue_comparison_final_fullgene.h5ad"
LINEAGE_H5ADS["fibroblast"]="${REPO_ROOT}/data/R/0408/stromal_fibroblast_tissue_comparison_v1_0/stromal_fibroblast_tissue_comparison_final.h5ad"
LINEAGE_H5ADS["smc"]="${REPO_ROOT}/data/R/0408/stromal_smc_tissue_comparison_v1_0/stromal_smc_tissue_comparison_final.h5ad"

# ---- parameters ----
TOP_N="${TOP_N:-25}"
CELLCHAT_NBOOT="${CELLCHAT_NBOOT:-100}"
CELLCHAT_WORKERS="${CELLCHAT_WORKERS:-4}"
CELLPHONEDB_THREADS="${CELLPHONEDB_THREADS:-8}"
CELLPHONEDB_ITERATIONS="${CELLPHONEDB_ITERATIONS:-1000}"
MAX_CELLS_PER_CT="${MAX_CELLS_PER_CT:-500}"
RUN_CELLCHAT="${RUN_CELLCHAT:-auto}"
FORCE="${FORCE:-false}"
LLM_ENABLED="${LLM_ENABLED:-false}"

FORCE_FLAG=""
[[ "${FORCE}" == "true" ]] && FORCE_FLAG="--force"

export LD_LIBRARY_PATH="${BASE_ENV}/lib/python3.10/site-packages/torch/lib:${BASE_ENV}/lib"
export _SCARCHES_STABLE_LD_FIXED=1
export PYTHONNOUSERSITE=1
export PYTHONPATH="${OVERLAY}:${REPO_ROOT}/script/py"
export PATH="${WRAPBIN}:${PATH}"
cd "${REPO_ROOT}"

mkdir -p "${DATE_DIR}" "${R_DATE_DIR}" "${LOG_BASE}"

log() {
  local ts
  ts="$(date -Iseconds)"
  echo "[${ts}] $*" | tee -a "${LOG_BASE}/master.log"
}

run_step() {
  local lineage="$1"
  local step_name="$2"
  shift 2
  local logfile="${LOG_BASE}/${lineage}_${step_name}.log"
  mkdir -p "$(dirname "$logfile")"
  log "[${lineage}] ${step_name} :: START"
  "$@" 2>&1 | tee "${logfile}"
  local rc=${PIPESTATUS[0]}
  if [[ ${rc} -ne 0 ]]; then
    log "[${lineage}] ${step_name} :: FAILED (rc=${rc})"
    return ${rc}
  fi
  log "[${lineage}] ${step_name} :: DONE"
  return 0
}

prepare_lineage() {
  local lineage="$1"
  local h5ad="$2"
  local out_dir="${DATE_DIR}/${lineage}"

  if [[ -f "${out_dir}/prepared_inputs_manifest.tsv" ]] && [[ "${FORCE}" != "true" ]]; then
    log "[${lineage}] prepare :: SKIP (manifest exists)"
    return 0
  fi

  run_step "${lineage}" "prepare" \
    "${PYTHON_BIN}" \
      "${REPO_ROOT}/script/py/lineage_ccc/prepare_lineage_ccc_20260608.py" \
      --h5ad "${h5ad}" \
      --lineage "${lineage}" \
      --out-dir "${out_dir}" \
      --max-cells-per-side-celltype "${MAX_CELLS_PER_CT}"
}

run_liana() {
  local lineage="$1"
  local manifest="${DATE_DIR}/${lineage}/prepared_inputs_manifest.tsv"
  local out_dir="${DATE_DIR}/${lineage}/liana"

  run_step "${lineage}" "liana" \
    "${PYTHON_BIN}" \
      "${REPO_ROOT}/script/py/non_unified_airway/05b_run_liana_pairwise_L2_L3.py" \
      --prepared-manifest "${manifest}" \
      --out-dir "${out_dir}" \
      ${FORCE_FLAG}
}

run_cellphonedb() {
  local lineage="$1"
  local manifest="${DATE_DIR}/${lineage}/prepared_inputs_manifest.tsv"
  local out_dir="${DATE_DIR}/${lineage}/cellphonedb"

  run_step "${lineage}" "cellphonedb" \
    "${PYTHON_BIN}" \
      "${REPO_ROOT}/script/py/non_unified_airway/05c_run_cellphonedb_pairwise_L2_L3_20260526_v2.py" \
      --prepared-manifest "${manifest}" \
      --out-dir "${out_dir}" \
      --threads "${CELLPHONEDB_THREADS}" \
      --iterations "${CELLPHONEDB_ITERATIONS}" \
      ${FORCE_FLAG}
}

run_cellchat() {
  local lineage="$1"
  local manifest="${DATE_DIR}/${lineage}/prepared_inputs_manifest.tsv"
  local out_dir="${R_DATE_DIR}/${lineage}/cellchat"

  if [[ "${RUN_CELLCHAT}" == "false" ]]; then
    log "[${lineage}] cellchat :: SKIP (RUN_CELLCHAT=false)"
    return 0
  fi

  mkdir -p "${out_dir}"
  run_step "${lineage}" "cellchat" \
    env -u LD_LIBRARY_PATH -u PYTHONPATH "${RSCRIPT_BIN}" \
      "${REPO_ROOT}/script/R/non_unified_airway/06a_cellchat_pairwise_L2_L3.R" \
      --prepared-manifest "${manifest}" \
      --output-dir "${out_dir}" \
      --nboot "${CELLCHAT_NBOOT}" \
      --workers "${CELLCHAT_WORKERS}" \
      ${FORCE_FLAG}
}

run_consensus() {
  local lineage="$1"
  local out_dir="${DATE_DIR}/${lineage}/consensus"
  local liana_dir="${DATE_DIR}/${lineage}/liana"
  local cellphonedb_dir="${DATE_DIR}/${lineage}/cellphonedb"
  local cellchat_dir="${R_DATE_DIR}/${lineage}/cellchat"

  run_step "${lineage}" "consensus" \
    "${PYTHON_BIN}" \
      "${REPO_ROOT}/script/py/non_unified_airway/05d_collect_cell_communication_consensus_20260525_v2.py" \
      --liana-dir "${liana_dir}" \
      --cellphonedb-dir "${cellphonedb_dir}" \
      --cellchat-dir "${cellchat_dir}" \
      --out-dir "${out_dir}" \
      --top-n "${TOP_N}"
}

run_summary_viz() {
  local lineage="$1"
  local out_dir="${R_DATE_DIR}/${lineage}/summary"
  local liana_dir="${DATE_DIR}/${lineage}/liana"
  local cellphonedb_dir="${DATE_DIR}/${lineage}/cellphonedb"
  local cellchat_dir="${R_DATE_DIR}/${lineage}/cellchat"
  local consensus_dir="${DATE_DIR}/${lineage}/consensus"

  run_step "${lineage}" "summary_viz" \
    env -u LD_LIBRARY_PATH -u PYTHONPATH "${RSCRIPT_BIN}" \
      "${REPO_ROOT}/script/R/non_unified_airway/06b_cell_communication_visualization_summary_20260525_v2.R" \
      --cellchat-dir "${cellchat_dir}" \
      --liana-dir "${liana_dir}" \
      --cellphonedb-dir "${cellphonedb_dir}" \
      --consensus-dir "${consensus_dir}" \
      --output-dir "${out_dir}" \
      --top-n "${TOP_N}" \
      --llm-enabled "${LLM_ENABLED}"
}

run_chord_panels() {
  local lineage="$1"
  local out_dir="${R_DATE_DIR}/${lineage}/chord_panels"
  local liana_dir="${DATE_DIR}/${lineage}/liana"
  local cellphonedb_dir="${DATE_DIR}/${lineage}/cellphonedb"
  local cellchat_dir="${R_DATE_DIR}/${lineage}/cellchat"

  run_step "${lineage}" "chord_panels" \
    env -u LD_LIBRARY_PATH -u PYTHONPATH "${RSCRIPT_BIN}" \
      "${REPO_ROOT}/script/R/non_unified_airway/06c_cell_communication_chord_panels_20260530_v1.R" \
      --cellchat-dir "${cellchat_dir}" \
      --liana-dir "${liana_dir}" \
      --cellphonedb-dir "${cellphonedb_dir}" \
      --output-dir "${out_dir}" \
      --top-n "${TOP_N}"
}

# ---- main ----
LINEAGES=("bcell" "tnk" "myeloid" "epithelial" "endothelial" "fibroblast" "smc")

log "==== Per-Lineage CCC Pipeline ===="
log "Lineages: ${LINEAGES[*]}"
log "DATE_DIR=${DATE_DIR}"
log "R_DATE_DIR=${R_DATE_DIR}"
log "CELLCHAT=${RUN_CELLCHAT} LLM=${LLM_ENABLED} FORCE=${FORCE}"

SUMMARY_JSON="${DATE_DIR}/lineage_ccc_summary_${TIMESTAMP}.json"

for lineage in "${LINEAGES[@]}"; do
  h5ad="${LINEAGE_H5ADS[${lineage}]}"
  echo ""
  log "========================================"
  log "LINEAGE: ${lineage}"
  log "  H5AD: ${h5ad}"
  log "========================================"

  if [[ ! -f "${h5ad}" ]]; then
    log "[${lineage}] SKIP: h5ad not found at ${h5ad}"
    continue
  fi

  prepare_lineage "${lineage}" "${h5ad}" || { log "[${lineage}] PREPARE FAILED"; continue; }

  # run all three methods (LIANA + CellPhoneDB in parallel conceptually, but run sequentially for logs)
  run_liana "${lineage}" || log "[${lineage}] LIANA FAILED (non-fatal)"
  run_cellphonedb "${lineage}" || log "[${lineage}] CellPhoneDB FAILED (non-fatal)"
  run_cellchat "${lineage}" || log "[${lineage}] CellChat FAILED (non-fatal)"

  # consensus and visualization
  run_consensus "${lineage}" || log "[${lineage}] CONSENSUS FAILED (non-fatal)"
  run_summary_viz "${lineage}" || log "[${lineage}] SUMMARY_VIZ FAILED (non-fatal)"
  run_chord_panels "${lineage}" || log "[${lineage}] CHORD_PANELS FAILED (non-fatal)"

  log "[${lineage}] ALL DONE"
done

log "==== Pipeline Complete ===="
log "Outputs: ${DATE_DIR}/"
log "R Outputs: ${R_DATE_DIR}/"
log "Logs: ${LOG_BASE}/"
