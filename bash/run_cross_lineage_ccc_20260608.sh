#!/usr/bin/env bash
set -euo pipefail

# =============================================================================
# Cross-Lineage L2/L3 Cell Communication Multimethod Pipeline (2026-06-08)
#
# Builds cross-lineage communication inputs from all 7 lineage h5ad files,
# then runs LIANA + CellPhoneDB + CellChat + consensus + visualization.
#
# KEY DIFFERENCE from run_lineage_ccc_multimethod_20260608.sh:
#   - This script POOLS all 7 lineages together for TRUE cross-lineage L2/L3
#   - Sender-receiver pairs span different lineages (e.g., Epithelial -> Myeloid)
#   - The per-lineage pipeline only gives intra-lineage (L1) communication
#
# Levels:
#   L2 = lineage-level cross-talk (e.g., Epithelial <-> Myeloid)
#   L3 = cell-type-level cross-talk (e.g., Basal_Progenitor <-> Alveolar_Mac)
# =============================================================================

REPO_ROOT="/home/h2048"
TIMESTAMP="20260608"
DATE_DIR="${REPO_ROOT}/data/py/${TIMESTAMP}/cross_lineage_ccc"
R_DATE_DIR="${REPO_ROOT}/data/R/${TIMESTAMP}/cross_lineage_ccc"
LOG_BASE="${REPO_ROOT}/logs/${TIMESTAMP}/cross_lineage_ccc"

BASE_ENV="${REPO_ROOT}/miniconda3/envs/scarches_stable"
OVERLAY="${REPO_ROOT}/temp/cellcomm_overlay_20260526/site-packages"
WRAPBIN="${REPO_ROOT}/temp/cellcomm_overlay_20260526/bin"
PYTHON_BIN="${BASE_ENV}/bin/python"
RSCRIPT_BIN="/usr/bin/Rscript"

# ---- parameters ----
TOP_N="${TOP_N:-25}"
CELLCHAT_NBOOT="${CELLCHAT_NBOOT:-100}"
CELLCHAT_WORKERS="${CELLCHAT_WORKERS:-4}"
CELLPHONEDB_THREADS="${CELLPHONEDB_THREADS:-8}"
CELLPHONEDB_ITERATIONS="${CELLPHONEDB_ITERATIONS:-1000}"
MAX_CELLS_PER_CT="${MAX_CELLS_PER_CT:-300}"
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
  local step_name="$1"
  shift
  local logfile="${LOG_BASE}/${step_name}.log"
  mkdir -p "$(dirname "$logfile")"
  log "[${step_name}] :: START"
  "$@" 2>&1 | tee "${logfile}"
  local rc=${PIPESTATUS[0]}
  if [[ ${rc} -ne 0 ]]; then
    log "[${step_name}] :: FAILED (rc=${rc})"
    return ${rc}
  fi
  log "[${step_name}] :: DONE"
  return 0
}

# =============================================================================
# Step 1: Prepare cross-lineage L2/L3 inputs
# =============================================================================
prepare_cross_lineage() {
  local out_dir="${DATE_DIR}"
  local manifest="${out_dir}/prepared_inputs_manifest.tsv"

  if [[ -f "${manifest}" ]] && [[ "${FORCE}" != "true" ]]; then
    log "[prepare] SKIP (manifest exists, use FORCE=true to re-run)"
    return 0
  fi

  run_step "prepare" \
    "${PYTHON_BIN}" \
      "${REPO_ROOT}/script/py/lineage_ccc/prepare_cross_lineage_ccc_20260608.py" \
      --out-dir "${out_dir}" \
      --max-cells-per-side-celltype "${MAX_CELLS_PER_CT}"
}

# =============================================================================
# Step 2: Run LIANA pairwise for L2/L3
# =============================================================================
run_liana() {
  local manifest="${DATE_DIR}/prepared_inputs_manifest.tsv"
  local out_dir="${DATE_DIR}/liana"

  if [[ ! -f "${manifest}" ]]; then
    log "[liana] SKIP: manifest not found"
    return 1
  fi

  run_step "liana" \
    "${PYTHON_BIN}" \
      "${REPO_ROOT}/script/py/non_unified_airway/05b_run_liana_pairwise_L2_L3.py" \
      --prepared-manifest "${manifest}" \
      --out-dir "${out_dir}" \
      ${FORCE_FLAG}
}

# =============================================================================
# Step 3: Run CellPhoneDB pairwise for L2/L3
# =============================================================================
run_cellphonedb() {
  local manifest="${DATE_DIR}/prepared_inputs_manifest.tsv"
  local out_dir="${DATE_DIR}/cellphonedb"

  if [[ ! -f "${manifest}" ]]; then
    log "[cellphonedb] SKIP: manifest not found"
    return 1
  fi

  run_step "cellphonedb" \
    "${PYTHON_BIN}" \
      "${REPO_ROOT}/script/py/non_unified_airway/05c_run_cellphonedb_pairwise_L2_L3_20260526_v2.py" \
      --prepared-manifest "${manifest}" \
      --out-dir "${out_dir}" \
      --threads "${CELLPHONEDB_THREADS}" \
      --iterations "${CELLPHONEDB_ITERATIONS}" \
      ${FORCE_FLAG}
}

# =============================================================================
# Step 4: Run CellChat pairwise for L2/L3
# =============================================================================
run_cellchat() {
  local manifest="${DATE_DIR}/prepared_inputs_manifest.tsv"
  local out_dir="${R_DATE_DIR}/cellchat"

  if [[ "${RUN_CELLCHAT}" == "false" ]]; then
    log "[cellchat] SKIP (RUN_CELLCHAT=false)"
    return 0
  fi

  if [[ ! -f "${manifest}" ]]; then
    log "[cellchat] SKIP: manifest not found"
    return 1
  fi

  mkdir -p "${out_dir}"
  run_step "cellchat" \
    env -u LD_LIBRARY_PATH -u PYTHONPATH "${RSCRIPT_BIN}" \
      "${REPO_ROOT}/script/R/non_unified_airway/06a_cellchat_pairwise_L2_L3.R" \
      --prepared-manifest "${manifest}" \
      --output-dir "${out_dir}" \
      --nboot "${CELLCHAT_NBOOT}" \
      --workers "${CELLCHAT_WORKERS}" \
      ${FORCE_FLAG}
}

# =============================================================================
# Step 5: Collect multi-method consensus
# =============================================================================
run_consensus() {
  local out_dir="${DATE_DIR}/consensus"
  local liana_dir="${DATE_DIR}/liana"
  local cellphonedb_dir="${DATE_DIR}/cellphonedb"
  local cellchat_dir="${R_DATE_DIR}/cellchat"

  run_step "consensus" \
    "${PYTHON_BIN}" \
      "${REPO_ROOT}/script/py/non_unified_airway/05d_collect_cell_communication_consensus_20260525_v2.py" \
      --liana-dir "${liana_dir}" \
      --cellphonedb-dir "${cellphonedb_dir}" \
      --cellchat-dir "${cellchat_dir}" \
      --out-dir "${out_dir}" \
      --top-n "${TOP_N}"
}

# =============================================================================
# Step 6: Summary visualization
# =============================================================================
run_summary_viz() {
  local out_dir="${R_DATE_DIR}/summary"
  local liana_dir="${DATE_DIR}/liana"
  local cellphonedb_dir="${DATE_DIR}/cellphonedb"
  local cellchat_dir="${R_DATE_DIR}/cellchat"
  local consensus_dir="${DATE_DIR}/consensus"

  run_step "summary_viz" \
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

# =============================================================================
# Step 7: Chord panels
# =============================================================================
run_chord_panels() {
  local out_dir="${R_DATE_DIR}/chord_panels"
  local liana_dir="${DATE_DIR}/liana"
  local cellphonedb_dir="${DATE_DIR}/cellphonedb"
  local cellchat_dir="${R_DATE_DIR}/cellchat"

  run_step "chord_panels" \
    env -u LD_LIBRARY_PATH -u PYTHONPATH "${RSCRIPT_BIN}" \
      "${REPO_ROOT}/script/R/non_unified_airway/06c_cell_communication_chord_panels_20260530_v1.R" \
      --cellchat-dir "${cellchat_dir}" \
      --liana-dir "${liana_dir}" \
      --cellphonedb-dir "${cellphonedb_dir}" \
      --output-dir "${out_dir}" \
      --top-n "${TOP_N}"
}

# =============================================================================
# MAIN
# =============================================================================
log "==== Cross-Lineage L2/L3 CCC Pipeline ===="
log "DATE_DIR=${DATE_DIR}"
log "R_DATE_DIR=${R_DATE_DIR}"
log "TOP_N=${TOP_N} CELLCHAT=${RUN_CELLCHAT} LLM=${LLM_ENABLED} FORCE=${FORCE}"
log "MAX_CELLS_PER_CT=${MAX_CELLS_PER_CT}"

# Step 1: Prepare
prepare_cross_lineage || { log "PREPARE FAILED"; exit 1; }

# Step 2-4: Run three methods
run_liana || log "[liana] FAILED (non-fatal, continuing)"
run_cellphonedb || log "[cellphonedb] FAILED (non-fatal, continuing)"
run_cellchat || log "[cellchat] FAILED (non-fatal, continuing)"

# Step 5: Consensus
run_consensus || log "[consensus] FAILED (non-fatal)"

# Step 6-7: Visualization
run_summary_viz || log "[summary_viz] FAILED (non-fatal)"
run_chord_panels || log "[chord_panels] FAILED (non-fatal)"

log "==== Cross-Lineage L2/L3 CCC Pipeline Complete ===="
log "Outputs: ${DATE_DIR}/"
log "R Outputs: ${R_DATE_DIR}/"
log "Logs: ${LOG_BASE}/"

# Print summary of what was produced
echo ""
echo "===== OUTPUT SUMMARY ====="
echo "Manifest: ${DATE_DIR}/prepared_inputs_manifest.tsv"
echo "Prepare summary: ${DATE_DIR}/prepare_summary.json"
echo "LIANA dir: ${DATE_DIR}/liana/"
echo "CellPhoneDB dir: ${DATE_DIR}/cellphonedb/"
echo "CellChat dir: ${R_DATE_DIR}/cellchat/"
echo "Consensus dir: ${DATE_DIR}/consensus/"
echo "Summary viz dir: ${R_DATE_DIR}/summary/"
echo "Chord panels dir: ${R_DATE_DIR}/chord_panels/"
echo "Logs: ${LOG_BASE}/"
