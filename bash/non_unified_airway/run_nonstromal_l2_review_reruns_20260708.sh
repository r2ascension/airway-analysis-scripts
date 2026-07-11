#!/usr/bin/env bash
set -euo pipefail

ROOT="/home/h2048"
PY="${ROOT}/miniconda3/envs/scvi_env/bin/python"
LOG_ROOT="${ROOT}/logs/20260708/nonstromal_l2_review_reruns"
mkdir -p "${LOG_ROOT}"

run_logged() {
  local name="$1"; shift
  local log_file="${LOG_ROOT}/${name}.log"
  echo "[$(date '+%F %T')] START ${name}" | tee "${log_file}"
  "$@" 2>&1 | tee -a "${log_file}"
  local status=${PIPESTATUS[0]}
  echo "[$(date '+%F %T')] END ${name} status=${status}" | tee -a "${log_file}"
  return "${status}"
}

run_logged build_override_table \
  env PYTHONNOUSERSITE=1 "${PY}" "${ROOT}/script/py/non_unified_airway/annotation/build_nonstromal_review_override_table_20260708.py"

run_logged myeloid_l2_review_rerun \
  env PYTHONNOUSERSITE=1 "${PY}" "${ROOT}/script/py/non_unified_airway/model/myeloid_scvi_scanvi_l2_review_rerun_20260708.py"

run_logged tnk_l2_review_rerun \
  env PYTHONNOUSERSITE=1 "${PY}" "${ROOT}/script/py/non_unified_airway/model/tnk_scvi_scanvi_l2_review_rerun_20260708.py"

run_logged epithelial_l2_review_rerun \
  env PYTHONNOUSERSITE=1 "${PY}" "${ROOT}/script/py/non_unified_airway/model/epithelial_scvi_scanvi_l2_review_rerun_20260708.py"

run_logged audit_nonstromal_l2_review_rerun \
  env PYTHONNOUSERSITE=1 "${PY}" "${ROOT}/script/py/non_unified_airway/tests/audit/verify_nonstromal_l2_rerun_outputs_20260708.py"
