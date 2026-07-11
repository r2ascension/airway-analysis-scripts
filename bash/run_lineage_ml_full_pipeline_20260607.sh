#!/bin/bash
# Batch runner: full ML pipeline for 5 lineages in parallel
# Usage: bash script/bash/run_lineage_ml_full_pipeline_20260607.sh

set -euo pipefail

PYTHON=/home/h2048/miniconda3/envs/scextract_env/bin/python
RUN_DATE=20260607
OUTPUT_ROOT=/home/h2048/data/py/${RUN_DATE}
LOG_ROOT=/home/h2048/logs/${RUN_DATE}
SCRIPT_ROOT=/home/h2048/script/py
CONFIG_ROOT=/home/h2048/script/config

run_lineage() {
  local name=$1
  local cfg=$2
  local run_dir="${OUTPUT_ROOT}/normal_airway_ml_${name}_full_run_${RUN_DATE}"
  local log_dir="${LOG_ROOT}/normal_airway_ml_${name}_full_run_${RUN_DATE}"

  mkdir -p "${run_dir}/audit" "${run_dir}/feature_export" "${run_dir}/train" "${run_dir}/core_discovery" "${log_dir}"

  echo "[$(date --iso-8601=seconds)] [${name}] Starting full pipeline..."

  # Stage 1: Audit
  echo "[$(date --iso-8601=seconds)] [${name}] Stage 1/4: audit..."
  /usr/bin/time -v env -u LD_LIBRARY_PATH -u PYTHONPATH PYTHONNOUSERSITE=1 \
    "${PYTHON}" "${SCRIPT_ROOT}/normal_airway_ml_audit_20260527.py" \
    --config-yaml "${cfg}" \
    --output-dir "${run_dir}/audit" \
    >"${log_dir}/audit.stdout.log" 2>"${log_dir}/audit.time.log" \
    && echo "[$(date --iso-8601=seconds)] [${name}] Stage 1/4: audit OK" \
    || { echo "[$(date --iso-8601=seconds)] [${name}] Stage 1/4: audit FAILED"; echo "FAILED at audit" > "${run_dir}/PIPELINE_FAILED.txt"; return 1; }

  # Stage 2: Feature Export
  echo "[$(date --iso-8601=seconds)] [${name}] Stage 2/4: feature_export..."
  /usr/bin/time -v env -u LD_LIBRARY_PATH -u PYTHONPATH PYTHONNOUSERSITE=1 \
    "${PYTHON}" "${SCRIPT_ROOT}/normal_airway_ml_feature_export_20260527.py" \
    --config-yaml "${cfg}" \
    --output-dir "${run_dir}/feature_export" \
    >"${log_dir}/feature_export.stdout.log" 2>"${log_dir}/feature_export.time.log" \
    && echo "[$(date --iso-8601=seconds)] [${name}] Stage 2/4: feature_export OK" \
    || { echo "[$(date --iso-8601=seconds)] [${name}] Stage 2/4: feature_export FAILED"; echo "FAILED at feature_export" > "${run_dir}/PIPELINE_FAILED.txt"; return 1; }

  # Stage 3: Train
  echo "[$(date --iso-8601=seconds)] [${name}] Stage 3/4: train..."
  /usr/bin/time -v env -u LD_LIBRARY_PATH -u PYTHONPATH PYTHONNOUSERSITE=1 \
    "${PYTHON}" "${SCRIPT_ROOT}/normal_airway_ml_train_sample_level_20260527.py" \
    --feature-dir "${run_dir}/feature_export/features" \
    --config-yaml "${cfg}" \
    --output-dir "${run_dir}/train" \
    >"${log_dir}/train.stdout.log" 2>"${log_dir}/train.time.log" \
    && echo "[$(date --iso-8601=seconds)] [${name}] Stage 3/4: train OK" \
    || { echo "[$(date --iso-8601=seconds)] [${name}] Stage 3/4: train FAILED"; echo "FAILED at train" > "${run_dir}/PIPELINE_FAILED.txt"; return 1; }

  # Stage 4: Core Discovery
  echo "[$(date --iso-8601=seconds)] [${name}] Stage 4/4: core_discovery..."
  /usr/bin/time -v env -u LD_LIBRARY_PATH -u PYTHONPATH PYTHONNOUSERSITE=1 \
    "${PYTHON}" "${SCRIPT_ROOT}/normal_airway_ml/core_discovery_20260531.py" \
    --config-yaml "${cfg}" \
    --output-dir "${run_dir}/core_discovery" \
    >"${log_dir}/core_discovery.stdout.log" 2>"${log_dir}/core_discovery.time.log" \
    && echo "[$(date --iso-8601=seconds)] [${name}] Stage 4/4: core_discovery OK" \
    || { echo "[$(date --iso-8601=seconds)] [${name}] Stage 4/4: core_discovery FAILED"; echo "FAILED at core_discovery" > "${run_dir}/PIPELINE_FAILED.txt"; return 1; }

  echo "[$(date --iso-8601=seconds)] [${name}] FULL PIPELINE COMPLETE"
  echo "completed $(date --iso-8601=seconds)" > "${run_dir}/PIPELINE_COMPLETE.txt"
}

echo "=== Launching 5 lineage pipelines in parallel ==="
echo "Start: $(date --iso-8601=seconds)"

run_lineage "tnk"       "${CONFIG_ROOT}/normal_airway_ml_tnk_full_run_${RUN_DATE}.yaml" &
PID1=$!
run_lineage "myeloid"   "${CONFIG_ROOT}/normal_airway_ml_myeloid_full_run_${RUN_DATE}.yaml" &
PID2=$!
run_lineage "endothelial" "${CONFIG_ROOT}/normal_airway_ml_endothelial_full_run_${RUN_DATE}.yaml" &
PID3=$!
run_lineage "fibroblast"  "${CONFIG_ROOT}/normal_airway_ml_fibroblast_full_run_${RUN_DATE}.yaml" &
PID4=$!
run_lineage "smc"       "${CONFIG_ROOT}/normal_airway_ml_smc_full_run_${RUN_DATE}.yaml" &
PID5=$!

echo "PIDs: tnk=$PID1 myeloid=$PID2 endothelial=$PID3 fibroblast=$PID4 smc=$PID5"

wait $PID1 $PID2 $PID3 $PID4 $PID5
echo "=== All pipelines exited ==="
echo "End: $(date --iso-8601=seconds)"
