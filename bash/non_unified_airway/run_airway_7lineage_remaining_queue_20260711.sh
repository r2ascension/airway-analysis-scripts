#!/usr/bin/env bash
set -euo pipefail

source /home/h2048/miniconda3/bin/activate scvi_env

PY_SCRIPT="/home/h2048/script/py/non_unified_airway/model/airway_7lineage_native_rerun_20260711.py"

for lineage in endothelial fibroblast smc epithelial; do
  echo "[queue] starting ${lineage} at $(date --iso-8601=seconds)"
  PYTHONNOUSERSITE=1 python "$PY_SCRIPT" --lineage "$lineage"
  echo "[queue] finished ${lineage} at $(date --iso-8601=seconds)"
done
