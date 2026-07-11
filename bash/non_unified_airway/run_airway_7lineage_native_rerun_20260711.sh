#!/usr/bin/env bash
set -euo pipefail

source /home/h2048/miniconda3/bin/activate scvi_env
export PYTHONNOUSERSITE=1

PY_SCRIPT="/home/h2048/script/py/non_unified_airway/model/airway_7lineage_native_rerun_20260711.py"

python "$PY_SCRIPT" --build-manifests-only
python "$PY_SCRIPT" --lineage bcell --smoke-test
python "$PY_SCRIPT" --lineage bcell
python "$PY_SCRIPT" --lineage tnk
python "$PY_SCRIPT" --lineage myeloid
python "$PY_SCRIPT" --lineage endothelial
python "$PY_SCRIPT" --lineage fibroblast
python "$PY_SCRIPT" --lineage smc
python "$PY_SCRIPT" --lineage epithelial

python /home/h2048/script/py/non_unified_airway/tests/audit/verify_airway_native_rerun_outputs_20260711.py
