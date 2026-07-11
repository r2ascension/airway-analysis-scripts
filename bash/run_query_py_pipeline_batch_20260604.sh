#!/usr/bin/env bash
# Batch launcher: run Python clustering+LLM pipeline on all 7 lineages
set -euo pipefail

ROOT="/home/h2048"
PIPELINE="${ROOT}/script/py/core/integration/query_clustering_llm_cleanup_20260604.py"
LEGACY_DIR="${ROOT}/data/py/20260604/legacy_h5ads"
PY_OUT="${ROOT}/data/py/20260604"
PYTHON="${ROOT}/miniconda3/envs/bbknn_env/bin/python"

# Source API key
set -a; source "${ROOT}/.env" 2>/dev/null; set +a

# Lineage config: name|latent_key|resolution
LINEAGES=(
  "endothelial|X_scanvi|0.8"
  "fibroblast|X_scanvi|0.8"
  "smc|X_scanvi|0.8"
  "tnk|X_scANVI|0.8"
  "myeloid|X_scANVI|0.8"
  "epithelial|X_scanvi_fine|0.8"
)

for entry in "${LINEAGES[@]}"; do
  IFS='|' read -r name latent resolution <<< "${entry}"
  legacy_h5ad="${LEGACY_DIR}/${name}_legacy.h5ad"
  output_dir="${PY_OUT}/${name}_query_cleaned_20260604/py_pipeline"

  if [[ ! -f "${legacy_h5ad}" ]]; then
    echo "SKIP ${name}: legacy h5ad not found"
    continue
  fi

  screen_tsv="${output_dir}/reports/llm_choir_discovery_screen.tsv"
  if [[ -f "${screen_tsv}" ]]; then
    echo "SKIP ${name}: already completed (${screen_tsv})"
    continue
  fi

  echo ""
  echo "============================================"
  echo "Pipeline: ${name} ($(ls -lh "${legacy_h5ad}" | awk '{print $5}'))"
  echo "  Latent: ${latent}, Resolution: ${resolution}"
  echo "  Started: $(date '+%F %T')"
  echo "============================================"

  PYTHONNOUSERSITE=1 "${PYTHON}" "${PIPELINE}" \
      --input-h5ad "${legacy_h5ad}" \
      --output-dir "${output_dir}" \
      --lineage-name "${name}" \
      --latent-key "${latent}" \
      --leiden-resolution "${resolution}" \
      --skip-enrichment \
      2>&1 | grep -E "pipeline|cluster:|cluster [0-9]|DONE|LLM|Screening|output|classification|ERROR|Error"

  echo "Done: ${name} at $(date '+%F %T')"
done

echo ""
echo "=== All pipelines complete ==="
