#!/usr/bin/env bash
# ==============================================================================
# scTour lineage trajectory launchers (2026-06-13)
# ==============================================================================
# Run ALL lineages sequentially:
#   bash script/bash/sctour_all_lineages_20260613.sh
#
# Run individual:
#   bash script/bash/sctour_all_lineages_20260613.sh tnk
#   bash script/bash/sctour_all_lineages_20260613.sh epithelial
#   bash script/bash/sctour_all_lineages_20260613.sh basal
#   bash script/bash/sctour_all_lineages_20260613.sh stromal
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
DATE="20260613"

export PYTHONUNBUFFERED=1
PYTHON="/home/h2048/miniconda3/envs/scvi_env/bin/python"
SC_TOUR_SCRIPT="${REPO_ROOT}/script/py/sctour_lineage_trajectory_20260613.py"
LOG_DIR="${REPO_ROOT}/logs/${DATE}"
OUT_BASE="${REPO_ROOT}/data/py/${DATE}"
mkdir -p "${LOG_DIR}"

run_sctour() {
    local LINEAGE="$1"
    local INPUT="$2"
    local CT_KEY="$3"
    local BATCH_KEY="$4"
    local COUNT_LAYER="$5"  # "" means X is counts
    local N_HVG="$6"
    local N_EPOCHS="$7"
    local PERCENT="$8"
    local OUTDIR="${OUT_BASE}/sctour_${LINEAGE}"

    echo "=== scTour ${LINEAGE} ==="
    echo "  Input:  ${INPUT}"
    echo "  Output: ${OUTDIR}"
    echo "  Epochs: ${N_EPOCHS}, HVG: ${N_HVG}, Train%: ${PERCENT}"

    SCTOUR_INPUT="${INPUT}" \
    SCTOUR_OUTPUT="${OUTDIR}" \
    SCTOUR_LINEAGE="${LINEAGE}" \
    SCTOUR_CT_KEY="${CT_KEY}" \
    SCTOUR_BATCH_KEY="${BATCH_KEY}" \
    SCTOUR_COUNT_LAYER="${COUNT_LAYER}" \
    SCTOUR_N_HVG="${N_HVG}" \
    SCTOUR_N_EPOCHS="${N_EPOCHS}" \
    SCTOUR_PERCENT_TRAIN="${PERCENT}" \
    SCTOUR_BATCH_SIZE=2048 \
    SCTOUR_SKIP_ROBUSTNESS=1 \
    env -u LD_LIBRARY_PATH -u PYTHONPATH PYTHONNOUSERSITE=1 \
    "${PYTHON}" "${SC_TOUR_SCRIPT}" \
    > "${LOG_DIR}/sctour_${LINEAGE}.log" 2>&1

    echo "  Done: $(date)"
    echo ""
}

LINEAGE="${1:-all}"

case "${LINEAGE}" in
    tnk|all)
        run_sctour "tnk" \
            "${REPO_ROOT}/data/R/0508/tnk_tissue_comparison_v2_6_4_rm_choir23_28_31_41_ofa41_66_20260508/tnk_tissue_comparison_final.h5ad" \
            "cell_type_L4" "tissue" "counts" \
            2000 150 0.2
        ;;
esac

case "${LINEAGE}" in
    epithelial|all)
        run_sctour "epithelial" \
            "${REPO_ROOT}/data/R/0413/epithelial_tissue_comparison_v1_3_2_20260413/epithelial_tissue_comparison_final.h5ad" \
            "cell_type_L3" "tissue" "counts" \
            2000 150 0.1   # 278K cells, use 10% for training
        ;;
esac

case "${LINEAGE}" in
    basal|all)
        run_sctour "basal" \
            "${REPO_ROOT}/data/R/1228/basal/basal_filtered_20260104.h5ad" \
            "celltype" "tissue" "" \
            3000 150 0.2   # 84K cells, X is already counts, more HVG
        ;;
esac

case "${LINEAGE}" in
    stromal|all)
        run_sctour "stromal" \
            "${REPO_ROOT}/data/R/0508/stromal_endothelial_tissue_comparison_v1_1_2_rm_choir6_52_20260508/stromal_endothelial_tissue_comparison_final.h5ad" \
            "cell_type_L4" "tissue" "counts" \
            2000 150 0.2
        ;;
esac

echo "=== All lineages complete ==="
