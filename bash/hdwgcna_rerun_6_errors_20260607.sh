#!/usr/bin/env bash
# Re-run the 6 hdWGCNA tissue-preservation networks that errored on 2026-06-03
# with the fixed error→skipped classification in the runner.
set -euo pipefail

RUNNER="/home/h2048/script/R/modules/hdwgcna/programs/hdwgcna_tissue_preservation_runner_20260531.R"
OUT_BASE="/home/h2048/data/R/20260603/hdwgcna_tissue_preservation_serial"
LOG_BASE="/home/h2048/logs/20260607"

mkdir -p "$LOG_BASE"

echo "=== hdWGCNA targeted re-run of 6 error networks ==="
echo "Started: $(date --iso-8601=seconds)"
echo "Runner:  $RUNNER"
echo ""

run_one() {
  local lineage="$1"
  local rds_path="$2"
  local ct_col="$3"
  local celltypes="$4"
  local tissues="$5"
  local extra_args="$6"

  local out_dir="${OUT_BASE}/${lineage}"
  local log_file="${LOG_BASE}/hdwgcna_rerun_error_${lineage}_20260607.log"

  echo "--- $lineage ---"
  echo "  Celltypes: $celltypes"
  echo "  Tissues:   $tissues"
  echo "  RDS:       $rds_path"
  echo "  LOG:       $log_file"
  echo ""

  start_ts=$(date +%s)

  /usr/bin/Rscript "$RUNNER" \
    --rds-path "$rds_path" \
    --lineage-name "$lineage" \
    --out-dir "$out_dir" \
    --celltype-col "$ct_col" \
    --tissue-col tissue \
    --sample-col sample \
    --include-celltypes "$celltypes" \
    --include-tissues "$tissues" \
    --max-shared 12 \
    --target-metacells 250 \
    --metacell-min-cells 25 \
    --soft-power-r2-cutoff 0.85 \
    --network-type 'signed hybrid' \
    --tom-type signed \
    --cor-type pearson \
    --deep-split 4 \
    --min-module-size 20 \
    --merge-cut-height 0.25 \
    --preservation-permutations 25 \
    ${extra_args:-} \
    >> "$log_file" 2>&1

  rc=$?
  end_ts=$(date +%s)
  elapsed=$((end_ts - start_ts))
  echo "  Exit=$rc elapsed=${elapsed}s"
  echo ""
}

# ---- Rerun the 6 errored networks ----

# 1. stromal_smc: Peripheral_neuron_like / nose, sinus
run_one "stromal_smc" \
  "/home/h2048/data/R/0414/stromal_smc_tissue_comparison_v1_1_1_neuronlike_20260414/stromal_smc_tissue_comparison_final.rds" \
  "cell_type_L3" \
  "Peripheral_neuron_like" \
  "nose,sinus" \
  ""

# 2. bcell: Memory_B / respiratory_airway
run_one "bcell" \
  "/home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/bcell_tissue_comparison_final.rds" \
  "cell_type_L3" \
  "Memory_B" \
  "respiratory_airway" \
  ""

# 3. myeloid: Inflammatory_Interstitial_macrophages / lung_parenchyma
run_one "myeloid" \
  "/home/h2048/data/R/0414/myeloid_tissue_comparison_v1_2_2_20260414/myeloid_tissue_comparison_final.rds" \
  "cell_type_L3" \
  "Inflammatory_Interstitial_macrophages" \
  "lung_parenchyma" \
  ""

# 4. epithelial: Basal_Progenitor / sinus + Suprabasal_Cycling / nose
run_one "epithelial" \
  "/home/h2048/data/R/0508/epithelial_tissue_comparison_v1_3_3_rm_leiden14_17_20260508/epithelial_tissue_comparison_final.rds" \
  "cell_type_L3_curated" \
  "Basal_Progenitor,Suprabasal_Cycling" \
  "sinus,nose" \
  ""

echo "=== All reruns done @ $(date --iso-8601=seconds) ==="
echo ""
echo "Regenerating summary JSONs..."
