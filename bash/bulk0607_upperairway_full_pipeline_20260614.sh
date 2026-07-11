#!/bin/bash
# ==============================================================================
# Bulk0607 Upper-Airway Deconvolution — Full Pipeline Runner
# ==============================================================================
# 1. Pre-compute upper-airway (nose+sinus) GEP from latest lineage h5ads
# 2. Run BayesPrism with the filtered reference
# 3. Generate visualizations
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="/home/h2048/script"
OUTPUT_DIR="/home/h2048/data/R/bulk0607_upperairway"

echo "========================================"
echo "Upper Airway Deconvolution Pipeline"
echo "========================================"
echo "Output: $OUTPUT_DIR"
echo ""

# Step 1: Pre-compute GEP
echo "=== Step 1: Pre-computing Upper Airway GEP ==="
env -u LD_LIBRARY_PATH -u PYTHONPATH PYTHONNOUSERSITE=1 \
  conda run -n scvi_env python3 \
  "${SCRIPT_DIR}/py/precompute_l2_gep_upperairway_20260614.py"

echo ""
echo "=== Step 2: Running BayesPrism Deconvolution ==="
# Modify the original pipeline config on-the-fly and run
sed \
  -e 's|OUTPUT_DIR <- "/home/h2048/data/R/bulk0607"|OUTPUT_DIR <- "/home/h2048/data/R/bulk0607_upperairway"|' \
  -e 's|GEP_DIR <- file.path(OUTPUT_DIR, "reference")|GEP_DIR <- "/home/h2048/data/R/bulk0607_upperairway/reference"|' \
  -e 's|GEP_CSV <- file.path(GEP_DIR, "combined_l2_gep.csv.gz")|GEP_CSV <- file.path(GEP_DIR, "combined_l2_gep.csv.gz")|' \
  "${SCRIPT_DIR}/R/bulk0607_l2_deconvolution_pipeline.R" > \
  "/tmp/bulk0607_upperairway_pipeline_20260614.R"

Rscript "/tmp/bulk0607_upperairway_pipeline_20260614.R"

echo ""
echo "========================================"
echo "Pipeline Complete!"
echo "Output: $OUTPUT_DIR"
echo "========================================"
