#!/usr/bin/env bash

set -u -o pipefail

REPO_ROOT="/home/h2048"
MANAGER="$REPO_ROOT/script/py/non_unified_airway/workflow/manage_airway_gwas_resource_layers_20260710.py"
EXPERIMENT_ROOT="$REPO_ROOT/docs/experiments/airway_gwas_only_standard_workflow_20260710"
MANIFEST="$EXPERIMENT_ROOT/inputs/gwas_reference_resource_manifest.tsv"
STATUS_DIR="$EXPERIMENT_ROOT/status"
LOG_DIR="$REPO_ROOT/logs/20260711"
LOG_FILE="$LOG_DIR/airway_gwas_resource_background_download.log"
LOCK_FILE="$LOG_DIR/airway_gwas_resource_background_download.lock"
PID_FILE="$LOG_DIR/airway_gwas_resource_background_download.pid"
ACTIVE_FILE="$STATUS_DIR/BACKGROUND_RESOURCE_DOWNLOAD_ACTIVE.md"
OK_FILE="$STATUS_DIR/BACKGROUND_RESOURCE_DOWNLOAD_OK.md"
FAILED_FILE="$STATUS_DIR/BACKGROUND_RESOURCE_DOWNLOAD_FAILED.md"

mkdir -p "$LOG_DIR" "$STATUS_DIR"
exec 9>"$LOCK_FILE"
if ! flock -n 9; then
  printf '%s another download supervisor already owns %s\n' "$(date --iso-8601=seconds)" "$LOCK_FILE" >>"$LOG_FILE"
  exit 0
fi

printf '%s\n' "$$" >"$PID_FILE"
rm -f "$OK_FILE" "$FAILED_FILE"

log() {
  printf '%s %s\n' "$(date --iso-8601=seconds)" "$*" >>"$LOG_FILE"
}

write_active() {
  local resource_id="$1"
  local message="$2"
  printf '# BACKGROUND_RESOURCE_DOWNLOAD_ACTIVE\n\n- updated_at: %s\n- pid: %s\n- resource_id: %s\n- state: %s\n- log: %s\n' \
    "$(date --iso-8601=seconds)" "$$" "$resource_id" "$message" "$LOG_FILE" >"$ACTIVE_FILE"
}

manifest_value() {
  local resource_id="$1"
  local column="$2"
  awk -F '\t' -v id="$resource_id" -v key="$column" '
    NR == 1 {
      for (i = 1; i <= NF; i++) header[$i] = i
      next
    }
    $1 == id { print $header[key]; exit }
  ' "$MANIFEST"
}

resource_complete() {
  [[ "$(manifest_value "$1" download_status)" == "downloaded" ]]
}

refresh_status() {
  GWAS_RESOURCE_SKIP_DOWNLOADS=1 python3 "$MANAGER" >>"$LOG_FILE" 2>&1
}

wait_for_existing_transfer() {
  local resource_id="$1"
  local storage_path
  local file_name
  storage_path="$(manifest_value "$resource_id" storage_path)"
  file_name="$(basename "$storage_path")"
  while pgrep -f "(wget|curl).*${file_name}" >/dev/null 2>&1; do
    write_active "$resource_id" "waiting_for_existing_transfer"
    log "waiting for existing transfer: $resource_id ($file_name)"
    sleep 60
  done
}

on_exit() {
  local exit_code=$?
  rm -f "$PID_FILE" "$ACTIVE_FILE"
  if [[ $exit_code -ne 0 ]]; then
    printf '# BACKGROUND_RESOURCE_DOWNLOAD_FAILED\n\n- failed_at: %s\n- exit_code: %s\n- log: %s\n' \
      "$(date --iso-8601=seconds)" "$exit_code" "$LOG_FILE" >"$FAILED_FILE"
    log "supervisor failed with exit code $exit_code"
  fi
}
trap on_exit EXIT

RESOURCE_QUEUE=(
  ldsc_eur_w_ld_chr
  ldsc_eur_weights_hm3_no_mhc
  ldsc_eur_frq
  ldsc_eur_baselineLD_v2_2
  twas_gtex_v8_mashr_covariance
  twas_gtex_v8_mashr_eqtl
  qtl_eqtlcatalogue_cytoimmgen_cd4_cc
  qtl_eqtlcatalogue_gencord_fibro_cc
  qtl_eqtlcatalogue_gtex_lung_cc
  qtl_eqtlcatalogue_blueprint_monocyte_cc
)

log "background supervisor started, pid=$$"
refresh_status

for resource_id in "${RESOURCE_QUEUE[@]}"; do
  if resource_complete "$resource_id"; then
    log "already complete: $resource_id"
    continue
  fi

  while ! resource_complete "$resource_id"; do
    wait_for_existing_transfer "$resource_id"
    refresh_status
    if resource_complete "$resource_id"; then
      break
    fi

    write_active "$resource_id" "downloading"
    log "download attempt started: $resource_id"
    GWAS_DOWNLOAD_TOOL=wget \
      GWAS_DOWNLOAD_RESOURCE_IDS="$resource_id" \
      GWAS_DOWNLOAD_TIMEOUT_SECONDS=21600 \
      GWAS_DOWNLOAD_PASSES=1 \
      python3 "$MANAGER" >>"$LOG_FILE" 2>&1
    exit_code=$?
    log "download attempt finished: $resource_id exit_code=$exit_code"
    refresh_status

    if ! resource_complete "$resource_id"; then
      write_active "$resource_id" "retry_wait"
      sleep 30
    fi
  done

  log "resource complete: $resource_id"
done

refresh_status
rm -f "$ACTIVE_FILE" "$FAILED_FILE"
printf '# BACKGROUND_RESOURCE_DOWNLOAD_OK\n\n- completed_at: %s\n- log: %s\n' \
  "$(date --iso-8601=seconds)" "$LOG_FILE" >"$OK_FILE"
log "all queued Layer A core resources completed"
