#!/usr/bin/env Rscript
# ==============================================================================
# Cross-Lineage Pseudotime Master Orchestrator (2026-06-09)
# ==============================================================================
# Calls the driver script for each L1 lineage sequentially.
# Run order: smallest lineage first (SMC → Bcell → Fibroblast → Endothelial → TNK → Myeloid → Epithelial)
# ==============================================================================

DRIVER_SCRIPT <- "/home/h2048/script/R/cross_lineage_pseudotime_driver_20260609.R"
OUTPUT_BASE  <- "/home/h2048/data/R/0609/cross_lineage_pseudotime_20260609"

# ── Lineage configurations ───────────────────────────────────────────────────
LINEAGES <- list(
  smc = list(
    name = "smc",
    h5ad = "/home/h2048/data/R/0414/stromal_smc_tissue_comparison_v1_1_1_neuronlike_20260414/stromal_smc_tissue_comparison_final_fullgene.h5ad",
    min_cells = 30L,
    max_trend_genes = 20L
  ),
  bcell = list(
    name = "bcell",
    h5ad = "/home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/bcell_tissue_comparison_final_fullgene.h5ad",
    min_cells = 30L,
    max_trend_genes = 20L
  ),
  fibroblast = list(
    name = "fibroblast",
    h5ad = "/home/h2048/data/R/0414/stromal_fibroblast_tissue_comparison_v1_1_1_rm_choir_20260414/stromal_fibroblast_tissue_comparison_final_fullgene.h5ad",
    min_cells = 50L,
    max_trend_genes = 25L
  ),
  endothelial = list(
    name = "endothelial",
    h5ad = "/home/h2048/data/R/0508/stromal_endothelial_tissue_comparison_v1_1_2_rm_choir6_52_20260508/stromal_endothelial_tissue_comparison_final_fullgene.h5ad",
    min_cells = 50L,
    max_trend_genes = 25L
  ),
  tnk = list(
    name = "tnk",
    h5ad = "/home/h2048/data/R/0508/tnk_tissue_comparison_v2_6_4_rm_choir23_28_31_41_ofa41_66_20260508/tnk_tissue_comparison_final_fullgene.h5ad",
    min_cells = 50L,
    max_trend_genes = 30L
  ),
  myeloid = list(
    name = "myeloid",
    h5ad = "/home/h2048/data/R/0416/myeloid_tissue_comparison_v1_2_3_20260416/myeloid_tissue_comparison_final_fullgene.h5ad",
    min_cells = 50L,
    max_trend_genes = 30L
  ),
  epithelial = list(
    name = "epithelial",
    h5ad = "/home/h2048/data/R/0508/epithelial_tissue_comparison_v1_3_3_rm_leiden14_17_20260508/epithelial_tissue_comparison_final_fullgene.h5ad",
    min_cells = 50L,
    max_trend_genes = 40L
  )
)

# ── Main ─────────────────────────────────────────────────────────────────────
cat("\n", strrep("=", 80), "\n", sep = "")
cat("CROSS-LINEAGE PSEUDOTIME MASTER ORCHESTRATOR\n")
cat("Started: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n", sep = "")
cat("Output:  ", OUTPUT_BASE, "\n", sep = "")
cat(strrep("=", 80), "\n\n", sep = "")

# Ensure output base exists
if (!dir.exists(OUTPUT_BASE)) dir.create(OUTPUT_BASE, recursive = TRUE, showWarnings = FALSE)

master_log <- data.frame(
  lineage = names(LINEAGES),
  start_time = NA_character_,
  end_time = NA_character_,
  status = "not_started",
  n_tissues_processed = NA_integer_,
  n_slingshot_ok = NA_integer_,
  n_monocle3_ok = NA_integer_,
  n_paga_ok = NA_integer_,
  error = NA_character_,
  stringsAsFactors = FALSE
)

# Source the driver once
if (!exists("clp_driver_main", mode = "function")) {
  cat("Loading driver script: ", DRIVER_SCRIPT, "\n\n", sep = "")
  source(DRIVER_SCRIPT)
}

for (i in seq_along(LINEAGES)) {
  cfg <- LINEAGES[[i]]
  lineage_name <- cfg$name
  cat("\n", strrep("#", 80), "\n", sep = "")
  cat("### LINEAGE ", i, "/", length(LINEAGES), ": ", toupper(lineage_name), "\n", sep = "")
  cat(strrep("#", 80), "\n", sep = "")

  master_log$start_time[i] <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")

  # Set globals for the driver
  LINEAGE_NAME <<- cfg$name
  H5AD_PATH <<- cfg$h5ad
  OUTPUT_BASE <<- OUTPUT_BASE  # same base for all
  MIN_CELLS <<- cfg$min_cells
  MAX_TREND_GENES <<- cfg$max_trend_genes

  # Verify h5ad exists
  if (!file.exists(H5AD_PATH)) {
    master_log$status[i] <- "h5ad_not_found"
    master_log$error[i] <- paste("Missing:", H5AD_PATH)
    next
  }

  # Run driver
  run_result <- tryCatch({
    clp_driver_main()
  }, error = function(e) {
    cat("FATAL: Driver failed for ", lineage_name, ": ", conditionMessage(e), "\n", sep = "")
    NULL
  })

  master_log$end_time[i] <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")

  if (!is.null(run_result) && is.data.frame(run_result)) {
    master_log$n_tissues_processed[i] <- nrow(run_result)
    master_log$n_slingshot_ok[i] <- sum(run_result$slingshot_status %in% c("ok", "reused"), na.rm = TRUE)
    master_log$n_monocle3_ok[i] <- sum(run_result$monocle3_status %in% c("ok", "reused"), na.rm = TRUE)
    master_log$n_paga_ok[i] <- sum(run_result$paga_status %in% c("ok", "reused"), na.rm = TRUE)
    master_log$status[i] <- "completed"
  } else {
    master_log$status[i] <- "failed"
    master_log$error[i] <- "Driver returned NULL"
  }

  cat("\nLineage ", lineage_name, " status: ", master_log$status[i], "\n", sep = "")
  cat("  Tissues processed: ", master_log$n_tissues_processed[i], "\n", sep = "")
  gc()
}

# Write master log
master_log_path <- file.path(OUTPUT_BASE, "cross_lineage_master_pipeline_log.tsv")
write.table(master_log, file = master_log_path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
cat("\nMaster log written to: ", master_log_path, "\n", sep = "")

# Print final summary
cat("\n", strrep("=", 80), "\n", sep = "")
cat("PIPELINE COMPLETE\n")
cat("Time: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n", sep = "")
print(master_log[, c("lineage", "status", "n_tissues_processed", "n_slingshot_ok", "n_monocle3_ok")])
cat(strrep("=", 80), "\n", sep = "")
