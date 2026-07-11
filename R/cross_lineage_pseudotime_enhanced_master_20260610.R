#!/usr/bin/env Rscript
# ==============================================================================
# Cross-Lineage ENHANCED Pseudotime Master Orchestrator (2026-06-10)
# ==============================================================================
# Calls the enhanced driver (all methods) for each L1 lineage sequentially.
# Order: smallest first → largest last.
# ==============================================================================

DRIVER_SCRIPT <- "/home/h2048/script/R/cross_lineage_pseudotime_enhanced_driver_20260610.R"
OUTPUT_BASE  <- "/home/h2048/data/R/0610/cross_lineage_pseudotime_enhanced_20260610"

LINEAGES <- list(
  smc = list(
    name = "smc", h5ad = "/home/h2048/data/R/0414/stromal_smc_tissue_comparison_v1_1_1_neuronlike_20260414/stromal_smc_tissue_comparison_final_fullgene.h5ad",
    min_cells = 30L, max_trend = 20L
  ),
  bcell = list(
    name = "bcell", h5ad = "/home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/bcell_tissue_comparison_final_fullgene.h5ad",
    min_cells = 30L, max_trend = 20L
  ),
  fibroblast = list(
    name = "fibroblast", h5ad = "/home/h2048/data/R/0414/stromal_fibroblast_tissue_comparison_v1_1_1_rm_choir_20260414/stromal_fibroblast_tissue_comparison_final_fullgene.h5ad",
    min_cells = 50L, max_trend = 25L
  ),
  endothelial = list(
    name = "endothelial", h5ad = "/home/h2048/data/R/0508/stromal_endothelial_tissue_comparison_v1_1_2_rm_choir6_52_20260508/stromal_endothelial_tissue_comparison_final_fullgene.h5ad",
    min_cells = 50L, max_trend = 25L
  ),
  tnk = list(
    name = "tnk", h5ad = "/home/h2048/data/R/0508/tnk_tissue_comparison_v2_6_4_rm_choir23_28_31_41_ofa41_66_20260508/tnk_tissue_comparison_final_fullgene.h5ad",
    min_cells = 50L, max_trend = 30L
  ),
  myeloid = list(
    name = "myeloid", h5ad = "/home/h2048/data/R/0416/myeloid_tissue_comparison_v1_2_3_20260416/myeloid_tissue_comparison_final_fullgene.h5ad",
    min_cells = 50L, max_trend = 30L
  ),
  epithelial = list(
    name = "epithelial",
    h5ad = "/home/h2048/data/R/0508/epithelial_tissue_comparison_v1_3_3_rm_leiden14_17_20260508/epithelial_tissue_comparison_final_fullgene.h5ad",
    min_cells = 50L, max_trend = 40L,
    use_sampled = TRUE,  # Epithelial is too large: use pre-sampled 20K cells
    sampled_dir = "/home/h2048/data/R/0609/cross_lineage_pseudotime_20260609/epithelial"
  )
)

cat("\n", strrep("=", 80), "\n", sep = "")
cat("ENHANCED CROSS-LINEAGE PSEUDOTIME MASTER ORCHESTRATOR\n")
cat("Started: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n", sep = "")
cat("Methods: Slingshot(+NA fix), Monocle3, Monocle2, TSCAN, SCORPIUS, CytoTRACE2, DPT, PHATE, Palantir, VIA, CellRank\n")
cat("Output:  ", OUTPUT_BASE, "\n", sep = "")
cat(strrep("=", 80), "\n\n", sep = "")

if (!dir.exists(OUTPUT_BASE)) dir.create(OUTPUT_BASE, recursive = TRUE, showWarnings = FALSE)

master_log <- data.frame(lineage = names(LINEAGES), start_time = NA_character_, end_time = NA_character_, status = "not_started", n_tissues = NA_integer_, n_slingshot = NA_integer_, n_methods_total = NA_integer_, error = NA_character_, stringsAsFactors = FALSE)

if (!exists("elp_driver_main", mode = "function")) source(DRIVER_SCRIPT)

for (i in seq_along(LINEAGES)) {
  cfg <- LINEAGES[[i]]
  lineage_name <- cfg$name
  cat("\n", strrep("#", 80), "\n", sep = "")
  cat("### LINEAGE ", i, "/", length(LINEAGES), ": ", toupper(lineage_name), "\n", sep = "")
  cat(strrep("#", 80), "\n", sep = "")
  master_log$start_time[i] <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")

  LINEAGE_NAME <<- cfg$name
  H5AD_PATH <<- cfg$h5ad
  OUTPUT_BASE <<- OUTPUT_BASE
  MIN_CELLS <<- cfg$min_cells
  MAX_TREND_GENES <<- cfg$max_trend
  SKIP_EXISTING <<- TRUE

  # Epithelial: use sampled h5ad files
  if (isTRUE(cfg$use_sampled) && !is.null(cfg$sampled_dir)) {
    cat("Epithelial: using sampled h5ad files (20K cells/tissue)\n")
    H5AD_PATH <<- cfg$sampled_dir  # Will be handled specially
    # Run per-tissue with individual sampled files
    tissues <- c("lung_parenchyma", "nose", "sinus", "respiratory_airway")
    lineage_dir <- file.path(OUTPUT_BASE, "epithelial")
    if (!dir.exists(lineage_dir)) dir.create(lineage_dir, recursive = TRUE, showWarnings = FALSE)
    LOG_FILE <<- file.path(lineage_dir, "enhanced_driver_epithelial.log")
    if (file.exists(LOG_FILE)) unlink(LOG_FILE)

    library(reticulate)
    tryCatch(use_condaenv("bbknn_env", required = TRUE), error = function(e) NULL)
    sc <- import("scanpy")

    run_log <- data.frame(lineage = "epithelial", tissue = tissues, n_cells = NA_integer_, stringsAsFactors = FALSE)
    for (m in c("Slingshot","Monocle3","Monocle2","TSCAN","SCORPIUS","CytoTRACE2","DPT","PHATE","Palantir","VIA"))
      run_log[[paste0(m,"_status")]] <- NA_character_
    run_log$n_dynamic_genes <- NA_integer_
    run_log$error_message <- NA_character_

    for (ti in seq_along(tissues)) {
      tissue_name <- tissues[ti]
      tissue_safe <- gsub(" ", "_", tissue_name)
      sampled_h5ad <- file.path(cfg$sampled_dir, tissue_safe, paste0("epithelial_sampled_", tissue_safe, ".h5ad"))
      if (!file.exists(sampled_h5ad)) {
        elp_log("SKIP: sampled file not found: ", sampled_h5ad)
        run_log$error_message[ti] <- "sampled_h5ad_missing"
        next
      }
      cat("\n--- Epithelial / ", tissue_name, " ---\n", sep = "")
      elp_log("Using sampled h5ad: ", sampled_h5ad)
      # Import (simplified for pre-sampled file)
      adata_sub <- sc$read_h5ad(sampled_h5ad)
      expr_mat <- Matrix::t(Matrix::Matrix(as.matrix(adata_sub$X), sparse = TRUE))
      gene_names <- as.character(adata_sub$var_names$values)
      cell_names <- as.character(adata_sub$obs_names$values)
      rownames(expr_mat) <- gene_names; colnames(expr_mat) <- cell_names
      seu <- CreateSeuratObject(counts = expr_mat, assay = "RNA", meta.data = as.data.frame(adata_sub$obs))
      seu <- NormalizeData(seu); seu <- FindVariableFeatures(seu, nfeatures = 2000)
      seu <- ScaleData(seu, verbose = FALSE); seu <- RunPCA(seu, npcs = 30, verbose = FALSE)
      seu <- RunUMAP(seu, dims = 1:30, verbose = FALSE)
      run_log$n_cells[ti] <- ncol(seu)

      tissue_dir <- file.path(lineage_dir, tissue_safe)
      dir.create(tissue_dir, recursive = TRUE, showWarnings = FALSE)

      # Run methods
      all_tables <- list()
      sling_res <- elp_run_slingshot_fixed(seu, "epithelial", tissue_name, tissue_dir)
      if (!is.null(sling_res$pseudotime_table)) all_tables$Slingshot <- sling_res$pseudotime_table
      run_log$Slingshot_status[ti] <- if (identical(sling_res$status,"ok")||identical(sling_res$status,"reused")) "ok" else sling_res$status

      m3_res <- elp_run_monocle3(seu, "epithelial", tissue_name, tissue_dir)
      if (!is.null(m3_res$pseudotime_table)) all_tables$Monocle3 <- m3_res$pseudotime_table
      run_log$Monocle3_status[ti] <- if (identical(m3_res$status,"ok")||identical(m3_res$status,"reused")) "ok" else m3_res$status

      if (RUN_MONOCLE2) {
        m2_res <- elp_run_monocle2(seu, "epithelial", tissue_name, tissue_dir)
        if (!is.null(m2_res$pseudotime_table)) all_tables$Monocle2 <- m2_res$pseudotime_table
        run_log$Monocle2_status[ti] <- if (identical(m2_res$status,"ok")||identical(m2_res$status,"reused")) "ok" else m2_res$status
      }

      top_genes <- if (!is.null(all_tables$Slingshot)) elp_select_dynamic_genes(seu, all_tables$Slingshot, MAX_TREND_GENES) else head(VariableFeatures(seu), MAX_TREND_GENES)
      run_log$n_dynamic_genes[ti] <- length(top_genes)

      tscan_res <- elp_run_tscan(seu, tissue_dir, top_genes)
      if (!is.null(tscan_res$pseudotime_table)) all_tables$TSCAN <- tscan_res$pseudotime_table
      run_log$TSCAN_status[ti] <- if (identical(tscan_res$status,"ok")||identical(tscan_res$status,"reused")) "ok" else tscan_res$status

      scorp_res <- elp_run_scorpius(seu, tissue_dir, top_genes)
      if (!is.null(scorp_res$pseudotime_table)) all_tables$SCORPIUS <- scorp_res$pseudotime_table
      run_log$SCORPIUS_status[ti] <- if (identical(scorp_res$status,"ok")||identical(scorp_res$status,"reused")) "ok" else scorp_res$status

      cyto_res <- elp_run_cytotrace2(seu, tissue_dir, top_genes)
      if (!is.null(cyto_res$pseudotime_table)) all_tables$CytoTRACE2 <- cyto_res$pseudotime_table
      run_log$CytoTRACE2_status[ti] <- if (identical(cyto_res$status,"ok")||identical(cyto_res$status,"reused")) "ok" else cyto_res$status

      # Python methods
      py_res <- elp_run_python_methods(seu, tissue_dir, top_genes)
      if (!is.null(py_res$tables)) for (m in names(py_res$tables)) { all_tables[[m]] <- py_res$tables[[m]]; run_log[[paste0(m,"_status")]][ti] <- "ok" }

      # Gene trends for each method
      for (method_name in names(all_tables)) {
        if (grepl("^(Slingshot|Monocle3|Monocle2|TSCAN|SCORPIUS|CytoTRACE2|DPT|PHATE|Palantir|VIA)$", method_name))
          elp_gene_trends_for_method(seu, all_tables[[method_name]], method_name, tissue_dir, top_genes)
      }

      # Heatmap
      if (!is.null(all_tables$Slingshot) && length(top_genes) >= 3) {
        trend_dir <- elp_ensure_dir(file.path(tissue_dir, "gene_trends"))
        tryCatch(elp_gene_pseudotime_heatmap(seu, all_tables$Slingshot, top_genes, file.path(trend_dir, "gene_pseudotime_heatmap.pdf"), paste("Epithelial", tissue_name)), error = function(e) NULL)
      }

      # Cross-method comparison
      if (length(all_tables) >= 2) elp_cross_method_phenotype_comparison(all_tables, seu, tissue_dir)

      rm(seu); gc()
      elp_log("COMPLETED: epithelial / ", tissue_name)
    }
    elp_write_tsv(run_log, file.path(lineage_dir, "pipeline_run_log_epithelial.tsv"))
    master_log$n_tissues[i] <- nrow(run_log)
    master_log$n_slingshot[i] <- sum(run_log$Slingshot_status %in% c("ok","reused"), na.rm = TRUE)
    master_log$status[i] <- "completed"
  } else {
    # Normal lineage: use driver main
    if (!file.exists(H5AD_PATH)) { master_log$status[i] <- "h5ad_not_found"; master_log$error[i] <- paste("Missing:", H5AD_PATH); next }
    run_result <- tryCatch({ elp_driver_main() }, error = function(e) { cat("FATAL: ", conditionMessage(e), "\n"); NULL })
    if (!is.null(run_result) && is.data.frame(run_result)) {
      master_log$n_tissues[i] <- nrow(run_result)
      master_log$n_slingshot[i] <- sum(run_result$Slingshot_status %in% c("ok","reused"), na.rm = TRUE)
      master_log$status[i] <- "completed"
    } else {
      master_log$status[i] <- "failed"
      master_log$error[i] <- "Driver returned NULL"
    }
  }

  master_log$end_time[i] <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  cat("\nLineage ", lineage_name, " status: ", master_log$status[i], "\n", sep = "")
  gc()
}

# Write master log
master_log_path <- file.path(OUTPUT_BASE, "enhanced_master_pipeline_log.tsv")
write.table(master_log, file = master_log_path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
cat("\nMaster log: ", master_log_path, "\n", sep = "")
print(master_log[, c("lineage","status","n_tissues","n_slingshot")])
cat("\nPIPELINE COMPLETE\n")
