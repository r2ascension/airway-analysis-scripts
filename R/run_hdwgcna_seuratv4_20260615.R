#!/usr/bin/env Rscript
#'
#' hdWGCNA on epithelial L3 subtypes — Seurat v4 environment
#' Runs hdWGCNA co-expression network analysis on pre-exported CSV data.
#' Requires: Seurat v4 (4.4.x) + hdWGCNA in seurat_v4 conda env.
#'
#' Usage: Rscript run_hdwgcna_seuratv4_20260615.R [cell_type]
#'   If cell_type omitted, processes all 16 epithelial L3 types.

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(Matrix)
  library(WGCNA)  # must load before hdWGCNA for crossprod compatibility
})

# WGCNA settings
options(stringsAsFactors = FALSE)
enableWGCNAThreads(nThreads = 4)

BASE_DIR <- "/home/h2048/data/py/20260610/crs_5group_comparison"
PSEUDO_DIR <- file.path(BASE_DIR, "13_pseudotime")
HDWGCNA_DIR <- file.path(BASE_DIR, "07_hdwgcna_seuratv4")  # new output dir to avoid mixing

# Get list of cell types from metadata files
meta_files <- list.files(PSEUDO_DIR, pattern = "_metadata\\.csv$")
cell_types <- gsub("_metadata\\.csv$", "", meta_files)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) {
  cell_types <- intersect(cell_types, args)
}

cat(sprintf("Processing %d cell types (hdWGCNA, Seurat v4)\n", length(cell_types)))

for (ct in cell_types) {
  cat(sprintf("\n=== %s ===\n", ct))

  ct_hd_dir <- file.path(HDWGCNA_DIR, ct)
  dir.create(ct_hd_dir, showWarnings = FALSE, recursive = TRUE)

  # Load expression
  expr_path <- file.path(PSEUDO_DIR, sprintf("%s_expression.csv.gz", ct))
  meta_path <- file.path(PSEUDO_DIR, sprintf("%s_metadata.csv", ct))

  if (!file.exists(expr_path) || !file.exists(meta_path)) {
    cat(sprintf("  SKIP: missing files for %s\n", ct))
    next
  }

  cat(sprintf("  Loading expression...\n"))
  expr <- as.matrix(read.csv(expr_path, row.names = 1, check.names = FALSE))
  meta <- read.csv(meta_path, row.names = 1, check.names = FALSE)
  colnames(expr) <- rownames(meta)
  cat(sprintf("  %d genes x %d cells\n", nrow(expr), ncol(expr)))

  # Skip if too few cells
  if (ncol(expr) < 100) {
    cat(sprintf("  SKIP: only %d cells\n", ncol(expr)))
    next
  }

  # ── hdWGCNA with Seurat v4 ──
  cat(sprintf("  Running hdWGCNA...\n"))
  tryCatch({
    seurat_obj <- CreateSeuratObject(counts = expr, meta.data = meta)
    # Ensure group_5way is a factor (hdWGCNA requirement)
    seurat_obj$group_5way <- as.factor(seurat_obj$group_5way)
    seurat_obj <- NormalizeData(seurat_obj)
    seurat_obj <- FindVariableFeatures(seurat_obj, nfeatures = 2000)
    seurat_obj <- ScaleData(seurat_obj)
    seurat_obj <- RunPCA(seurat_obj, npcs = 30)

    if (requireNamespace("hdWGCNA", quietly = TRUE)) {
      library(hdWGCNA)

      # Print versions for debugging
      cat(sprintf("  Seurat: %s, hdWGCNA: %s\n",
                  as.character(packageVersion("Seurat")),
                  as.character(packageVersion("hdWGCNA"))))

      seurat_obj <- SetupForWGCNA(
        seurat_obj,
        gene_select = "variable",
        wgcna_name = sprintf("%s_wgcna", ct)
      )

      # Construct metacells
      k_val <- min(25, floor(ncol(seurat_obj) / 20))
      cat(sprintf("  MetacellsByGroups: k=%d\n", k_val))

      # Get available groups in this cell type
      avail_groups <- names(table(seurat_obj$group_5way))
      avail_groups <- avail_groups[avail_groups != ""]  # remove empty
      cat(sprintf("  Groups: %s\n", paste(avail_groups, collapse=", ")))

      # Skip if fewer than 2 groups (need variation for WGCNA)
      if (length(avail_groups) < 2) {
        cat(sprintf("  SKIP: only %d group(s) available\n", length(avail_groups)))
        next
      }

      seurat_obj <- MetacellsByGroups(
        seurat_obj,
        group.by = c("group_5way"),
        k = k_val,
        max_shared = 10,
        ident.group = "group_5way"
      )

      # Re-check available groups after metacell construction
      # (small groups may have been filtered out)
      mc_groups <- names(table(seurat_obj$group_5way))
      mc_groups <- mc_groups[mc_groups != ""]
      cat(sprintf("  Post-metacell groups: %s\n", paste(mc_groups, collapse=", ")))

      if (length(mc_groups) < 2) {
        cat(sprintf("  SKIP: only %d metacell group(s)\n", length(mc_groups)))
        next
      }

      # Co-expression network
      cat(sprintf("  SetDatExpr: %d groups\n", length(mc_groups)))
      seurat_obj <- SetDatExpr(seurat_obj, group_name = mc_groups,
                               group.by = "group_5way")

      # Test soft powers
      cat("  TestSoftPowers...\n")
      seurat_obj <- TestSoftPowers(seurat_obj, networkType = "signed")

      # Get optimal soft power
      sp_table <- GetPowerTable(seurat_obj)
      soft_power <- sp_table$Power[which(sp_table$SFT.R.sq > 0.8)[1]]
      if (is.na(soft_power)) soft_power <- 6
      cat(sprintf("  Soft power: %d\n", soft_power))

      # Construct network (overwrite TOM from previous partial runs)
      cat("  ConstructNetwork...\n")
      seurat_obj <- ConstructNetwork(
        seurat_obj,
        soft_power = soft_power,
        tom_name = sprintf("%s_TOM", ct),
        overwrite_tom = TRUE
      )

      # Module detection
      cat("  ModuleEigengenes...\n")
      seurat_obj <- ModuleEigengenes(seurat_obj)
      # ModuleConnectivity skipped: known "crossprod BUILTIN" error
      # with R 4.3.3 + WGCNA 1.74 combo. Not essential for module output.
      tryCatch({
        seurat_obj <- ModuleConnectivity(seurat_obj)
        cat("  ModuleConnectivity OK\n")
      }, error = function(e) {
        cat(sprintf("  ModuleConnectivity skipped: %s\n", e$message))
      })

      # Get module assignments
      modules <- GetModules(seurat_obj)
      write.csv(modules, file.path(ct_hd_dir, "gene_modules.csv"))

      # Module-trait correlation
      cat("  ModuleTraitCorrelation...\n")
      seurat_obj <- ModuleTraitCorrelation(
        seurat_obj,
        traits = "group_5way",
        group.by = "group_5way"
      )

      # Save full results
      saveRDS(seurat_obj, file.path(ct_hd_dir, "hdwgcna_results.rds"))
      cat(sprintf("  ✅ hdWGCNA: %d modules, soft_power=%d\n",
                  length(unique(modules$module)), soft_power))
    } else {
      cat("  hdWGCNA: package not available, skipping\n")
    }
  }, error = function(e) {
    cat(sprintf("  ❌ hdWGCNA ERROR: %s\n", e$message))
  })

  # Clean up
  rm(expr, meta)
  gc()
}

cat(sprintf("\n✅ hdWGCNA (Seurat v4) complete for %d cell types\n", length(cell_types)))
cat(sprintf("   Output: %s\n", HDWGCNA_DIR))
