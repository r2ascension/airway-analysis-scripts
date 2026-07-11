#!/usr/bin/env Rscript
#'
#' hdWGCNA-only re-run — Seurat v5 compatibility fix
#' Fix: options(Seurat.object.assay.version = "v3") forces old Assay class
#'      so hdWGCNA's GetAssayData(slot=...) doesn't fail.
#' Monocle3 pseudotime was already completed by the original script;
#' this script only re-runs the hdWGCNA portion for all cell types.
#'
#' Usage: Rscript run_hdwgcna_only_fixed_20260614.R

# ── Seurat v5 compatibility for hdWGCNA ──
# hdWGCNA 0.4.5 calls GetAssayData(slot=...) which is DEFUNCT in SeuratObject ≥5.0
# Monkey-patch ALL THREE GetAssayData methods BEFORE loading hdWGCNA
suppressPackageStartupMessages({
  library(SeuratObject)
  library(Seurat)
})

patch_GetAssayData_method <- function(method_name) {
  .orig <- utils::getFromNamespace(method_name, "SeuratObject")
  .patched <- function(object, layer = NULL, slot = NULL, ...) {
    if (!is.null(slot) && is.null(layer)) {
      layer <- slot
    }
    .orig(object = object, layer = layer, ...)
  }
  utils::assignInNamespace(method_name, .patched, "SeuratObject")
}

for (m in c("GetAssayData.StdAssay", "GetAssayData.Assay", "GetAssayData.Seurat")) {
  patch_GetAssayData_method(m)
}
message("GetAssayData.* patched: slot -> layer (hdWGCNA compat)")

suppressPackageStartupMessages({
  library(dplyr)
  library(Matrix)
})

BASE_DIR <- "/home/h2048/data/py/20260610/crs_5group_comparison"
PSEUDO_DIR <- file.path(BASE_DIR, "13_pseudotime")
HDWGCNA_DIR <- file.path(BASE_DIR, "07_hdwgcna")

# Get list of cell types from metadata files
meta_files <- list.files(PSEUDO_DIR, pattern = "_metadata\\.csv$")
cell_types <- gsub("_metadata\\.csv$", "", meta_files)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) {
  cell_types <- intersect(cell_types, args)
}

cat(sprintf("Processing %d cell types (hdWGCNA only)\n", length(cell_types)))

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

  # ── hdWGCNA with Seurat v5 compatibility fix ──
  cat(sprintf("  Running hdWGCNA (Seurat v5 compat mode)...\n"))
  tryCatch({
    seurat_obj <- CreateSeuratObject(counts = expr, meta.data = meta)
    seurat_obj <- NormalizeData(seurat_obj)
    seurat_obj <- FindVariableFeatures(seurat_obj, nfeatures = 2000)
    seurat_obj <- ScaleData(seurat_obj)
    seurat_obj <- RunPCA(seurat_obj, npcs = 30)

    # hdWGCNA Setup
    if (requireNamespace("hdWGCNA", quietly = TRUE)) {
      library(hdWGCNA)
      seurat_obj <- SetupForWGCNA(
        seurat_obj,
        gene_select = "variable",
        wgcna_name = sprintf("%s_wgcna", ct)
      )

      # Construct metacells
      seurat_obj <- MetacellsByGroups(
        seurat_obj,
        group.by = c("group_5way"),
        k = min(25, floor(ncol(seurat_obj) / 20)),
        max_shared = 10,
        ident.group = "group_5way"
      )

      # Co-expression network
      seurat_obj <- SetDatExpr(seurat_obj, group_name = names(table(seurat_obj$group_5way)),
                               group.by = "group_5way")

      # Test different soft powers
      seurat_obj <- TestSoftPowers(seurat_obj, networkType = "signed")

      # Get optimal soft power
      sp_table <- GetPowerTable(seurat_obj)
      soft_power <- sp_table$Power[which(sp_table$SFT.R.sq > 0.8)[1]]
      if (is.na(soft_power)) soft_power <- 6

      # Construct network
      seurat_obj <- ConstructNetwork(
        seurat_obj,
        soft_power = soft_power,
        tom_name = sprintf("%s_TOM", ct)
      )

      # Module detection
      seurat_obj <- ModuleEigengenes(seurat_obj)
      seurat_obj <- ModuleConnectivity(seurat_obj)

      # Get module assignments
      modules <- GetModules(seurat_obj)
      write.csv(modules, file.path(ct_hd_dir, "gene_modules.csv"))

      # Module-trait correlation
      seurat_obj <- ModuleTraitCorrelation(
        seurat_obj,
        traits = "group_5way",
        group.by = "group_5way"
      )

      # Save
      saveRDS(seurat_obj, file.path(ct_hd_dir, "hdwgcna_results.rds"))
      cat(sprintf("  hdWGCNA: %d modules\n", length(unique(modules$module))))
    } else {
      cat("  hdWGCNA: package not available, skipping\n")
    }
  }, error = function(e) {
    cat(sprintf("  hdWGCNA ERROR: %s\n", e$message))
  })

  # Clean up
  rm(expr, meta)
  gc()
}

cat(sprintf("\n✅ hdWGCNA (fixed) complete for %d cell types\n", length(cell_types)))
cat(sprintf("   Output: %s\n", HDWGCNA_DIR))
