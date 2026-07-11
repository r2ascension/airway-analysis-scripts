#!/usr/bin/env Rscript
#'
#' Methods 7 (hdWGCNA) + 13 (Pseudotime) — using pre-exported CSV data
#' Lightweight version that avoids loading the full h5ad into R.
#'
#' Usage: Rscript run_hdwgcna_pseudotime_csv_20260611.R [cell_type]
#'   If cell_type omitted, processes all cell types sequentially.

suppressPackageStartupMessages({
  library(Seurat)
  library(monocle3)
  library(dplyr)
  library(Matrix)
})

BASE_DIR <- "/home/h2048/data/py/20260610/crs_5group_comparison"
PSEUDO_DIR <- file.path(BASE_DIR, "13_pseudotime")
HDWGCNA_DIR <- file.path(BASE_DIR, "07_hdwgcna")

args <- commandArgs(trailingOnly = TRUE)

# Get list of cell types from metadata files
meta_files <- list.files(PSEUDO_DIR, pattern = "_metadata\\.csv$")
cell_types <- gsub("_metadata\\.csv$", "", meta_files)

if (length(args) > 0) {
  cell_types <- intersect(cell_types, args)
}

cat(sprintf("Processing %d cell types\n", length(cell_types)))

for (ct in cell_types) {
  cat(sprintf("\n=== %s ===\n", ct))

  ct_hd_dir <- file.path(HDWGCNA_DIR, ct)
  dir.create(ct_hd_dir, showWarnings = FALSE, recursive = TRUE)
  ct_ps_dir <- file.path(PSEUDO_DIR, ct)
  dir.create(ct_ps_dir, showWarnings = FALSE, recursive = TRUE)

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

  # ── Method 7: hdWGCNA ──
  cat(sprintf("  Running hdWGCNA...\n"))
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

  # ── Method 13: Pseudotime (Monocle3) ──
  cat(sprintf("  Running Pseudotime (Monocle3)...\n"))
  tryCatch({
    # Create CDS from Seurat
    expression_matrix <- expr
    cell_metadata <- meta
    gene_metadata <- data.frame(
      gene_short_name = rownames(expr),
      row.names = rownames(expr)
    )

    cds <- new_cell_data_set(
      expression_data = expression_matrix,
      cell_metadata = cell_metadata,
      gene_metadata = gene_metadata
    )

    # Preprocess
    cds <- preprocess_cds(cds, num_dim = 30)
    cds <- reduce_dimension(cds, preprocess_method = "PCA")
    cds <- cluster_cells(cds, resolution = 1e-3)

    # Learn graph
    cds <- learn_graph(cds)

    # Order cells (use root from Normal groups if available)
    root_cells <- colnames(cds)[colData(cds)$group_5way %in% c("Normal_Nasal", "Normal_Sinus")]
    if (length(root_cells) > 0) {
      cds <- order_cells(cds, root_cells = root_cells[1])
    } else {
      cds <- order_cells(cds)
    }

    # Save
    saveRDS(cds, file.path(ct_ps_dir, "monocle3_cds.rds"))

    # Extract pseudotime
    pt <- pseudotime(cds)
    write.csv(data.frame(cell = names(pt), pseudotime = pt),
              file.path(ct_ps_dir, "pseudotime.csv"), row.names = FALSE)

    # Top genes along pseudotime
    cat(sprintf("  Pseudotime: range [%.2f, %.2f]\n", min(pt, na.rm = TRUE), max(pt, na.rm = TRUE)))
  }, error = function(e) {
    cat(sprintf("  Pseudotime ERROR: %s\n", e$message))
  })

  # Clean up
  rm(expr, meta)
  gc()
}

cat(sprintf("\n✅ Methods 7 + 13 complete for %d cell types\n", length(cell_types)))
cat(sprintf("   hdWGCNA output: %s\n", HDWGCNA_DIR))
cat(sprintf("   Pseudotime output: %s\n", PSEUDO_DIR))
