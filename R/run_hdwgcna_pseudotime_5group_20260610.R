#!/usr/bin/env Rscript
#'
#' CRS 5-Group Comparison — Methods 7 (hdWGCNA) + 13 (Pseudotime)
#'
#' Uses the labeled epithelial h5ad as primary input. Requires:
#'   - Seurat v5, hdWGCNA, monocle3, slingshot
#'   - ~32GB RAM for epithelial data

args <- commandArgs(trailingOnly = TRUE)
lineage <- if (length(args) > 0) args[1] else "epithelial"

suppressPackageStartupMessages({
  library(Seurat)
  library(reticulate)
  library(dplyr)
})

use_condaenv("scvi_env", required = TRUE)
sc <- import("scanpy")

OUTDIR <- "/home/h2048/data/py/20260610/crs_5group_comparison/"

# ── Load disease h5ad ──
DISEASE_PATHS <- list(
  epithelial = "/home/h2048/data/py/0523/full_nocovid_20260523/epithelial_merge_schpl_v1_0_nocovid_20260523/epithelial_reference_plus_query_schpl_v1_0_nocovid_20260523.h5ad",
  bcell = "/home/h2048/data/py/0523/full_nocovid_20260523/bcell_merge_schpl_nocovid_20260523/bcell_reference_plus_query_schpl_v1_0_nocovid_20260523.h5ad",
  tnk = "/home/h2048/data/py/20260318/tcell_only_merged_pipeline_v2_3_filtered/tcell_merged_v2_3_results.h5ad",
  myeloid = "/home/h2048/data/py/20260308/myeloid_only_merged_pipeline_v2_1_filtered/myeloid_merged_v2_1_results.h5ad"
)

h5ad_path <- DISEASE_PATHS[[lineage]]
if (is.null(h5ad_path) || !file.exists(h5ad_path)) {
  stop(sprintf("h5ad not found for lineage: %s", lineage))
}

cat(sprintf("\n=== Method 7 (hdWGCNA) for %s ===\n", lineage))

# ── Load mapping ──
library(jsonlite)
mapping_path <- file.path(OUTDIR, "all_sample_group_mappings.json")
mapping <- fromJSON(mapping_path)[[lineage]]

cat(sprintf("Loading h5ad: %s\n", h5ad_path))
adata <- sc$read_h5ad(h5ad_path)

# Apply group labels from mapping
samples <- adata$obs[["sample"]]
group_labels <- rep("Uncertain", length(samples))
for (sname in names(mapping)) {
  group_labels[samples == sname] <- mapping[[sname]][["group"]]
}

# Subset to classified cells
valid_mask <- group_labels %in% c("Normal_Nasal", "Normal_Sinus", "CRS_Nasal", "CRS_Sinus", "Nasal_Polyp")
cat(sprintf("Classified cells: %d / %d\n", sum(valid_mask), length(valid_mask)))

# ── Convert to Seurat ──
cat("Converting to Seurat...\n")
adata_sub <- adata[valid_mask, ]
adata_sub$obs[["group_5way"]] <- group_labels[valid_mask]

# Get expression matrix
expr <- t(as.matrix(adata_sub$X))
colnames(expr) <- adata_sub$obs_names$values
rownames(expr) <- adata_sub$var_names$values

seurat_obj <- CreateSeuratObject(counts = expr, meta.data = as.data.frame(adata_sub$obs))
Idents(seurat_obj) <- "group_5way"

cat(sprintf("Seurat object: %d genes x %d cells\n", nrow(seurat_obj), ncol(seurat_obj)))

# ── hdWGCNA placeholder ──
# Full hdWGCNA pipeline requires metacell construction and module detection.
# This placeholder saves the prepared Seurat object for subsequent hdWGCNA runs.
saveRDS(seurat_obj, file.path(OUTDIR, sprintf("07_hdwgcna/%s_seurat_prepared.rds", lineage)))
cat(sprintf("✅ hdWGCNA prepared: %s\n", file.path(OUTDIR, sprintf("07_hdwgcna/%s_seurat_prepared.rds", lineage))))

# ── Method 13: Pseudotime ──
cat(sprintf("\n=== Method 13 (Pseudotime) for %s ===\n", lineage))

# For pseudotime, process per cell type at L3 level
if ("cell_type_L3" %in% colnames(seurat_obj@meta.data)) {
  l3_col <- "cell_type_L3"
} else if ("ann_level_3" %in% colnames(seurat_obj@meta.data)) {
  l3_col <- "ann_level_3"
} else {
  cat("No L3 column found, skipping pseudotime\n")
  quit(save = "no", status = 0)
}

cell_types <- unique(seurat_obj@meta.data[[l3_col]])
cell_types <- cell_types[!is.na(cell_types) & cell_types != "Unknown" & cell_types != "NA"]

cat(sprintf("Pseudotime for %d cell types\n", length(cell_types)))

pseudotime_dir <- file.path(OUTDIR, "13_pseudotime", lineage)
dir.create(pseudotime_dir, showWarnings = FALSE, recursive = TRUE)

for (ct in cell_types) {
  ct_safe <- gsub("[/ ]", "_", ct)
  ct_cells <- WhichCells(seurat_obj, cells = colnames(seurat_obj)[seurat_obj@meta.data[[l3_col]] == ct])

  if (length(ct_cells) < 100) next

  cat(sprintf("  %s: %d cells\n", ct_safe, length(ct_cells)))

  # Subset and run trajectory
  ct_seurat <- subset(seurat_obj, cells = ct_cells)

  # Basic processing
  ct_seurat <- NormalizeData(ct_seurat)
  ct_seurat <- FindVariableFeatures(ct_seurat, nfeatures = 2000)
  ct_seurat <- ScaleData(ct_seurat)
  ct_seurat <- RunPCA(ct_seurat)
  ct_seurat <- RunUMAP(ct_seurat, dims = 1:30)

  # Save trajectory-ready object
  saveRDS(ct_seurat, file.path(pseudotime_dir, sprintf("%s_trajectory_ready.rds", ct_safe)))
}

cat(sprintf("✅ Pseudotime prepared: %s\n", pseudotime_dir))
cat(sprintf("✅ Methods 7 + 13 placeholders complete for %s\n", lineage))
