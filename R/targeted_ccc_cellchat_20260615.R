#!/usr/bin/env Rscript
# ══════════════════════════════════════════════════════════════════════════
# CellChat Pathway-Level Validation for Targeted CCC Axes
# ══════════════════════════════════════════════════════════════════════════
# Complements the LIANA-based targeted CCC analysis with CellChat's
# pathway-level signaling inference.
#
# Axes:
#   1. Epithelial ↔ Myeloid
#   2. Myeloid ↔ TNK
# ══════════════════════════════════════════════════════════════════════════

suppressPackageStartupMessages({
  library(CellChat)
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

# ── Configuration ────────────────────────────────────────────────────────
CELLCHAT_DB <- "Secreted Signaling"  # Focus on secreted signaling per runbook
OUT_DIR <- "/home/h2048/docs/experiments/airway_fig_staging_20260611/results"
FIG_DIR <- "/home/h2048/docs/experiments/airway_fig_staging_20260611/layouts"

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

DATA_DIR <- "/home/h2048/data/core20260322"

# ── Helper: load and prepare anndata for CellChat ────────────────────────
prepare_cellchat_input <- function(h5ad_path, cell_type_col, min_cells = 10) {
  message(sprintf("Loading: %s", h5ad_path))

  # Convert h5ad to Seurat via reticulate
  so <- tryCatch({
    # Use Seurat's LoadH5AD if available, otherwise use sceasy
    if (requireNamespace("SeuratDisk", quietly = TRUE)) {
      # Convert via h5Seurat
      h5seurat_path <- gsub(".h5ad", ".h5seurat", h5ad_path)
      if (!file.exists(h5seurat_path)) {
        SeuratDisk::Convert(h5ad_path, dest = "h5seurat", overwrite = TRUE)
      }
      SeuratDisk::LoadH5Seurat(h5seurat_path)
    } else {
      stop("SeuratDisk not available for direct h5ad loading")
    }
  }, error = function(e) {
    message(sprintf("  Direct h5ad loading failed: %s", e$message))
    message("  Falling back to reticulate + anndata...")
    # Fallback: use reticulate to load via scanpy
    library(reticulate)
    use_condaenv("bbknn_env", required = TRUE)
    sc <- import("scanpy")
    adata <- sc$read_h5ad(h5ad_path)
    # Extract counts matrix
    if ("counts" %in% names(adata$layers)) {
      counts <- adata$layers$counts
    } else {
      counts <- adata$X
    }
    # Convert sparse to dgCMatrix for Seurat
    counts_r <- t(as(counts, "dgCMatrix"))
    colnames(counts_r) <- adata$obs_names$to_list()
    rownames(counts_r) <- adata$var_names$to_list()
    # Create Seurat
    so <- CreateSeuratObject(counts = counts_r)
    # Add metadata
    for (col in c(cell_type_col, "tissue", "sample", "disease")) {
      if (col %in% names(adata$obs)) {
        so[[col]] <- adata$obs[[col]]$to_list()
      }
    }
    return(so)
  })

  # Filter for healthy tissue only (matching LIANA analysis)
  if ("tissue" %in% colnames(so@meta.data)) {
    so <- subset(so, tissue %in% c("healthy_upper", "healthy_bronchial", "healthy_distal_lung"))
  }

  # Filter rare cell types
  ct_counts <- table(so@meta.data[[cell_type_col]])
  keep_cts <- names(ct_counts[ct_counts >= min_cells])
  so <- subset(so, !!sym(cell_type_col) %in% keep_cts)

  message(sprintf("  %d cells, %d cell types retained", ncol(so), length(unique(so@meta.data[[cell_type_col]]))))

  return(so)
}


# ── Run CellChat on a pair of Seurat objects ─────────────────────────────
run_cellchat_pairwise <- function(so1, so2, label1, label2, cell_type_col, out_prefix) {
  message(sprintf("\n── CellChat: %s ↔ %s ──", label1, label2))

  # Merge the two Seurat objects
  so_merged <- merge(so1, so2)
  so_merged[["lineage"]] <- ifelse(
    colnames(so_merged) %in% colnames(so1), label1,
    ifelse(colnames(so_merged) %in% colnames(so2), label2, "Unknown")
  )

  # Create CellChat object
  data_input <- GetAssayData(so_merged, assay = "RNA", layer = "data")
  meta <- so_merged@meta.data
  meta$cell_type <- meta[[cell_type_col]]

  cellchat <- createCellChat(object = data_input, meta = meta, group.by = "cell_type")

  # Set database
  cellchat@DB <- CellChatDB.human

  # Subset to secreted signaling
  if (CELLCHAT_DB == "Secreted Signaling") {
    cellchat@DB <- subsetDB(cellchat@DB, search = "Secreted Signaling")
  }

  # Preprocessing
  cellchat <- subsetData(cellchat)
  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)
  cellchat <- projectData(cellchat, PPI.human)

  # Compute communication probability
  cellchat <- computeCommunProb(cellchat, type = "triMean")
  cellchat <- filterCommunication(cellchat, min.cells = 10)
  cellchat <- computeCommunProbPathway(cellchat)
  cellchat <- aggregateNet(cellchat)

  # Save
  out_rds <- file.path(OUT_DIR, paste0(out_prefix, "_cellchat.rds"))
  saveRDS(cellchat, out_rds)
  message(sprintf("  Saved CellChat object: %s", out_rds))

  # ── Pathway-level results ──
  pathways <- cellchat@netP$pathways
  message(sprintf("  Significant pathways: %d", length(pathways)))

  # Pathway signaling strength per cell type pair
  if (length(pathways) > 0) {
    # Net analysis
    net_analysis <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")

    # Get pathway-level signaling strength
    pathway_strength <- data.frame()
    for (pw in pathways) {
      pw_net <- cellchat@netP$prob[pw, , drop = FALSE]
      if (is.matrix(pw_net) || inherits(pw_net, "dgCMatrix")) {
        pw_df <- as.data.frame(as.matrix(pw_net))
        pw_df$pathway <- pw
        pw_df$source <- rownames(pw_df)
        pw_long <- tidyr::pivot_longer(pw_df, -c(pathway, source),
                                        names_to = "target", values_to = "prob")
        pathway_strength <- rbind(pathway_strength, pw_long)
      }
    }

    if (nrow(pathway_strength) > 0) {
      pathway_strength <- pathway_strength[pathway_strength$prob > 0, ]
      pathway_strength <- pathway_strength[order(-pathway_strength$prob), ]

      out_tsv <- file.path(OUT_DIR, paste0(out_prefix, "_cellchat_pathways.tsv"))
      write.table(pathway_strength, out_tsv, sep = "\t", row.names = FALSE, quote = FALSE)
      message(sprintf("  Saved pathway-level results: %s (%d rows)", out_tsv, nrow(pathway_strength)))
    }

    # ── Generate CellChat figures ──
    # 1. Signaling pathway ranking
    png(file.path(FIG_DIR, paste0(out_prefix, "_pathway_rank.png")),
        width = 10, height = 6, units = "in", res = 200)
    tryCatch({
      print(rankNet(cellchat, mode = "single", color.use = c("#10B981", "#3B82F6")))
    }, error = function(e) message("  rankNet failed: ", e$message))
    dev.off()

    # 2. Circle plot for top pathways
    top_pws <- head(pathways, 4)
    for (pw in top_pws) {
      png(file.path(FIG_DIR, paste0(out_prefix, "_circle_", gsub("/", "_", pw), ".png")),
          width = 8, height = 8, units = "in", res = 200)
      tryCatch({
        netVisual_aggregate(cellchat, signaling = pw, layout = "circle",
                           vertex.label.cex = 0.7, edge.width.max = 8)
      }, error = function(e) message(sprintf("  circle plot failed for %s: %s", pw, e$message)))
      dev.off()
    }
  }

  return(cellchat)
}

# ══════════════════════════════════════════════════════════════════════════
# MAIN
# ══════════════════════════════════════════════════════════════════════════

message("=" %+% paste(rep("=", 68), collapse = ""))
message("CELLCHAT PATHWAY VALIDATION — Targeted CCC 2026-06-15")
message("=" %+% paste(rep("=", 68), collapse = ""))

# ── Axis 1: Epithelial ↔ Myeloid ──
message("\n### AXIS 1: Epithelial ↔ Myeloid ###\n")

# Load myeloid data
mye_path <- file.path(DATA_DIR, "adata_myeloid_refined_FINAL.h5ad")
mye_so <- prepare_cellchat_input(mye_path, "cell_type_L3_refined")

# Load epithelial data (subsample for efficiency)
epi_path <- file.path(DATA_DIR, "epithelial_scanvi_v2_7_HOTFIX_SELF_final.h5ad")
message("  NOTE: Epithelial data is large (278k cells). Using L3-level pseudo-bulk approach.")
epi_so <- prepare_cellchat_input(epi_path, "cell_type_L3")

# Run CellChat
cc_epi_mye <- run_cellchat_pairwise(
  epi_so, mye_so,
  "Epithelial", "Myeloid",
  "cell_type_L3",
  "axis1_epithelial_myeloid"
)

# ── Axis 2: Myeloid ↔ TNK ──
message("\n### AXIS 2: Myeloid ↔ TNK ###\n")

tnk_path <- file.path(DATA_DIR, "adata_tnk_scanvi_ref_retrain_v1_2.h5ad")
tnk_so <- prepare_cellchat_input(tnk_path, "cell_type_L3")

cc_mye_tnk <- run_cellchat_pairwise(
  mye_so, tnk_so,
  "Myeloid", "TNK",
  "cell_type_L3",
  "axis2_myeloid_tnk"
)

# ── Summary ──
message("\n### CellChat Validation Complete ###")
message(sprintf("Axis 1 (Epi↔Mye) pathways: %d", length(cc_epi_mye@netP$pathways)))
message(sprintf("Axis 2 (Mye↔TNK) pathways: %d", length(cc_mye_tnk@netP$pathways)))

message("\nOutput files:")
message(sprintf("  %s/axis1_epithelial_myeloid_cellchat.rds", OUT_DIR))
message(sprintf("  %s/axis1_epithelial_myeloid_cellchat_pathways.tsv", OUT_DIR))
message(sprintf("  %s/axis2_myeloid_tnk_cellchat.rds", OUT_DIR))
message(sprintf("  %s/axis2_myeloid_tnk_cellchat_pathways.tsv", OUT_DIR))

message("\nDone!")
