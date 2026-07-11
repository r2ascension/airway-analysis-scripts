#!/usr/bin/env Rscript
# ==============================================================================
# Cell Proportion Calculator — donor_lung + biopsy only (2026-06-14)
# 
# One-shot script: reads healthy main lineage h5ad, filters to
# tissue_sampling_method ∈ {donor_lung, biopsy}, computes cell proportions,
# writes CSV tables and per-lineage stacked-bar PDFs.
#
# No external file dependencies. No setwd() to Windows paths.
# ==============================================================================

library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)
library(Matrix)

# ── Config ──────────────────────────────────────────────────────────────────

OUTPUT_DIR  <- "/home/h2048/data/R/20260614/tissue_filter/cell_proportions"
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

TISSUE_KEEP <- c("donor_lung", "biopsy")

# ── Healthy main h5ad paths (from H5AD_HEALTHY_DISEASE_PATH_SUMMARY_20260531.md)
LINEAGE_PATHS <- list(
  B_cell      = "/home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/bcell_tissue_comparison_final_fullgene.h5ad",
  TNK         = "/home/h2048/data/R/0508/tnk_tissue_comparison_v2_6_4_rm_choir23_28_31_41_ofa41_66_20260508/tnk_tissue_comparison_final_fullgene.h5ad",
  Myeloid     = "/home/h2048/data/R/0416/myeloid_tissue_comparison_v1_2_3_20260416/myeloid_tissue_comparison_final_fullgene.h5ad",
  Epithelial  = "/home/h2048/data/py/20260531/main_lineage_h5ad_cleanup_20260531/epithelial/epithelial_tissue_comparison_final_fullgene_cleaned_l3refined_20260531.h5ad",
  Stromal_Endothelial = "/home/h2048/data/R/0508/stromal_endothelial_tissue_comparison_v1_1_2_rm_choir6_52_20260508/stromal_endothelial_tissue_comparison_final_fullgene.h5ad",
  Stromal_Fibroblast  = "/home/h2048/data/R/0414/stromal_fibroblast_tissue_comparison_v1_1_1_rm_choir_20260414/stromal_fibroblast_tissue_comparison_final_fullgene.h5ad",
  Stromal_SMC         = "/home/h2048/data/R/0414/stromal_smc_tissue_comparison_v1_1_1_neuronlike_20260414/stromal_smc_tissue_comparison_final_fullgene.h5ad"
)

# Canonical annotation columns (prefer L3, fallback L2)
LABEL_COLS <- c("cell_type_L3", "cell_type_L2")

# ── Helpers ─────────────────────────────────────────────────────────────────

compute_proportions <- function(meta, lineage_name) {
  # meta: data.frame with at minimum: tissue, tissue_sampling_method, and a CT column
  # Find the best annotation column
  ct_col <- intersect(LABEL_COLS, colnames(meta))[1]
  if (is.na(ct_col)) {
    message(sprintf("  [%s] WARN: no canonical CT column found. Available: %s",
                    lineage_name, paste(colnames(meta), collapse=", ")))
    ct_col <- grep("cell_type|celltype|CellType|Annotation", colnames(meta),
                   value = TRUE, ignore.case = TRUE)[1]
    if (is.na(ct_col)) {
      message(sprintf("  [%s] SKIP: no cell-type column at all.", lineage_name))
      return(NULL)
    }
  }
  message(sprintf("  [%s] Using CT column: %s", lineage_name, ct_col))
  
  # Filter
  n0 <- nrow(meta)
  meta <- meta[meta$tissue_sampling_method %in% TISSUE_KEEP, ]
  n1 <- nrow(meta)
  message(sprintf("  [%s] Tissue filter: %d → %d cells", lineage_name, n0, n1))
  
  if (n1 == 0) return(NULL)
  
  # Overall proportions
  ct_counts <- sort(table(meta[[ct_col]]), decreasing = TRUE)
  overall <- data.frame(
    lineage       = lineage_name,
    cell_type     = names(ct_counts),
    n_cells       = as.integer(ct_counts),
    pct_total     = round(100 * as.numeric(ct_counts) / n1, 2),
    row.names     = NULL,
    stringsAsFactors = FALSE
  )
  
  # Proportions by tissue
  tissue_col <- "tissue"
  if (!tissue_col %in% colnames(meta)) tissue_col <- "tissue_type"
  by_tissue <- NULL
  
  if (tissue_col %in% colnames(meta)) {
    tissues <- sort(unique(meta[[tissue_col]]))
    for (t in tissues) {
      mt <- meta[meta[[tissue_col]] == t, ]
      nt <- nrow(mt)
      if (nt < 10) next
      ct_t <- table(mt[[ct_col]])
      part <- data.frame(
        lineage       = lineage_name,
        tissue        = t,
        cell_type     = names(ct_t),
        n_cells       = as.integer(ct_t),
        pct_in_tissue = round(100 * as.numeric(ct_t) / nt, 2),
        row.names     = NULL,
        stringsAsFactors = FALSE
      )
      by_tissue <- rbind(by_tissue, part)
    }
  }
  
  list(overall = overall, by_tissue = by_tissue, ct_col = ct_col, n_cells = n1, meta = meta)
}

plot_proportions <- function(result, lineage_name) {
  if (is.null(result) || nrow(result$overall) == 0) return(NULL)
  
  # Overall bar
  ov <- result$overall
  ov <- ov[order(ov$pct_total, decreasing = TRUE), ]
  ov$cell_type <- factor(ov$cell_type, levels = ov$cell_type)
  
  p1 <- ggplot(head(ov, 20), aes(x = cell_type, y = pct_total)) +
    geom_col(fill = "steelblue") +
    labs(title = paste0(lineage_name, " — Cell Type Proportions"),
         subtitle = paste0("N = ", result$n_cells, " cells (donor_lung + biopsy)"),
         x = "", y = "% of cells") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
  
  # By tissue stacked bar
  p2 <- NULL
  if (!is.null(result$by_tissue) && nrow(result$by_tissue) > 0) {
    bt <- result$by_tissue
    # Keep top 15 CTs
    top_ct <- names(sort(table(bt$cell_type), decreasing = TRUE))[1:15]
    bt <- bt[bt$cell_type %in% top_ct, ]
    
    p2 <- ggplot(bt, aes(x = tissue, y = pct_in_tissue, fill = cell_type)) +
      geom_col(position = "fill") +
      scale_y_continuous(labels = scales::percent) +
      labs(title = paste0(lineage_name, " — Proportions by Tissue"),
           x = "", y = "Proportion") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 30, hjust = 1),
            legend.text = element_text(size = 7))
  }
  
  list(p_overall = p1, p_by_tissue = p2)
}

# ── Main ────────────────────────────────────────────────────────────────────

all_overall   <- list()
all_by_tissue <- list()
plots_list    <- list()

for (nm in names(LINEAGE_PATHS)) {
  fpath <- LINEAGE_PATHS[[nm]]
  message(sprintf("\n══════════════════ %s ══════════════════", nm))
  
  if (!file.exists(fpath)) {
    message(sprintf("  [%s] SKIP: file not found: %s", nm, fpath))
    next
  }
  
  # Load (Seurat v5 → ReadH5AD; fallback to h5ad via reticulate if needed)
  tryCatch({
    seurat_obj <- LoadH5Seurat(fpath, assays = "RNA")
    meta <- seurat_obj@meta.data
  }, error = function(e) {
    message(sprintf("  [%s] LoadH5Seurat failed: %s", nm, e$message))
    message(sprintf("  [%s] Trying ReadH5AD...", nm))
    tryCatch({
      seurat_obj <- ReadH5AD(fpath)
      meta <- seurat_obj@meta.data
    }, error = function(e2) {
      message(sprintf("  [%s] ReadH5AD also failed: %s", nm, e2$message))
      return(NULL)
    })
  })
  
  if (!exists("meta") || is.null(meta) || nrow(meta) == 0) next
  
  # Check tissue_sampling_method
  if (!"tissue_sampling_method" %in% colnames(meta)) {
    message(sprintf("  [%s] WARN: no 'tissue_sampling_method' column. Available tissue cols: %s",
                    nm, paste(grep("tissue", colnames(meta), value=TRUE, ignore.case=TRUE), collapse=", ")))
    # Try to infer: if only tissue=lung/lung parenchyma → donor_lung; nose/sinus → biopsy
    if ("tissue" %in% colnames(meta)) {
      message(sprintf("  [%s] Inferring tissue_sampling_method from 'tissue' col...", nm))
      meta$tissue_sampling_method <- ifelse(
        meta$tissue %in% c("lung", "lung parenchyma", "respiratory airway"),
        "donor_lung", "biopsy"
      )
      message(sprintf("  [%s] Inferred: %s", nm, paste(names(table(meta$tissue_sampling_method)), collapse=", ")))
    } else {
      message(sprintf("  [%s] SKIP: cannot determine sampling method", nm))
      next
    }
  }
  
  result <- compute_proportions(meta, nm)
  if (is.null(result)) next
  
  all_overall[[nm]]   <- result$overall
  if (!is.null(result$by_tissue)) all_by_tissue[[nm]] <- result$by_tissue
  
  # Generate plots
  pl <- plot_proportions(result, nm)
  if (!is.null(pl)) {
    # Save
    pdf_file <- file.path(OUTPUT_DIR, paste0("cell_proportions_", tolower(gsub("_", "", nm)), ".pdf"))
    pdf(pdf_file, width = 12, height = 7)
    if (!is.null(pl$p_overall)) print(pl$p_overall)
    if (!is.null(pl$p_by_tissue)) print(pl$p_by_tissue)
    dev.off()
    message(sprintf("  [%s] ✓ PDF saved: %s", nm, basename(pdf_file)))
  }
  
  rm(seurat_obj, meta)
  gc()
}

# ── Write combined CSV ──────────────────────────────────────────────────────

if (length(all_overall) > 0) {
  combined_overall <- do.call(rbind, all_overall)
  write.csv(combined_overall,
            file.path(OUTPUT_DIR, "cell_proportions_all_lineages_overall.csv"),
            row.names = FALSE)
  message(sprintf("\n✓ Overall proportions CSV: %d rows", nrow(combined_overall)))
}

if (length(all_by_tissue) > 0) {
  combined_by_tissue <- do.call(rbind, all_by_tissue)
  write.csv(combined_by_tissue,
            file.path(OUTPUT_DIR, "cell_proportions_all_lineages_by_tissue.csv"),
            row.names = FALSE)
  message(sprintf("✓ By-tissue proportions CSV: %d rows", nrow(combined_by_tissue)))
}

# ── Summary table ───────────────────────────────────────────────────────────

message("\n══════════════════ SUMMARY ══════════════════")
for (nm in names(LINEAGE_PATHS)) {
  if (nm %in% names(all_overall)) {
    n <- sum(all_overall[[nm]]$n_cells)
    message(sprintf("  %-25s: %6d cells, %2d cell types", nm, n, nrow(all_overall[[nm]])))
  } else {
    message(sprintf("  %-25s: SKIPPED", nm))
  }
}

message(sprintf("\nDone. Output: %s", OUTPUT_DIR))
