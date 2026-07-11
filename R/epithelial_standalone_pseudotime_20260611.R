#!/usr/bin/env Rscript
# Epithelial standalone pseudotime (2026-06-11)
# Strategy: compact h5ad (4000 genes) + 30K max cells downsampling
suppressPackageStartupMessages({
  library(Seurat); library(SingleCellExperiment); library(slingshot)
  library(monocle3); library(Matrix); library(reticulate); library(pheatmap)
})
use_condaenv("bbknn_env", required = TRUE)
source("/home/h2048/script/R/stromal_smc_trajectory_interpret_helper_20260429.R")

sc <- import("scanpy")
H5AD_PATH <- "/home/h2048/data/R/0508/epithelial_tissue_comparison_v1_3_3_rm_leiden14_17_20260508/epithelial_tissue_comparison_final.h5ad"
BASE_DIR <- "/home/h2048/data/R/0610/cross_lineage_pseudotime_enhanced_20260610/epithelial"
dir.create(BASE_DIR, recursive = TRUE, showWarnings = FALSE)
MAX_CELLS <- 30000L
CLUSTER_COL <- "cell_type_L3"

elog <- function(...) cat(paste0("[", format(Sys.time(), "%H:%M:%S"), "] ", ..., "\n"))

# ---- Python-based import with downsampling (fast!) ----
import_subset <- function(path, tissue, max_cells = 30000L) {
  elog("Importing tissue=", tissue)
  tmp_h5ad <- file.path(tempdir(), paste0("epi_subset_", gsub(" ", "_", tissue), ".h5ad"))
  py_lines <- c(
    "import scanpy as sc", "import sys", "import numpy as np",
    paste0("adata = sc.read_h5ad(r'", path, "', backed='r')"),
    paste0("mask = adata.obs['tissue'] == r'", tissue, "'"),
    "n_cells = int(mask.sum())",
    paste0("print(f'Total cells: {n_cells}')"),
    paste0("if n_cells > ", max_cells, ":"),
    paste0("    print(f'Downsampling to ", max_cells, "...')"),
    "    tissue_idx = adata.obs_names[mask]",
    "    tissue_l3 = adata.obs['cell_type_L3'][mask]",
    "    sampled = []",
    "    for l3 in np.unique(tissue_l3):",
    "        l3_idx = tissue_idx[tissue_l3 == l3]",
    paste0("        n_keep = max(1, int(", max_cells, " * len(l3_idx) / n_cells))"),
    "        n_keep = min(n_keep, len(l3_idx))",
    "        sampled.extend(np.random.choice(l3_idx, size=n_keep, replace=False))",
    paste0("    if len(sampled) > ", max_cells, ":"),
    paste0("        sampled = list(np.random.choice(sampled, size=", max_cells, ", replace=False))"),
    "    adata_sub = adata[sampled].to_memory()",
    "    print(f'Downsampled: {adata_sub.n_obs} cells')",
    "else:",
    "    adata_sub = adata[mask].to_memory()",
    "if adata_sub.raw is not None:",
    "    adata_sub.X = adata_sub.raw.X",
    paste0("adata_sub.write_h5ad(r'", tmp_h5ad, "', compression='gzip')"),
    "print('Export done')"
  )
  py_file <- file.path(tempdir(), "epi_subset_export.py")
  writeLines(py_lines, con = py_file)
  system2("/home/h2048/miniconda3/envs/bbknn_env/bin/python", args = py_file, stdout = TRUE, stderr = TRUE)

  if (!file.exists(tmp_h5ad)) { cat("  ERROR: subset export failed\n"); return(NULL) }

  sc <- import("scanpy")
  adata_sub <- sc$read_h5ad(tmp_h5ad)
  # Sparse-aware import
  x_py <- adata_sub$X
  if (grepl("sparse", class(x_py)[1], ignore.case = TRUE)) {
    expr_mat <- tryCatch(reticulate::py_to_r(x_py), error = function(e) NULL)
    if (is.null(expr_mat) || !inherits(expr_mat, "dgCMatrix")) {
      expr_mat <- Matrix::t(Matrix::Matrix(as.matrix(x_py), sparse = TRUE))
    } else {
      expr_mat <- Matrix::t(expr_mat)
    }
  } else {
    expr_mat <- Matrix::t(Matrix::Matrix(as.matrix(x_py), sparse = TRUE))
  }
  gene_names <- as.character(adata_sub$var_names$values)
  cell_names <- as.character(adata_sub$obs_names$values)
  rownames(expr_mat) <- gene_names
  colnames(expr_mat) <- cell_names
  seu <- CreateSeuratObject(counts = expr_mat, assay = "RNA", meta.data = as.data.frame(adata_sub$obs))
  seu <- NormalizeData(seu); seu <- FindVariableFeatures(seu, nfeatures = 2000)
  unlink(tmp_h5ad); unlink(py_file)
  cat("  Loaded:", ncol(seu), "cells,", nrow(seu), "genes\n")
  return(seu)
}

# ---- Slingshot with NA fallback ----
run_sling <- function(seu, tissue_dir) {
  elog("Slingshot...")
  pt_path <- file.path(tissue_dir, "slingshot", "slingshot_pseudotime.tsv")
  if (file.exists(pt_path)) {
    return(list(status = "reused", pseudotime_table = read.delim(pt_path, sep = "\t", stringsAsFactors = FALSE)))
  }
  dir.create(dirname(pt_path), recursive = TRUE, showWarnings = FALSE)
  res <- tryCatch({
    smcti_run_slingshot_analysis(seurat_obj = seu, assay_name = "RNA", reduction_name = "umap",
      cluster_col = CLUSTER_COL, start_cluster = NULL, end_clusters = NULL,
      meta_cols = intersect(c("tissue", "sample"), colnames(seu@meta.data)), weight_threshold = 0.5)
  }, error = function(e) {
    if (grepl("adjacency.*NA|NA.*adjacency", conditionMessage(e), ignore.case = TRUE)) {
      cat("  NA adjacency - retrying with Euclidean...\n")
      return(tryCatch({
        cl <- factor(as.character(seu@meta.data[[CLUSTER_COL]]))
        sce <- as.SingleCellExperiment(seu, assay = "RNA")
        SingleCellExperiment::reducedDim(sce, "TRAJECTORY") <- Embeddings(seu, "umap")[colnames(seu), , drop = FALSE]
        SummarizedExperiment::colData(sce)[[CLUSTER_COL]] <- cl
        sce <- slingshot::slingshot(sce, clusterLabels = CLUSTER_COL, reducedDim = "TRAJECTORY", dist.method = "simple")
        pt_mat <- as.matrix(slingshot::slingPseudotime(sce))
        wt_mat <- as.matrix(slingshot::slingCurveWeights(sce))
        lineages <- slingshot::slingLineages(sce)
        pt_tbl <- data.frame(cell_id = colnames(seu), seu@meta.data, stringsAsFactors = FALSE)
        for (ln in colnames(pt_mat)) {
          pt_tbl[[paste0(ln, "_pseudotime")]] <- pt_mat[, ln]
          pt_tbl[[paste0(ln, "_curve_weight")]] <- wt_mat[, ln]
        }
        ls <- do.call(rbind, lapply(seq_along(lineages), function(i) data.frame(
          lineage_id = names(lineages)[i], lineage_path = paste(as.character(lineages[[i]]), collapse = " -> "), stringsAsFactors = FALSE)))
        list(status = "ok", sce = sce, pseudotime_table = pt_tbl, lineage_summary = ls, pseudotime_mat = pt_mat, curve_weight_mat = wt_mat, lineages = lineages)
      }, error = function(e2) list(status = "error", error = conditionMessage(e2))))
    }
    return(list(status = "error", error = conditionMessage(e)))
  })
  if (identical(res$status, "error")) { cat("  ERROR:", res$error, "\n"); return(res) }
  utils::write.table(res$pseudotime_table, pt_path, sep = "\t", quote = FALSE, row.names = FALSE)
  utils::write.table(res$lineage_summary, file.path(dirname(pt_path), "slingshot_lineage_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  saveRDS(res$sce, file.path(dirname(pt_path), "slingshot_sce.rds"))
  cat("  Lineages:", nrow(res$lineage_summary), "\n"); return(res)
}

# ---- Monocle3 ----
run_m3 <- function(seu, tissue_dir) {
  elog("Monocle3...")
  pt_path <- file.path(tissue_dir, "monocle3", "monocle3_pseudotime.tsv")
  if (file.exists(pt_path)) {
    return(list(status = "reused", pseudotime_table = read.delim(pt_path, sep = "\t", stringsAsFactors = FALSE)))
  }
  dir.create(dirname(pt_path), recursive = TRUE, showWarnings = FALSE)
  res <- tryCatch({
    library(monocle3)
    var_genes <- VariableFeatures(seu)
    if (length(var_genes) < 500) var_genes <- head(rownames(seu), 2000)
    expr_mat <- GetAssayData(seu, assay = "RNA", layer = "counts")[var_genes, , drop = FALSE]
    cds <- new_cell_data_set(expr_mat, cell_metadata = seu@meta.data,
      gene_metadata = data.frame(gene_short_name = var_genes, row.names = var_genes, stringsAsFactors = FALSE))
    if ("umap" %in% names(seu@reductions)) {
      SingleCellExperiment::reducedDims(cds)[["UMAP"]] <- Embeddings(seu, "umap")
    } else {
      cds <- preprocess_cds(cds, num_dim = 30); cds <- reduce_dimension(cds, reduction_method = "UMAP")
    }
    cds <- cluster_cells(cds, reduction_method = "UMAP")
    cds <- learn_graph(cds, use_partition = TRUE)
    root_cells <- rownames(SingleCellExperiment::reducedDims(cds)[["UMAP"]])[which.min(SingleCellExperiment::reducedDims(cds)[["UMAP"]][, 1])]
    cds <- order_cells(cds, root_cells = root_cells)
    pt_vec <- pseudotime(cds)
    pt_tbl <- data.frame(cell_id = names(pt_vec), pseudotime = as.numeric(pt_vec),
      cluster_label = as.character(seu@meta.data[names(pt_vec), CLUSTER_COL]), stringsAsFactors = FALSE)
    utils::write.table(pt_tbl, pt_path, sep = "\t", quote = FALSE, row.names = FALSE)
    saveRDS(cds, file.path(dirname(pt_path), "monocle3_cds.rds"))
    cat("  Done:", sum(is.finite(pt_vec)), "cells with pseudotime\n")
    list(status = "ok", pseudotime_table = pt_tbl)
  }, error = function(e) { cat("  ERROR:", conditionMessage(e), "\n"); list(status = "error", error = conditionMessage(e)) })
  return(res)
}

# ---- Dynamic gene selection (matrix-based Spearman) ----
select_genes <- function(seu, pt_tbl, n = 30) {
  pt_cols <- grep("_pseudotime$", colnames(pt_tbl), value = TRUE)
  if (length(pt_cols) == 0) return(head(VariableFeatures(seu), n))
  primary_pt <- pt_cols[1]
  expr <- GetAssayData(seu, assay = "RNA", layer = "data")
  valid <- rownames(expr)[!grepl("^(IG[HKL]|MT-|MTRNR|RP[SL]|ENSG|AC\\d|AL\\d|LINC|MIR|SNOR)", rownames(expr))]
  cells_use <- intersect(pt_tbl$cell_id, colnames(expr))
  cells_use <- cells_use[!is.na(pt_tbl[match(cells_use, pt_tbl$cell_id), primary_pt])]
  if (length(cells_use) < 50) return(head(VariableFeatures(seu), n))
  pt_vals <- as.numeric(pt_tbl[match(cells_use, pt_tbl$cell_id), primary_pt])
  gene_frac <- Matrix::rowSums(expr[valid, cells_use] > 0) / length(cells_use)
  genes_sample <- valid[gene_frac >= 0.1]
  if (length(genes_sample) > 5000) genes_sample <- sample(genes_sample, 5000)
  if (length(genes_sample) < 10) return(head(VariableFeatures(seu), n))
  expr_sub <- as.matrix(expr[genes_sample, cells_use, drop = FALSE])
  pt_r <- rank(pt_vals, ties.method = "average")
  gene_r <- t(apply(expr_sub, 1, function(x) rank(x, ties.method = "average")))
  pt_c <- pt_r - mean(pt_r); gene_c <- gene_r - rowMeans(gene_r)
  cors <- as.numeric((gene_c %*% pt_c) / (sqrt(rowSums(gene_c^2)) * sqrt(sum(pt_c^2))))
  names(cors) <- rownames(gene_c); cors[is.na(cors)] <- 0
  top <- names(sort(abs(cors), decreasing = TRUE))[1:min(n, sum(abs(cors) > 0.1))]
  if (length(top) == 0) top <- head(VariableFeatures(seu), n)
  cat("  Selected", length(top), "dynamic genes\n"); return(top)
}

# ---- Gene trends ----
gene_trend <- function(seu, pt_tbl, method, tissue_dir, genes) {
  if (!exists("smcti_write_gene_pseudotime_trend_bundle", mode = "function")) {
    cat("  GeneTrend[", method, "]: helper not available\n", sep = ""); return(NULL)
  }
  elog("GeneTrend[", method, "]...")
  tryCatch({
    smcti_write_gene_pseudotime_trend_bundle(
      seurat_obj = seu, pseudotime_table = pt_tbl,
      output_dir = file.path(tissue_dir, method, "gene_trends"),
      assay_name = "RNA", method_name = method, gene_panel = genes,
      cluster_col = CLUSTER_COL, phenotype_col = "tissue", max_genes = length(genes))
  }, error = function(e) cat("  ERROR:", conditionMessage(e), "\n"))
}

# ---- Gene×pseudotime heatmap ----
gene_heatmap <- function(seu, pt_tbl, genes, out_path, title) {
  pt_cols <- grep("_pseudotime$", colnames(pt_tbl), value = TRUE)
  if (length(pt_cols) == 0) return(invisible(NULL))
  primary_pt <- pt_cols[1]
  cells_ordered <- pt_tbl$cell_id[order(as.numeric(pt_tbl[[primary_pt]]), na.last = NA)]
  cells_ordered <- intersect(cells_ordered, colnames(seu))
  if (length(cells_ordered) < 20) return(invisible(NULL))
  genes_use <- intersect(genes, rownames(seu))
  if (length(genes_use) < 3) return(invisible(NULL))
  expr <- GetAssayData(seu, assay = "RNA", layer = "data")[genes_use, cells_ordered, drop = FALSE]
  n_bins <- min(200, length(cells_ordered))
  bin_size <- max(1, floor(length(cells_ordered) / n_bins))
  bin_starts <- seq(1, length(cells_ordered), by = bin_size)
  binned <- matrix(NA, length(genes_use), length(bin_starts))
  rownames(binned) <- genes_use
  for (i in seq_along(bin_starts)) {
    idx <- bin_starts[i]:min(bin_starts[i] + bin_size - 1, length(cells_ordered))
    binned[, i] <- Matrix::rowMeans(expr[, idx, drop = FALSE])
  }
  binned_z <- t(scale(t(binned))); binned_z[is.na(binned_z)] <- 0
  pdf(out_path, width = 12, height = max(6, length(genes_use) * 0.25))
  pheatmap::pheatmap(binned_z, cluster_rows = TRUE, cluster_cols = FALSE,
    show_colnames = FALSE, main = title,
    color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
    fontsize_row = 8, border_color = NA)
  dev.off()
  cat("  Heatmap saved\n"); invisible(out_path)
}

# ======== MAIN ========
tissues <- c("lung parenchyma", "nose", "sinus", "respiratory airway")
run_log <- data.frame(lineage = "epithelial", tissue = tissues, n_cells = NA_integer_,
  Slingshot = NA_character_, Monocle3 = NA_character_, n_genes = NA_integer_, stringsAsFactors = FALSE)

for (ti in seq_along(tissues)) {
  tissue_name <- tissues[ti]
  tissue_safe <- gsub(" ", "_", tissue_name)
  cat("\n=== Epithelial /", tissue_name, "===\n")
  seu <- import_subset(H5AD_PATH, tissue_name, MAX_CELLS)
  run_log$n_cells[ti] <- ncol(seu)
  seu <- ScaleData(seu, verbose = FALSE)
  seu <- RunPCA(seu, npcs = min(30, ncol(seu) - 1), verbose = FALSE)
  seu <- RunUMAP(seu, dims = 1:min(30, ncol(Embeddings(seu, "pca"))), verbose = FALSE)
  tissue_dir <- file.path(BASE_DIR, tissue_safe)
  sling_res <- run_sling(seu, tissue_dir)
  run_log$Slingshot[ti] <- if (identical(sling_res$status, "ok") || identical(sling_res$status, "reused")) "ok" else sling_res$status
  m3_res <- run_m3(seu, tissue_dir)
  run_log$Monocle3[ti] <- if (identical(m3_res$status, "ok") || identical(m3_res$status, "reused")) "ok" else m3_res$status
  top_genes <- if (!is.null(sling_res$pseudotime_table)) select_genes(seu, sling_res$pseudotime_table, 30) else head(VariableFeatures(seu), 30)
  run_log$n_genes[ti] <- length(top_genes)
  if (!is.null(sling_res$pseudotime_table)) gene_trend(seu, sling_res$pseudotime_table, "Slingshot", tissue_dir, top_genes)
  if (!is.null(m3_res$pseudotime_table)) gene_trend(seu, m3_res$pseudotime_table, "Monocle3", tissue_dir, top_genes)
  if (!is.null(sling_res$pseudotime_table) && length(top_genes) >= 3) {
    td <- file.path(tissue_dir, "gene_trends"); dir.create(td, recursive = TRUE, showWarnings = FALSE)
    gene_heatmap(seu, sling_res$pseudotime_table, top_genes, file.path(td, "gene_pseudotime_heatmap.pdf"), paste("Epithelial", tissue_name))
  }
  rm(seu); gc()
  cat("COMPLETED: epithelial /", tissue_name, "\n")
}

utils::write.table(run_log, file.path(BASE_DIR, "pipeline_run_log_epithelial.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\n=== EPITHELIAL COMPLETE ===\n")
cat("Slingshot:", sum(run_log$Slingshot == "ok", na.rm = TRUE), "/ 4\n")
cat("Monocle3:", sum(run_log$Monocle3 == "ok", na.rm = TRUE), "/ 4\n")
