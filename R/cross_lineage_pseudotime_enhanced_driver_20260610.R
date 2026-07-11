#!/usr/bin/env Rscript
# ==============================================================================
# Cross-Lineage ENHANCED Pseudotime Driver (2026-06-10)
# ==============================================================================
# Multi-method trajectory inference per L1 lineage × tissue type.
# Methods: Slingshot (with NA fallback), Monocle3, Monocle2, TSCAN, SCORPIUS,
#          CytoTRACE2, DPT, PHATE, Palantir, VIA, CellRank
# Each method → gene×pseudotime trends → cross-method comparison.
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SingleCellExperiment)
  library(slingshot)
  library(Matrix)
  library(reticulate)
})

# ── Python env ───────────────────────────────────────────────────────────────
tryCatch({
  use_condaenv("bbknn_env", required = TRUE)
  cat("[driver] conda env: bbknn_env\n")
}, error = function(e) {
  cat("[driver] WARNING: ", conditionMessage(e), "\n")
})

# ── Source helpers ───────────────────────────────────────────────────────────
HELPERS <- list(
  trajectory_interpret = "/home/h2048/script/R/stromal_smc_trajectory_interpret_helper_20260429.R",
  branch_helper         = "/home/h2048/script/R/trajectory_branch_helper_20260428_v1.R",
  first_tier            = "/home/h2048/script/R/smc_anno_first_tier_trajectory_methods_20260508.R",
  trade_seq             = "/home/h2048/script/R/smc_anno_tradeseq_helper_20260429.R",
  visual_llm            = "/home/h2048/script/R/smc_anno_visual_llm_helper_20260506.R"
)
for (nm in names(HELPERS)) {
  if (file.exists(HELPERS[[nm]])) {
    tryCatch(source(HELPERS[[nm]]), error = function(e) cat("[driver] WARN: cannot source", nm, ":", conditionMessage(e), "\n"))
  }
}

# ── Configurable defaults (AFTER helpers to override their defaults) ─────────
# Force-override critical variables that helpers may have set to wrong defaults
CLUSTER_COL     <- "cell_type_L3"
ASSAY_NAME      <- "RNA"
REDUCTION_NAME  <- "umap"
PYTHON_BIN      <- "/home/h2048/miniconda3/envs/bbknn_env/bin/python"
PYTHON_RUNNER   <- "/home/h2048/script/py/smc_anno_first_tier_python_methods_20260508.py"

if (!exists("LINEAGE_NAME"))    LINEAGE_NAME    <- "smc"
if (!exists("H5AD_PATH"))       H5AD_PATH       <- ""
if (!exists("OUTPUT_BASE"))     OUTPUT_BASE     <- "/home/h2048/data/R/0610/cross_lineage_pseudotime_enhanced_20260610"
if (!exists("MIN_CELLS"))       MIN_CELLS       <- 50L
if (!exists("MAX_TREND_GENES")) MAX_TREND_GENES <- 30L
if (!exists("SKIP_EXISTING"))   SKIP_EXISTING   <- TRUE

# Method toggles
if (!exists("RUN_SLINGSHOT"))   RUN_SLINGSHOT   <- TRUE
if (!exists("RUN_MONOCLE3"))    RUN_MONOCLE3    <- TRUE
if (!exists("RUN_MONOCLE2"))    RUN_MONOCLE2    <- TRUE
if (!exists("RUN_TSCAN"))       RUN_TSCAN       <- TRUE
if (!exists("RUN_SCORPIUS"))    RUN_SCORPIUS    <- TRUE
if (!exists("RUN_CYTOTRACE2"))  RUN_CYTOTRACE2  <- TRUE
if (!exists("RUN_PYTHON"))      RUN_PYTHON      <- TRUE
if (!exists("RUN_GENE_TRENDS")) RUN_GENE_TRENDS <- TRUE

`%||%` <- function(x, y) if (is.null(x)) y else x

# ── Utility functions ────────────────────────────────────────────────────────
elp_ensure_dir <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  normalizePath(path, winslash = "/", mustWork = FALSE)
}
elp_write_tsv <- function(df, path) {
  utils::write.table(df, file = path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE, na = "")
  invisible(path)
}
elp_sanitize <- function(x) gsub("[^A-Za-z0-9]+", "_", as.character(x))
elp_log <- function(...) {
  msg <- paste0("[", format(Sys.time(), "%H:%M:%S"), "] ", ...)
  cat(msg, "\n", sep = "")
  if (exists("LOG_FILE", inherits = FALSE) && nzchar(LOG_FILE)) {
    write(msg, file = LOG_FILE, append = TRUE)
  }
}

# ── h5ad import with automatic downsampling for large tissues ─────────────────
elp_import_h5ad_subset <- function(h5ad_path, tissue_value, assay_name = "RNA", max_cells = 30000L) {
  elp_log("Importing h5ad for tissue='", tissue_value, "' ...")
  tmp_h5ad <- file.path(tempdir(), paste0("elp_subset_", elp_sanitize(tissue_value), "_", basename(h5ad_path)))

  py_lines <- character(0)
  py_lines <- c(py_lines, "import scanpy as sc")
  py_lines <- c(py_lines, "import sys")
  py_lines <- c(py_lines, "import numpy as np")
  py_lines <- c(py_lines, paste0("adata = sc.read_h5ad(r'", h5ad_path, "', backed='r')"))
  py_lines <- c(py_lines, paste0("mask = adata.obs['tissue'] == r'", tissue_value, "'"))
  py_lines <- c(py_lines, "n_cells = int(mask.sum())")
  py_lines <- c(py_lines, paste0("print('Subsetting ' + str(n_cells) + ' cells for tissue=", tissue_value, "')"))
  py_lines <- c(py_lines, "if n_cells == 0:")
  py_lines <- c(py_lines, "    sys.exit(1)")
  py_lines <- c(py_lines, paste0("if n_cells > ", max_cells, ":"))
  py_lines <- c(py_lines, "    # Stratified downsampling by L3 cluster")
  py_lines <- c(py_lines, "    tissue_obs = adata.obs[mask]")
  py_lines <- c(py_lines, "    sampled_indices = []")
  py_lines <- c(py_lines, "    for l3 in tissue_obs['cell_type_L3'].unique():")
  py_lines <- c(py_lines, "        l3_cells = tissue_obs[tissue_obs['cell_type_L3'] == l3].index.tolist()")
  py_lines <- c(py_lines, paste0("        n_keep = max(1, int(", max_cells, " * len(l3_cells) / n_cells))"))
  py_lines <- c(py_lines, "        n_keep = min(n_keep, len(l3_cells))")
  py_lines <- c(py_lines, "        sampled_indices.extend(np.random.choice(l3_cells, size=n_keep, replace=False).tolist())")
  py_lines <- c(py_lines, paste0("    if len(sampled_indices) > ", max_cells, ":"))
  py_lines <- c(py_lines, paste0("        sampled_indices = np.random.choice(sampled_indices, size=", max_cells, ", replace=False).tolist()"))
  py_lines <- c(py_lines, paste0("    print(f'Downsampled to {len(sampled_indices)} cells (from {n_cells})')"))
  py_lines <- c(py_lines, "    adata_sub = adata[sampled_indices].to_memory()")
  py_lines <- c(py_lines, "else:")
  py_lines <- c(py_lines, "    adata_sub = adata[mask].to_memory()")
  py_lines <- c(py_lines, "if adata_sub.raw is not None:")
  py_lines <- c(py_lines, "    adata_sub.X = adata_sub.raw.X")
  py_lines <- c(py_lines, "print('Final subset shape:', adata_sub.shape)")
  py_lines <- c(py_lines, paste0("adata_sub.write_h5ad(r'", tmp_h5ad, "', compression='gzip')"))
  py_lines <- c(py_lines, "print('Done')")

  py_file <- file.path(tempdir(), "elp_subset_export.py")
  writeLines(py_lines, con = py_file)
  status <- system2(PYTHON_BIN, args = py_file, stdout = TRUE, stderr = TRUE)
  elp_log("  Python: ", paste(status, collapse = " | "))

  if (!file.exists(tmp_h5ad)) {
    elp_log("  ERROR: Failed to create subset h5ad")
    return(NULL)
  }

  sc <- import("scanpy")
  adata_sub <- sc$read_h5ad(tmp_h5ad)
  expr_mat <- tryCatch({
    m <- Matrix::Matrix(as.matrix(adata_sub$X), sparse = TRUE)
    m <- Matrix::t(m)
    m
  }, error = function(e) { elp_log("  ERROR reading X:", conditionMessage(e)); NULL })
  if (is.null(expr_mat)) { unlink(tmp_h5ad); unlink(py_file); return(NULL) }

  gene_names <- as.character(adata_sub$var_names$values)
  cell_names <- as.character(adata_sub$obs_names$values)
  rownames(expr_mat) <- gene_names
  colnames(expr_mat) <- cell_names

  seu <- CreateSeuratObject(counts = expr_mat, assay = assay_name, meta.data = as.data.frame(adata_sub$obs))
  for (obsm_key in names(adata_sub$obsm)) {
    emb_mat <- tryCatch(as.matrix(adata_sub$obsm[[obsm_key]]), error = function(e) NULL)
    if (is.null(emb_mat) || nrow(emb_mat) != ncol(seu)) next
    emb_name <- gsub("^X_", "", obsm_key)
    rownames(emb_mat) <- cell_names
    colnames(emb_mat) <- paste0(toupper(emb_name), "_", seq_len(ncol(emb_mat)))
    seu[[tolower(emb_name)]] <- CreateDimReducObject(embeddings = emb_mat, key = paste0(toupper(emb_name), "_"), assay = assay_name)
  }
  seu <- NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 10000)
  seu <- FindVariableFeatures(seu, nfeatures = 2000)
  unlink(tmp_h5ad); unlink(py_file)
  elp_log("  Imported ", ncol(seu), " cells, ", nrow(seu), " genes")
  return(seu)
}

# ── Slingshot with NA adjacency fallback ─────────────────────────────────────
elp_run_slingshot_fixed <- function(seu, lineage_name, tissue_name, out_dir) {
  sling_dir <- elp_ensure_dir(file.path(out_dir, "slingshot"))
  pt_path <- file.path(sling_dir, "slingshot_pseudotime.tsv")

  if (SKIP_EXISTING && file.exists(pt_path)) {
    elp_log("  Slingshot: reusing existing output")
    pt_tbl <- utils::read.delim(pt_path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
    sce <- readRDS(file.path(sling_dir, "slingshot_sce.rds"))
    pt_mat <- as.matrix(slingshot::slingPseudotime(sce))
    wt_mat <- as.matrix(slingshot::slingCurveWeights(sce))
    return(list(status = "reused", sce = sce, pseudotime_table = pt_tbl, pseudotime_mat = pt_mat, curve_weight_mat = wt_mat, lineages = slingshot::slingLineages(sce), output_dir = sling_dir))
  }

  elp_log("  Slingshot: running on L3 clusters...")
  if (!CLUSTER_COL %in% colnames(seu@meta.data)) {
    return(list(status = "error", error = paste("Missing cluster column:", CLUSTER_COL)))
  }

  # Ensure PCA+UMAP
  if (!"pca" %in% names(seu@reductions)) {
    elp_log("  Slingshot: running PCA...")
    seu <- ScaleData(seu, verbose = FALSE)
    seu <- RunPCA(seu, npcs = min(30, ncol(seu) - 1), verbose = FALSE)
  }
  if (!REDUCTION_NAME %in% names(seu@reductions)) {
    elp_log("  Slingshot: running UMAP...")
    npcs <- min(30, ncol(Embeddings(seu, "pca")))
    seu <- RunUMAP(seu, dims = 1:npcs, verbose = FALSE)
  }

  n_l3 <- length(unique(seu@meta.data[[CLUSTER_COL]]))
  if (n_l3 < 2) return(list(status = "skip", reason = "too_few_clusters"))

  # Diagnostic: small clusters
  cluster_sizes <- table(seu@meta.data[[CLUSTER_COL]])
  small_clusters <- names(cluster_sizes[cluster_sizes < 3L])
  if (length(small_clusters) > 0L) {
    elp_log("  Slingshot: WARNING - ", length(small_clusters), " clusters with <3 cells: ", paste(small_clusters, collapse=", "))
  }

  elp_log("  Slingshot: ", n_l3, " L3 clusters, ", ncol(seu), " cells")

  res <- tryCatch({
    smcti_run_slingshot_analysis(
      seurat_obj = seu, assay_name = ASSAY_NAME, reduction_name = REDUCTION_NAME,
      cluster_col = CLUSTER_COL, start_cluster = NULL, end_clusters = NULL,
      meta_cols = intersect(c("tissue", "sample", "cell_type_L2", "cell_type_L1", "dataset"), colnames(seu@meta.data)),
      weight_threshold = 0.5
    )
  }, error = function(e) {
    elp_log("  Slingshot: ERROR - ", conditionMessage(e))
    # NA adjacency fallback: retry with dist.method = "simple"
    if (grepl("adjacency.*NA|NA.*adjacency", conditionMessage(e), ignore.case = TRUE)) {
      elp_log("  Slingshot: retrying with dist.method='simple' (Euclidean) to avoid NA adjacency...")
      return(tryCatch({
        cluster_values <- as.character(seu@meta.data[[CLUSTER_COL]])
        cluster_values[is.na(cluster_values)] <- ""
        cluster_labels <- factor(cluster_values)
        sce <- suppressWarnings(as.SingleCellExperiment(seu, assay = ASSAY_NAME))
        trajectory_coords <- Seurat::Embeddings(seu, reduction = REDUCTION_NAME)[colnames(seu), , drop = FALSE]
        SingleCellExperiment::reducedDim(sce, "TRAJECTORY") <- trajectory_coords
        SummarizedExperiment::colData(sce)[[CLUSTER_COL]] <- cluster_labels
        sling_args <- list(data = sce, clusterLabels = CLUSTER_COL, reducedDim = "TRAJECTORY", dist.method = "simple")
        sce <- do.call(slingshot::slingshot, sling_args)
        # Rebuild result manually
        pseudotime_mat <- smcti_ensure_named_matrix(slingshot::slingPseudotime(sce), prefix = "Lineage")
        curve_weight_mat <- smcti_ensure_named_matrix(slingshot::slingCurveWeights(sce), prefix = "Lineage")
        lineages <- slingshot::slingLineages(sce)
        meta_cols <- intersect(c("tissue","sample","cell_type_L2","cell_type_L1","dataset"), colnames(seu@meta.data))
        pt_tbl <- data.frame(cell_id = colnames(seu), seu@meta.data[colnames(seu), meta_cols, drop = FALSE], stringsAsFactors = FALSE)
        for (ln in colnames(pseudotime_mat)) { pt_tbl[[paste0(ln,"_pseudotime")]] <- pseudotime_mat[,ln]; pt_tbl[[paste0(ln,"_curve_weight")]] <- curve_weight_mat[,ln] }
        pt_tbl$primary_lineage <- smcti_build_primary_lineage(curve_weight_mat)
        lineage_summary <- do.call(rbind, lapply(seq_along(lineages), function(i) {
          data.frame(lineage_id = names(lineages)[i], root_state = as.character(lineages[[i]])[1], terminal_state = utils::tail(as.character(lineages[[i]]),1),
                     lineage_path = paste(as.character(lineages[[i]]), collapse=" -> "), n_cells_with_pseudotime = sum(is.finite(pseudotime_mat[,i])),
                     n_cells_curve_weight_ge_0_5 = sum(curve_weight_mat[,i] >= 0.5, na.rm=TRUE), stringsAsFactors = FALSE)
        }))
        cluster_summary <- do.call(rbind, lapply(levels(cluster_labels), function(cn) {
          idx <- which(cluster_labels == cn)
          out <- data.frame(cluster_label = cn, n_cells = length(idx), stringsAsFactors = FALSE)
          for (ln in colnames(pseudotime_mat)) {
            out[[paste0(ln,"_median_pseudotime")]] <- if (any(is.finite(pseudotime_mat[idx,ln]))) stats::median(pseudotime_mat[idx,ln], na.rm=TRUE) else NA_real_
            out[[paste0(ln,"_mean_curve_weight")]] <- if (any(is.finite(curve_weight_mat[idx,ln]))) mean(curve_weight_mat[idx,ln], na.rm=TRUE) else NA_real_
          }
          out
        }))
        list(sce = sce, cluster_labels = cluster_labels, pseudotime_mat = pseudotime_mat, curve_weight_mat = curve_weight_mat,
             lineages = lineages, pseudotime_table = pt_tbl, lineage_summary = lineage_summary, cluster_summary = cluster_summary,
             reduction_name = REDUCTION_NAME, cluster_col = CLUSTER_COL,
             start_cluster = NULL, end_clusters = character())
      }, error = function(e2) {
        return(list(status = "error", error = paste("Fallback also failed:", conditionMessage(e2))))
      }))
    }
    return(list(status = "error", error = conditionMessage(e)))
  })

  if (identical(res$status, "error") || is.null(res$sce)) return(res)

  elp_write_tsv(res$pseudotime_table, pt_path)
  elp_write_tsv(res$lineage_summary, file.path(sling_dir, "slingshot_lineage_summary.tsv"))
  elp_write_tsv(res$cluster_summary, file.path(sling_dir, "slingshot_cluster_summary.tsv"))
  saveRDS(res$sce, file.path(sling_dir, "slingshot_sce.rds"))

  # QC + figures
  qc_dir <- elp_ensure_dir(file.path(sling_dir, "qc"))
  fig_dir <- elp_ensure_dir(file.path(sling_dir, "figures"))
  tryCatch({
    smcti_write_qc_bundle(res, output_dir = qc_dir, fig_dir = fig_dir,
      context_cols = intersect(c("sample","tissue"), colnames(res$pseudotime_table)),
      ambiguity_threshold = 0.2, weight_threshold = 0.5)
  }, error = function(e) elp_log("  Slingshot QC: WARNING - ", conditionMessage(e)))
  tryCatch({
    smcti_plot_slingshot_clusters(res$sce, res$cluster_labels, file.path(fig_dir, "slingshot_lineages_on_umap.pdf"), paste(LINEAGE_NAME, tissue_name, "Slingshot"))
    for (ln in colnames(res$pseudotime_mat)) {
      smcti_plot_slingshot_pseudotime(res$sce, res$pseudotime_mat[,ln], file.path(fig_dir, paste0("slingshot_pseudotime_", elp_sanitize(ln), ".pdf")), paste(LINEAGE_NAME, tissue_name, ln))
    }
  }, error = function(e) elp_log("  Slingshot figures: WARNING - ", conditionMessage(e)))

  res$status <- "ok"
  res$output_dir <- sling_dir
  elp_log("  Slingshot: done. ", nrow(res$lineage_summary), " lineages found (dist.method=", if (exists("sling_args") && !is.null(sling_args$dist.method)) sling_args$dist.method else "slingshot", ")")
  return(res)
}

# ── Monocle3 runner ──────────────────────────────────────────────────────────
elp_run_monocle3 <- function(seu, lineage_name, tissue_name, out_dir) {
  m3_dir <- elp_ensure_dir(file.path(out_dir, "monocle3"))
  pt_path <- file.path(m3_dir, "monocle3_pseudotime.tsv")
  if (SKIP_EXISTING && file.exists(pt_path)) {
    elp_log("  Monocle3: reusing")
    return(list(status = "reused", output_dir = m3_dir, pseudotime_table = utils::read.delim(pt_path, sep = "\t", stringsAsFactors = FALSE)))
  }
  elp_log("  Monocle3: running...")
  res <- tryCatch({
    if (!requireNamespace("monocle3", quietly = TRUE)) stop("monocle3 not installed")
    var_genes <- VariableFeatures(seu)
    if (length(var_genes) < 500) var_genes <- head(rownames(seu), 2000)
    expr_mat <- GetAssayData(seu, assay = ASSAY_NAME, layer = "counts")[var_genes, , drop = FALSE]
    library(monocle3)
    cds <- new_cell_data_set(expr_mat, cell_metadata = seu@meta.data, gene_metadata = data.frame(gene_short_name = var_genes, row.names = var_genes, stringsAsFactors = FALSE))
    if (REDUCTION_NAME %in% names(seu@reductions)) {
      SingleCellExperiment::reducedDims(cds)[["UMAP"]] <- Embeddings(seu, REDUCTION_NAME)
    } else {
      cds <- preprocess_cds(cds, num_dim = 30)
      cds <- reduce_dimension(cds, reduction_method = "UMAP")
    }
    cds <- cluster_cells(cds, reduction_method = "UMAP")
    cds <- learn_graph(cds, use_partition = TRUE)
    umap_coords <- SingleCellExperiment::reducedDims(cds)[["UMAP"]]
    root_cells <- rownames(umap_coords)[which.min(umap_coords[,1])]
    cds <- monocle3::order_cells(cds, root_cells = root_cells)
    pt_vec <- monocle3::pseudotime(cds)
    pt_tbl <- data.frame(cell_id = names(pt_vec), pseudotime = as.numeric(pt_vec),
      partition = as.character(cds@clusters[["UMAP"]]$partitions[names(pt_vec)]),
      cluster_label = as.character(seu@meta.data[names(pt_vec), CLUSTER_COL]),
      stringsAsFactors = FALSE, check.names = FALSE)
    elp_write_tsv(pt_tbl, pt_path)
    saveRDS(cds, file.path(m3_dir, "monocle3_cds.rds"))
    fig_dir <- elp_ensure_dir(file.path(m3_dir, "figures"))
    pdf(file.path(fig_dir, "monocle3_trajectory_umap.pdf"), width = 10, height = 8)
    plot_cells(cds, color_cells_by = "pseudotime", label_cell_groups = FALSE, label_leaves = FALSE, label_branch_points = FALSE)
    dev.off()
    elp_log("  Monocle3: done. ", sum(is.finite(pt_vec)), " cells with pseudotime")
    list(status = "ok", output_dir = m3_dir, pseudotime_table = pt_tbl)
  }, error = function(e) {
    elp_log("  Monocle3: ERROR - ", conditionMessage(e))
    list(status = "error", output_dir = m3_dir, error = conditionMessage(e))
  })
  return(res)
}

# ── Monocle2 runner ──────────────────────────────────────────────────────────
elp_run_monocle2 <- function(seu, lineage_name, tissue_name, out_dir) {
  m2_dir <- elp_ensure_dir(file.path(out_dir, "monocle2"))
  pt_path <- file.path(m2_dir, "monocle2_pseudotime.tsv")
  if (SKIP_EXISTING && file.exists(pt_path)) {
    elp_log("  Monocle2: reusing")
    return(list(status = "reused", output_dir = m2_dir, pseudotime_table = utils::read.delim(pt_path, sep = "\t", stringsAsFactors = FALSE)))
  }
  elp_log("  Monocle2: running...")
  res <- tryCatch({
    if (exists("smcti_run_monocle2_bundle", mode = "function")) {
      smcti_run_monocle2_bundle(seurat_obj = seu, output_dir = m2_dir, assay_name = ASSAY_NAME, cluster_col = CLUSTER_COL, start_cluster = NULL, end_clusters = NULL, max_ordering_genes = 100L)
    } else {
      stop("Monocle2 bundle function not available")
    }
  }, error = function(e) {
    elp_log("  Monocle2: ERROR - ", conditionMessage(e))
    list(status = "error", output_dir = m2_dir, error = conditionMessage(e))
  })
  return(res)
}

# ── Expression-sufficient R methods (TSCAN, SCORPIUS, CytoTRACE2) ────────────
elp_run_tscan <- function(seu, out_dir, trend_genes) {
  m_dir <- elp_ensure_dir(file.path(out_dir, "TSCAN"))
  pt_path <- file.path(m_dir, "TSCAN_pseudotime.tsv")
  if (SKIP_EXISTING && file.exists(pt_path)) {
    elp_log("  TSCAN: reusing")
    return(list(status = "reused", output_dir = m_dir, pseudotime_table = utils::read.delim(pt_path, sep = "\t", stringsAsFactors = FALSE)))
  }
  elp_log("  TSCAN: running...")
  res <- tryCatch({
    if (!exists("run_tscan", mode = "function")) stop("run_tscan not available")
    # Use variable features for expression matrix
    expr_genes <- head(VariableFeatures(seu), 1000L)
    expr_genes <- expr_genes[expr_genes %in% rownames(seu)]
    expr_mat <- GetAssayData(seu, assay = ASSAY_NAME, layer = "data")[expr_genes, colnames(seu), drop = FALSE]
    # Temporarily override globals that run_tscan expects
    old_cluster <- if (exists("CLUSTER_COL")) CLUSTER_COL else NULL
    old_pheno <- if (exists("PHENOTYPE_COL")) PHENOTYPE_COL else NULL
    CLUSTER_COL <<- CLUSTER_COL
    if (!exists("PHENOTYPE_COL")) PHENOTYPE_COL <<- "tissue"
    tscan_res <- run_tscan(seu, expr_mat, out_dir, trend_genes)
    list(status = "ok", output_dir = m_dir, pseudotime_table = tscan_res$pseudotime_table)
  }, error = function(e) {
    elp_log("  TSCAN: ERROR - ", conditionMessage(e))
    list(status = "error", output_dir = m_dir, error = conditionMessage(e))
  })
  return(res)
}

elp_run_scorpius <- function(seu, out_dir, trend_genes) {
  m_dir <- elp_ensure_dir(file.path(out_dir, "SCORPIUS"))
  pt_path <- file.path(m_dir, "SCORPIUS_pseudotime.tsv")
  if (SKIP_EXISTING && file.exists(pt_path)) {
    elp_log("  SCORPIUS: reusing")
    return(list(status = "reused", output_dir = m_dir, pseudotime_table = utils::read.delim(pt_path, sep = "\t", stringsAsFactors = FALSE)))
  }
  elp_log("  SCORPIUS: running...")
  res <- tryCatch({
    if (!exists("run_scorpius", mode = "function")) stop("run_scorpius not available")
    expr_genes <- head(VariableFeatures(seu), 1000L)
    expr_genes <- expr_genes[expr_genes %in% rownames(seu)]
    expr_mat <- GetAssayData(seu, assay = ASSAY_NAME, layer = "data")[expr_genes, colnames(seu), drop = FALSE]
    CLUSTER_COL <<- CLUSTER_COL
    if (!exists("PHENOTYPE_COL")) PHENOTYPE_COL <<- "tissue"
    scorpius_res <- run_scorpius(seu, expr_mat, out_dir, trend_genes)
    list(status = "ok", output_dir = m_dir, pseudotime_table = scorpius_res$pseudotime_table)
  }, error = function(e) {
    elp_log("  SCORPIUS: ERROR - ", conditionMessage(e))
    list(status = "error", output_dir = m_dir, error = conditionMessage(e))
  })
  return(res)
}

elp_run_cytotrace2 <- function(seu, out_dir, trend_genes) {
  m_dir <- elp_ensure_dir(file.path(out_dir, "CytoTRACE2"))
  pt_path <- file.path(m_dir, "CytoTRACE2_pseudotime.tsv")
  if (SKIP_EXISTING && file.exists(pt_path)) {
    elp_log("  CytoTRACE2: reusing")
    return(list(status = "reused", output_dir = m_dir, pseudotime_table = utils::read.delim(pt_path, sep = "\t", stringsAsFactors = FALSE)))
  }
  elp_log("  CytoTRACE2: running...")
  res <- tryCatch({
    if (!exists("run_cytotrace2", mode = "function")) stop("run_cytotrace2 not available")
    CLUSTER_COL <<- CLUSTER_COL
    if (!exists("PHENOTYPE_COL")) PHENOTYPE_COL <<- "tissue"
    # ROOT_CLUSTER not needed for CytoTRACE2
    cyto_res <- run_cytotrace2(seu, out_dir, trend_genes)
    list(status = "ok", output_dir = m_dir, pseudotime_table = cyto_res$pseudotime_table)
  }, error = function(e) {
    elp_log("  CytoTRACE2: ERROR - ", conditionMessage(e))
    list(status = "error", output_dir = m_dir, error = conditionMessage(e))
  })
  return(res)
}

# ── Python methods (DPT, PHATE, Palantir, VIA, CellRank) ─────────────────────
elp_run_python_methods <- function(seu, out_dir, trend_genes) {
  py_dir <- elp_ensure_dir(file.path(out_dir, "python_methods"))
  status_path <- file.path(py_dir, "python_first_tier_method_status.tsv")
  if (SKIP_EXISTING && file.exists(status_path)) {
    elp_log("  PythonMethods: reusing")
    python_tables <- list()
    for (m in c("DPT","PHATE","Palantir","VIA")) {
      f <- file.path(py_dir, m, paste0(m, "_pseudotime.tsv"))
      if (file.exists(f)) python_tables[[m]] <- utils::read.delim(f, sep = "\t", stringsAsFactors = FALSE)
    }
    return(list(status = "reused", output_dir = py_dir, tables = python_tables))
  }
  elp_log("  PythonMethods: exporting h5ad and running...")
  res <- tryCatch({
    if (!exists("export_expression_h5ad", mode = "function")) stop("export_expression_h5ad not available")
    # Select genes
    if (exists("smcanno_ts_select_genes", mode = "function")) {
      counts <- tryCatch(smcanno_ts_get_assay_counts(seu, ASSAY_NAME), error = function(e) GetAssayData(seu, assay = ASSAY_NAME, layer = "counts"))
      gene_tbl <- smcanno_ts_select_genes(seu, counts, max_genes = 2000L, min_cells_expressed = 20L, exclude_noninformative = TRUE)
    } else {
      gene_tbl <- data.frame(gene = head(VariableFeatures(seu), 2000), stringsAsFactors = FALSE)
    }
    CLUSTER_COL <<- CLUSTER_COL
    if (!exists("PHENOTYPE_COL")) PHENOTYPE_COL <<- "tissue"
    export_info <- export_expression_h5ad(seu, out_dir, genes = gene_tbl$gene, python_bin = PYTHON_BIN)
    # Run Python script
    py_status <- system2(PYTHON_BIN, args = c(PYTHON_RUNNER, "--h5ad", export_info$h5ad_path, "--output-dir", py_dir, "--cluster-col", CLUSTER_COL, "--phenotype-col", PHENOTYPE_COL, "--root-cluster", levels(factor(seu@meta.data[[CLUSTER_COL]]))[1]))
    elp_log("  PythonMethods: exit status ", py_status)
    # Collect output tables
    python_tables <- list()
    for (m in c("DPT","PHATE","Palantir","VIA")) {
      f <- file.path(py_dir, m, paste0(m, "_pseudotime.tsv"))
      if (file.exists(f)) python_tables[[m]] <- utils::read.delim(f, sep = "\t", stringsAsFactors = FALSE)
    }
    list(status = if (py_status == 0) "ok" else "partial", output_dir = py_dir, tables = python_tables)
  }, error = function(e) {
    elp_log("  PythonMethods: ERROR - ", conditionMessage(e))
    list(status = "error", output_dir = py_dir, error = conditionMessage(e))
  })
  return(res)
}

# ── Gene trend bundle per method ─────────────────────────────────────────────
elp_gene_trends_for_method <- function(seu, pseudotime_table, method_name, out_dir, top_genes) {
  if (!exists("smcti_write_gene_pseudotime_trend_bundle", mode = "function")) {
    elp_log("  GeneTrends[", method_name, "]: helper not available")
    return(NULL)
  }
  elp_log("  GeneTrends[", method_name, "]: generating...")
  tryCatch({
    smcti_write_gene_pseudotime_trend_bundle(
      seurat_obj = seu, pseudotime_table = pseudotime_table,
      output_dir = elp_ensure_dir(file.path(out_dir, method_name, "gene_trends")),
      assay_name = ASSAY_NAME, method_name = method_name, gene_panel = top_genes,
      cluster_col = CLUSTER_COL, phenotype_col = "tissue", max_genes = length(top_genes))
    elp_log("  GeneTrends[", method_name, "]: done")
    TRUE
  }, error = function(e) {
    elp_log("  GeneTrends[", method_name, "]: ERROR - ", conditionMessage(e))
    FALSE
  })
}

# ── Dynamic gene selection ───────────────────────────────────────────────────
elp_select_dynamic_genes <- function(seu, pseudotime_table, max_genes = MAX_TREND_GENES) {
  pt_cols <- grep("_pseudotime$", colnames(pseudotime_table), value = TRUE)
  if (length(pt_cols) == 0) return(head(VariableFeatures(seu), max_genes))
  primary_pt <- pt_cols[1]
  expr <- GetAssayData(seu, assay = ASSAY_NAME, layer = "data")
  valid_genes <- rownames(expr)[!grepl("^(IG[HKL]|MT-|MTRNR|RP[SL]|ENSG|AC\\d+\\.|AL\\d+\\.|LINC|MIR|SNOR)", rownames(expr))]
  cells_use <- intersect(pseudotime_table$cell_id, colnames(expr))
  cells_use <- cells_use[!is.na(pseudotime_table[match(cells_use, pseudotime_table$cell_id), primary_pt])]
  if (length(cells_use) < 50) return(head(VariableFeatures(seu), max_genes))
  pt_vals <- as.numeric(pseudotime_table[match(cells_use, pseudotime_table$cell_id), primary_pt])
  # Pre-filter genes by expression fraction
  gene_expr_frac <- Matrix::rowSums(expr[valid_genes, cells_use] > 0) / length(cells_use)
  genes_sample <- valid_genes[gene_expr_frac >= 0.1]
  if (length(genes_sample) > 5000) genes_sample <- sample(genes_sample, 5000)
  if (length(genes_sample) < 10) return(head(VariableFeatures(seu), max_genes))
  # Fast matrix-based Spearman
  expr_sub <- as.matrix(expr[genes_sample, cells_use, drop = FALSE])
  pt_ranked <- rank(pt_vals, ties.method = "average")
  gene_ranks <- t(apply(expr_sub, 1, function(x) rank(x, ties.method = "average")))
  pt_c <- pt_ranked - mean(pt_ranked)
  gene_c <- gene_ranks - rowMeans(gene_ranks)
  cors <- as.numeric((gene_c %*% pt_c) / (sqrt(rowSums(gene_c^2)) * sqrt(sum(pt_c^2))))
  names(cors) <- rownames(gene_c)
  cors[is.na(cors)] <- 0
  top_genes <- names(sort(abs(cors), decreasing = TRUE))[1:min(max_genes, sum(abs(cors) > 0.1))]
  top_genes <- top_genes[!is.na(top_genes)]
  if (length(top_genes) == 0) top_genes <- head(VariableFeatures(seu), max_genes)
  elp_log("  Selected ", length(top_genes), " dynamic genes for trends")
  return(top_genes)
}

# ── Gene×pseudotime heatmap ──────────────────────────────────────────────────
elp_gene_pseudotime_heatmap <- function(seu, pseudotime_table, genes, output_path, title_text) {
  pt_cols <- grep("_pseudotime$", colnames(pseudotime_table), value = TRUE)
  if (length(pt_cols) == 0) return(invisible(NULL))
  primary_pt <- pt_cols[1]
  cells_ordered <- pseudotime_table$cell_id[order(as.numeric(pseudotime_table[[primary_pt]]), na.last = NA)]
  cells_ordered <- intersect(cells_ordered, colnames(seu))
  if (length(cells_ordered) < 20) return(invisible(NULL))
  genes_use <- intersect(genes, rownames(seu))
  if (length(genes_use) < 3) return(invisible(NULL))
  expr <- GetAssayData(seu, assay = ASSAY_NAME, layer = "data")[genes_use, cells_ordered, drop = FALSE]
  n_bins <- min(200, length(cells_ordered))
  bin_size <- max(1, floor(length(cells_ordered) / n_bins))
  bin_starts <- seq(1, length(cells_ordered), by = bin_size)
  binned <- matrix(NA, length(genes_use), length(bin_starts))
  rownames(binned) <- genes_use
  for (i in seq_along(bin_starts)) {
    idx <- bin_starts[i]:min(bin_starts[i] + bin_size - 1, length(cells_ordered))
    binned[, i] <- Matrix::rowMeans(expr[, idx, drop = FALSE])
  }
  binned_z <- t(scale(t(binned)))
  binned_z[is.na(binned_z)] <- 0
  if (requireNamespace("pheatmap", quietly = TRUE)) {
    pdf(output_path, width = 12, height = max(6, length(genes_use) * 0.25))
    pheatmap::pheatmap(binned_z, cluster_rows = TRUE, cluster_cols = FALSE,
      show_colnames = FALSE, main = title_text,
      color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
      fontsize_row = 8, border_color = NA)
    dev.off()
    elp_log("  Heatmap saved: ", output_path)
  }
  elp_write_tsv(as.data.frame(binned_z), sub("\\.pdf$", "_binned_matrix.tsv", output_path))
  invisible(output_path)
}

# ── Cross-method phenotype comparison ────────────────────────────────────────
elp_cross_method_phenotype_comparison <- function(method_tables, seu, out_dir) {
  cmp_dir <- elp_ensure_dir(file.path(out_dir, "cross_method_comparison"))
  if (!exists("smcti_write_phenotype_pseudotime_comparison_bundle", mode = "function")) {
    elp_log("  CrossMethodCmp: helper not available")
    return(NULL)
  }
  elp_log("  CrossMethodCmp: comparing ", length(method_tables), " methods by phenotype...")
  tryCatch({
    CLUSTER_COL <<- CLUSTER_COL
    smcti_write_phenotype_pseudotime_comparison_bundle(
      method_tables = method_tables, seurat_obj = seu, output_dir = cmp_dir,
      phenotype_col = "tissue", cluster_col = CLUSTER_COL)
    elp_log("  CrossMethodCmp: done")
  }, error = function(e) elp_log("  CrossMethodCmp: ERROR - ", conditionMessage(e)))
}

# ── Enhanced main driver ─────────────────────────────────────────────────────
elp_driver_main <- function() {
  cat("\n", strrep("=", 80), "\n", sep = "")
  cat("ENHANCED CROSS-LINEAGE PSEUDOTIME DRIVER\n")
  cat("Lineage: ", LINEAGE_NAME, "\n", sep = "")
  cat(strrep("=", 80), "\n\n", sep = "")

  lineage_dir <- elp_ensure_dir(file.path(OUTPUT_BASE, LINEAGE_NAME))
  LOG_FILE <<- file.path(lineage_dir, paste0("enhanced_driver_", LINEAGE_NAME, ".log"))
  if (file.exists(LOG_FILE)) unlink(LOG_FILE)

  # Read tissue distribution
  elp_log("Reading tissue distribution...")
  sc <- import("scanpy")
  adata <- sc$read_h5ad(H5AD_PATH, backed = "r")
  tissue_counts <- table(as.character(adata$obs[["tissue"]]))
  for (tn in names(tissue_counts)) elp_log("  ", tn, ": ", tissue_counts[tn])
  tissues_use <- names(tissue_counts)[tissue_counts >= MIN_CELLS]
  elp_log("Tissues with >= ", MIN_CELLS, " cells: ", paste(tissues_use, collapse = ", "))
  if (length(tissues_use) == 0) { elp_log("ERROR: No tissues meet minimum!"); return(invisible(NULL)) }

  # Pipeline log
  methods_list <- c("Slingshot", "Monocle3", "Monocle2", "TSCAN", "SCORPIUS", "CytoTRACE2", "DPT", "PHATE", "Palantir", "VIA")
  run_log <- data.frame(lineage = LINEAGE_NAME, tissue = tissues_use, n_cells = as.integer(tissue_counts[tissues_use]), stringsAsFactors = FALSE)
  for (m in methods_list) run_log[[paste0(m, "_status")]] <- NA_character_
  run_log$n_dynamic_genes <- NA_integer_
  run_log$error_message <- NA_character_

  for (i in seq_along(tissues_use)) {
    tissue_name <- tissues_use[i]
    cat("\n", strrep("-", 60), "\n", sep = "")
    elp_log("PROCESSING: ", LINEAGE_NAME, " / ", tissue_name, " (", i, "/", length(tissues_use), ")")
    cat(strrep("-", 60), "\n", sep = "")
    tissue_dir <- elp_ensure_dir(file.path(lineage_dir, elp_sanitize(tissue_name)))

    # Import
    seu <- tryCatch(elp_import_h5ad_subset(H5AD_PATH, tissue_name, ASSAY_NAME), error = function(e) { elp_log("FATAL import:", conditionMessage(e)); NULL })
    if (is.null(seu) || ncol(seu) < MIN_CELLS) { run_log$error_message[i] <- "Import failed"; next }
    run_log$n_cells[i] <- ncol(seu)

    # Ensure PCA/UMAP
    if (!"pca" %in% names(seu@reductions)) { seu <- ScaleData(seu, verbose = FALSE); seu <- RunPCA(seu, npcs = min(30, ncol(seu)-1), verbose = FALSE) }
    if (!REDUCTION_NAME %in% names(seu@reductions)) { npcs <- min(30, ncol(Embeddings(seu, "pca"))); seu <- RunUMAP(seu, dims = 1:npcs, verbose = FALSE) }

    # ── Run all methods ──────────────────────────────────────────────────────
    method_results <- list()
    all_tables <- list()

    # 1. Slingshot (primary)
    if (RUN_SLINGSHOT) {
      sling_res <- elp_run_slingshot_fixed(seu, LINEAGE_NAME, tissue_name, tissue_dir)
      method_results$Slingshot <- sling_res
      if (!is.null(sling_res$pseudotime_table)) all_tables$Slingshot <- sling_res$pseudotime_table
      run_log[[paste0("Slingshot","_status")]][i] <- if (identical(sling_res$status, "ok") || identical(sling_res$status, "reused")) "ok" else sling_res$status
    }

    # 2. Monocle3
    if (RUN_MONOCLE3) {
      m3_res <- elp_run_monocle3(seu, LINEAGE_NAME, tissue_name, tissue_dir)
      method_results$Monocle3 <- m3_res
      if (!is.null(m3_res$pseudotime_table)) all_tables$Monocle3 <- m3_res$pseudotime_table
      run_log[["Monocle3_status"]][i] <- if (identical(m3_res$status, "ok") || identical(m3_res$status, "reused")) "ok" else m3_res$status
    }

    # 3. Monocle2
    if (RUN_MONOCLE2) {
      m2_res <- elp_run_monocle2(seu, LINEAGE_NAME, tissue_name, tissue_dir)
      method_results$Monocle2 <- m2_res
      if (!is.null(m2_res$pseudotime_table)) all_tables$Monocle2 <- m2_res$pseudotime_table
      run_log[["Monocle2_status"]][i] <- if (identical(m2_res$status, "ok") || identical(m2_res$status, "reused")) "ok" else m2_res$status
    }

    # Select dynamic genes from Slingshot (for gene trends)
    top_genes <- NULL
    if (!is.null(all_tables$Slingshot)) {
      top_genes <- elp_select_dynamic_genes(seu, all_tables$Slingshot, MAX_TREND_GENES)
    } else if (!is.null(all_tables$Monocle3)) {
      top_genes <- elp_select_dynamic_genes(seu, all_tables$Monocle3, MAX_TREND_GENES)
    }
    if (is.null(top_genes) || length(top_genes) == 0) top_genes <- head(VariableFeatures(seu), MAX_TREND_GENES)
    run_log$n_dynamic_genes[i] <- length(top_genes)

    # 4-6. Expression-sufficient methods
    if (RUN_TSCAN) {
      tscan_res <- elp_run_tscan(seu, tissue_dir, top_genes)
      method_results$TSCAN <- tscan_res
      if (!is.null(tscan_res$pseudotime_table)) all_tables$TSCAN <- tscan_res$pseudotime_table
      run_log[["TSCAN_status"]][i] <- if (identical(tscan_res$status, "ok") || identical(tscan_res$status, "reused")) "ok" else tscan_res$status
    }
    if (RUN_SCORPIUS) {
      scorp_res <- elp_run_scorpius(seu, tissue_dir, top_genes)
      method_results$SCORPIUS <- scorp_res
      if (!is.null(scorp_res$pseudotime_table)) all_tables$SCORPIUS <- scorp_res$pseudotime_table
      run_log[["SCORPIUS_status"]][i] <- if (identical(scorp_res$status, "ok") || identical(scorp_res$status, "reused")) "ok" else scorp_res$status
    }
    if (RUN_CYTOTRACE2) {
      cyto_res <- elp_run_cytotrace2(seu, tissue_dir, top_genes)
      method_results$CytoTRACE2 <- cyto_res
      if (!is.null(cyto_res$pseudotime_table)) all_tables$CytoTRACE2 <- cyto_res$pseudotime_table
      run_log[["CytoTRACE2_status"]][i] <- if (identical(cyto_res$status, "ok") || identical(cyto_res$status, "reused")) "ok" else cyto_res$status
    }

    # 7. Python methods
    if (RUN_PYTHON) {
      py_res <- elp_run_python_methods(seu, tissue_dir, top_genes)
      method_results$Python <- py_res
      if (!is.null(py_res$tables)) {
        for (m in names(py_res$tables)) {
          all_tables[[m]] <- py_res$tables[[m]]
          run_log[[paste0(m,"_status")]][i] <- "ok"
        }
      }
    }

    # ── Gene trends for each successful method ───────────────────────────────
    if (RUN_GENE_TRENDS) {
      for (method_name in names(all_tables)) {
        if (grepl("^Slingshot$|^Monocle3$|^Monocle2$|^TSCAN$|^SCORPIUS$|^CytoTRACE2$|^DPT$|^PHATE$|^Palantir$|^VIA$", method_name)) {
          elp_gene_trends_for_method(seu, all_tables[[method_name]], method_name, tissue_dir, top_genes)
        }
      }
    }

    # ── Gene×pseudotime heatmap (based on Slingshot) ─────────────────────────
    if (!is.null(all_tables$Slingshot) && length(top_genes) >= 3) {
      trend_dir <- elp_ensure_dir(file.path(tissue_dir, "gene_trends"))
      tryCatch({
        elp_gene_pseudotime_heatmap(seu, all_tables$Slingshot, top_genes, file.path(trend_dir, "gene_pseudotime_heatmap.pdf"), paste(LINEAGE_NAME, tissue_name))
      }, error = function(e) elp_log("  Heatmap: ERROR - ", conditionMessage(e)))
    }

    # ── Cross-method phenotype comparison ────────────────────────────────────
    if (length(all_tables) >= 2) {
      elp_cross_method_phenotype_comparison(all_tables, seu, tissue_dir)
    }

    # Clean up
    rm(seu); gc()
    elp_log("COMPLETED: ", LINEAGE_NAME, " / ", tissue_name)
  }

  # Write run log
  elp_write_tsv(run_log, file.path(lineage_dir, paste0("pipeline_run_log_", LINEAGE_NAME, ".tsv")))
  elp_log("\n=== ENHANCED PIPELINE COMPLETE FOR ", LINEAGE_NAME, " ===")
  for (m in methods_list) {
    col <- paste0(m, "_status")
    if (col %in% colnames(run_log)) elp_log(m, " successes: ", sum(run_log[[col]] %in% c("ok","reused"), na.rm=TRUE))
  }
  invisible(run_log)
}

# ── Run if executed as script ────────────────────────────────────────────────
if (sys.nframe() == 0L) {
  if (!exists("H5AD_PATH") || !file.exists(H5AD_PATH)) stop("H5AD_PATH must be set")
  elp_driver_main()
}
