#!/usr/bin/env Rscript
# ==============================================================================
# Cross-Lineage Pseudotime Driver (2026-06-09)
# ==============================================================================
# Reusable per-lineage trajectory driver: Slingshot + Monocle3 + PAGA + gene×pseudotime heatmaps
# One tissue at a time, organized by L1 lineage × tissue type.
#
# Usage (source or Rscript):
#   LINEAGE_NAME <- "smc"
#   H5AD_PATH <- "/home/h2048/data/R/0414/stromal_smc_tissue_comparison_v1_1_1_neuronlike_20260414/stromal_smc_tissue_comparison_final_fullgene.h5ad"
#   OUTPUT_BASE <- "/home/h2048/data/R/0609/cross_lineage_pseudotime_20260609"
#   source("cross_lineage_pseudotime_driver_20260609.R")
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SingleCellExperiment)
  library(slingshot)
  library(monocle3)
  library(Matrix)
  library(reticulate)
})

# Ensure correct conda environment for scanpy
tryCatch({
  use_condaenv("bbknn_env", required = TRUE)
  cat("[driver] Using conda env: bbknn_env\n")
}, error = function(e) {
  cat("[driver] WARNING: Could not activate bbknn_env:", conditionMessage(e), "\n")
  cat("[driver] Attempting default Python...\n")
})

# ── Source existing helpers ──────────────────────────────────────────────────
TRAJECTORY_HELPER <- "/home/h2048/script/R/stromal_smc_trajectory_interpret_helper_20260429.R"
BRANCH_HELPER <- "/home/h2048/script/R/trajectory_branch_helper_20260428_v1.R"
VISUAL_LLM_HELPER <- "/home/h2048/script/R/smc_anno_visual_llm_helper_20260506.R"

if (!exists("smcti_run_slingshot_analysis", mode = "function")) source(TRAJECTORY_HELPER)
if (!exists("pa_write_paga_launcher", mode = "function")) source(BRANCH_HELPER)
if (file.exists(VISUAL_LLM_HELPER) && !exists("smcanno_viz_register_figure", mode = "function")) source(VISUAL_LLM_HELPER)

# ── Configurable defaults ────────────────────────────────────────────────────
if (!exists("LINEAGE_NAME"))   LINEAGE_NAME   <- "smc"
if (!exists("OUTPUT_BASE"))    OUTPUT_BASE    <- "/home/h2048/data/R/0609/cross_lineage_pseudotime_20260609"
if (!exists("MIN_CELLS"))      MIN_CELLS      <- 50L
if (!exists("CLUSTER_COL"))    CLUSTER_COL    <- "cell_type_L3"
if (!exists("ASSAY_NAME"))     ASSAY_NAME     <- "RNA"
if (!exists("REDUCTION_NAME")) REDUCTION_NAME <- "umap"
if (!exists("MAX_TREND_GENES")) MAX_TREND_GENES <- 30L
if (!exists("PYTHON_BIN"))     PYTHON_BIN     <- "/home/h2048/miniconda3/envs/bbknn_env/bin/python"
if (!exists("MONOCLE3_NUM_DIM")) MONOCLE3_NUM_DIM <- 30L
if (!exists("RUN_SLINGSHOT"))  RUN_SLINGSHOT  <- TRUE
if (!exists("RUN_MONOCLE3"))   RUN_MONOCLE3   <- TRUE
if (!exists("RUN_PAGA"))       RUN_PAGA       <- TRUE
if (!exists("RUN_GENE_TRENDS")) RUN_GENE_TRENDS <- TRUE
if (!exists("SKIP_EXISTING"))  SKIP_EXISTING  <- TRUE

# ── Utility functions ────────────────────────────────────────────────────────
clp_ensure_dir <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  normalizePath(path, winslash = "/", mustWork = FALSE)
}

clp_write_tsv <- function(df, path) {
  utils::write.table(df, file = path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE, na = "")
  invisible(path)
}

clp_sanitize <- function(x) gsub("[^A-Za-z0-9]+", "_", as.character(x))

clp_log <- function(...) {
  msg <- paste0("[", format(Sys.time(), "%H:%M:%S"), "] ", ...)
  cat(msg, "\n", sep = "")
  if (exists("LOG_FILE", inherits = FALSE) && nzchar(LOG_FILE)) {
    write(msg, file = LOG_FILE, append = TRUE)
  }
}

# ── h5ad → Seurat import ─────────────────────────────────────────────────────
clp_import_h5ad_subset <- function(h5ad_path, tissue_value, assay_name = "RNA") {
  clp_log("Importing h5ad for tissue='", tissue_value, "' ...")

  # Use scanpy to subset by tissue and export as standalone h5ad
  tmp_h5ad <- file.path(tempdir(), paste0("clp_subset_", clp_sanitize(tissue_value), "_", basename(h5ad_path)))

  py_lines <- character(0)
  py_lines <- c(py_lines, "import scanpy as sc")
  py_lines <- c(py_lines, "import sys")
  py_lines <- c(py_lines, paste0("adata = sc.read_h5ad(r'", h5ad_path, "', backed='r')"))
  py_lines <- c(py_lines, paste0("mask = adata.obs['tissue'] == r'", tissue_value, "'"))
  py_lines <- c(py_lines, "n_cells = int(mask.sum())")
  py_lines <- c(py_lines, paste0("print('Subsetting ' + str(n_cells) + ' cells for tissue=", tissue_value, "')"))
  py_lines <- c(py_lines, "if n_cells == 0:")
  py_lines <- c(py_lines, "    sys.exit(1)")
  py_lines <- c(py_lines, "adata_sub = adata[mask].to_memory()")
  py_lines <- c(py_lines, "if adata_sub.raw is not None:")
  py_lines <- c(py_lines, "    adata_sub.X = adata_sub.raw.X")
  py_lines <- c(py_lines, "print('Final subset shape:', adata_sub.shape)")
  py_lines <- c(py_lines, paste0("adata_sub.write_h5ad(r'", tmp_h5ad, "', compression='gzip')"))
  py_lines <- c(py_lines, "print('Done')")

  py_file <- file.path(tempdir(), "clp_subset_export.py")
  writeLines(py_lines, con = py_file)

  status <- system2(PYTHON_BIN, args = py_file, stdout = TRUE, stderr = TRUE)
  clp_log("  Python: ", paste(status, collapse = " | "))

  if (!file.exists(tmp_h5ad)) {
    clp_log("  ERROR: Failed to create subset h5ad")
    return(NULL)
  }

  # Read via reticulate
  sc <- import("scanpy")
  adata_sub <- sc$read_h5ad(tmp_h5ad)

  # Get expression matrix (genes x cells for Seurat)
  # scanpy stores cells x genes, we need genes x cells
  expr_mat <- tryCatch({
    m <- as.matrix(adata_sub$X)  # cells x genes
    if (nrow(m) == 0 || ncol(m) == 0) stop("Empty matrix")
    m <- Matrix::Matrix(m, sparse = TRUE)
    m <- Matrix::t(m)  # now genes x cells
    m
  }, error = function(e) {
    clp_log("  ERROR reading X:", conditionMessage(e))
    NULL
  })

  if (is.null(expr_mat)) {
    unlink(tmp_h5ad)
    unlink(py_file)
    return(NULL)
  }

  gene_names <- as.character(adata_sub$var_names$values)
  cell_names <- as.character(adata_sub$obs_names$values)
  rownames(expr_mat) <- gene_names
  colnames(expr_mat) <- cell_names

  clp_log("  Matrix dims (genes x cells): ", nrow(expr_mat), " x ", ncol(expr_mat))

  # Create Seurat object
  seu <- CreateSeuratObject(counts = expr_mat, assay = assay_name,
                             meta.data = as.data.frame(adata_sub$obs))

  # Add embeddings if available
  obsm_keys <- names(adata_sub$obsm)
  for (obsm_key in obsm_keys) {
    emb_mat <- tryCatch(as.matrix(adata_sub$obsm[[obsm_key]]), error = function(e) NULL)
    if (is.null(emb_mat) || nrow(emb_mat) != ncol(seu)) next
    emb_name <- gsub("^X_", "", obsm_key)
    rownames(emb_mat) <- cell_names
    colnames(emb_mat) <- paste0(toupper(emb_name), "_", seq_len(ncol(emb_mat)))
    seu[[tolower(emb_name)]] <- CreateDimReducObject(embeddings = emb_mat, key = paste0(toupper(emb_name), "_"), assay = assay_name)
  }

  # Normalize
  seu <- NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 10000)
  seu <- FindVariableFeatures(seu, nfeatures = 2000)

  unlink(tmp_h5ad)
  unlink(py_file)
  clp_log("  Imported ", ncol(seu), " cells, ", nrow(seu), " genes")
  return(seu)
}

# ── Slingshot runner ─────────────────────────────────────────────────────────
clp_run_slingshot <- function(seu, lineage_name, tissue_name, out_dir) {
  sling_dir <- clp_ensure_dir(file.path(out_dir, "slingshot"))

  # Check if already done
  pt_path <- file.path(sling_dir, "slingshot_pseudotime.tsv")
  if (SKIP_EXISTING && file.exists(pt_path)) {
    clp_log("  Slingshot: reusing existing output")
    pt_tbl <- utils::read.delim(pt_path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
    sce <- readRDS(file.path(sling_dir, "slingshot_sce.rds"))
    # Reconstruct minimal result
    lineages_list <- slingshot::slingLineages(sce)
    pt_mat <- as.matrix(slingshot::slingPseudotime(sce))
    wt_mat <- as.matrix(slingshot::slingCurveWeights(sce))
    return(list(
      status = "reused",
      sce = sce,
      pseudotime_table = pt_tbl,
      pseudotime_mat = pt_mat,
      curve_weight_mat = wt_mat,
      lineages = lineages_list,
      output_dir = sling_dir
    ))
  }

  clp_log("  Slingshot: running on L3 clusters via UMAP...")

  # Validate cluster column
  if (!CLUSTER_COL %in% colnames(seu@meta.data)) {
    clp_log("  Slingshot: ERROR - cluster column '", CLUSTER_COL, "' not found")
    return(list(status = "error", error = paste("Missing cluster column:", CLUSTER_COL)))
  }
  # Ensure PCA + UMAP exist
  if (!"pca" %in% names(seu@reductions)) {
    clp_log("  Slingshot: running PCA...")
    seu <- ScaleData(seu, verbose = FALSE)
    seu <- RunPCA(seu, npcs = min(30, ncol(seu) - 1), verbose = FALSE)
  }
  if (!REDUCTION_NAME %in% names(seu@reductions)) {
    clp_log("  Slingshot: running UMAP...")
    npcs <- min(30, ncol(Embeddings(seu, "pca")))
    seu <- RunUMAP(seu, dims = 1:npcs, verbose = FALSE)
  }

  n_l3 <- length(unique(seu@meta.data[[CLUSTER_COL]]))
  clp_log("  Slingshot: ", n_l3, " L3 clusters, ", ncol(seu), " cells")

  # Handle too-few-clusters edge case
  if (n_l3 < 2) {
    clp_log("  Slingshot: SKIP - fewer than 2 L3 clusters, cannot fit trajectory")
    return(list(status = "skip", reason = "too_few_clusters", n_clusters = n_l3))
  }

  res <- tryCatch({
    smcti_run_slingshot_analysis(
      seurat_obj = seu,
      assay_name = ASSAY_NAME,
      reduction_name = REDUCTION_NAME,
      cluster_col = CLUSTER_COL,
      start_cluster = NULL,
      end_clusters = NULL,
      meta_cols = intersect(c("tissue", "sample", "cell_type_L2", "cell_type_L1", "dataset"),
                            colnames(seu@meta.data)),
      weight_threshold = 0.5
    )
  }, error = function(e) {
    clp_log("  Slingshot: ERROR - ", conditionMessage(e))
    return(list(status = "error", error = conditionMessage(e)))
  })

  if (identical(res$status, "error") || is.null(res$sce)) {
    return(res)
  }

  # Save outputs
  clp_write_tsv(res$pseudotime_table, pt_path)
  clp_write_tsv(res$lineage_summary, file.path(sling_dir, "slingshot_lineage_summary.tsv"))
  clp_write_tsv(res$cluster_summary, file.path(sling_dir, "slingshot_cluster_summary.tsv"))
  saveRDS(res$sce, file.path(sling_dir, "slingshot_sce.rds"))

  # QC bundle
  qc_dir <- clp_ensure_dir(file.path(sling_dir, "qc"))
  fig_dir <- clp_ensure_dir(file.path(sling_dir, "figures"))

  tryCatch({
    smcti_write_qc_bundle(res, output_dir = qc_dir, fig_dir = fig_dir,
                          context_cols = intersect(c("sample", "tissue"), colnames(res$pseudotime_table)),
                          ambiguity_threshold = 0.2, weight_threshold = 0.5)
  }, error = function(e) clp_log("  Slingshot QC: WARNING - ", conditionMessage(e)))

  # Figures
  tryCatch({
    smcti_plot_slingshot_clusters(res$sce, res$cluster_labels,
                                   file.path(fig_dir, "slingshot_lineages_on_umap.pdf"),
                                   paste(LINEAGE_NAME, tissue_name, "Slingshot lineages"))
    for (lineage_name in colnames(res$pseudotime_mat)) {
      pt_vec <- res$pseudotime_mat[, lineage_name]
      smcti_plot_slingshot_pseudotime(res$sce, pt_vec,
                                       file.path(fig_dir, paste0("slingshot_pseudotime_", clp_sanitize(lineage_name), ".pdf")),
                                       paste(LINEAGE_NAME, tissue_name, lineage_name, "pseudotime"))
    }
  }, error = function(e) clp_log("  Slingshot figures: WARNING - ", conditionMessage(e)))

  res$status <- "ok"
  res$output_dir <- sling_dir
  clp_log("  Slingshot: done. ", nrow(res$lineage_summary), " lineages found.")
  return(res)
}

# ── Monocle3 runner ──────────────────────────────────────────────────────────
clp_run_monocle3 <- function(seu, lineage_name, tissue_name, out_dir) {
  m3_dir <- clp_ensure_dir(file.path(out_dir, "monocle3"))

  pt_path <- file.path(m3_dir, "monocle3_pseudotime.tsv")
  if (SKIP_EXISTING && file.exists(pt_path)) {
    clp_log("  Monocle3: reusing existing output")
    return(list(status = "reused", output_dir = m3_dir,
                pseudotime_table = utils::read.delim(pt_path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)))
  }

  clp_log("  Monocle3: running...")

  res <- tryCatch({
    # Build CDS from Seurat
    expr_mat <- GetAssayData(seu, assay = ASSAY_NAME, layer = "counts")
    cell_meta <- seu@meta.data
    gene_meta <- data.frame(gene_short_name = rownames(seu), row.names = rownames(seu), stringsAsFactors = FALSE)

    cds <- new_cell_data_set(expr_mat, cell_metadata = cell_meta, gene_metadata = gene_meta)

    # Use UMAP for trajectory
    if (REDUCTION_NAME %in% names(seu@reductions)) {
      umap_emb <- Embeddings(seu, REDUCTION_NAME)
      reducedDims(cds)[["UMAP"]] <- umap_emb
    } else {
      cds <- preprocess_cds(cds, num_dim = MONOCLE3_NUM_DIM)
      cds <- reduce_dimension(cds, reduction_method = "UMAP")
    }

    cds <- cluster_cells(cds, reduction_method = "UMAP")
    cds <- learn_graph(cds, use_partition = TRUE)

    # Root cells at lowest-dimension UMAP point (heuristic: early development state)
    umap_coords <- reducedDims(cds)[["UMAP"]]
    root_cells <- rownames(umap_coords)[which.min(umap_coords[, 1])]
    cds <- order_cells(cds, root_cells = root_cells)

    pt_vec <- pseudotime(cds)
    pt_tbl <- data.frame(
      cell_id = names(pt_vec),
      pseudotime = as.numeric(pt_vec),
      partition = as.character(cds@clusters[["UMAP"]]$partitions[names(pt_vec)]),
      cluster_label = as.character(seu@meta.data[names(pt_vec), CLUSTER_COL]),
      stringsAsFactors = FALSE, check.names = FALSE
    )

    clp_write_tsv(pt_tbl, pt_path)
    saveRDS(cds, file.path(m3_dir, "monocle3_cds.rds"))

    # Plot
    fig_dir <- clp_ensure_dir(file.path(m3_dir, "figures"))
    pdf(file.path(fig_dir, "monocle3_trajectory_umap.pdf"), width = 10, height = 8)
    plot_cells(cds, color_cells_by = "pseudotime", label_cell_groups = FALSE,
               label_leaves = FALSE, label_branch_points = FALSE, graph_label_size = 1.5)
    dev.off()

    clp_log("  Monocle3: done. ", sum(is.finite(pt_vec)), " cells with pseudotime.")
    list(status = "ok", output_dir = m3_dir, pseudotime_table = pt_tbl, cds = cds)
  }, error = function(e) {
    clp_log("  Monocle3: ERROR - ", conditionMessage(e))
    list(status = "error", output_dir = m3_dir, error = conditionMessage(e))
  })

  return(res)
}

# ── PAGA runner ──────────────────────────────────────────────────────────────
clp_build_paga_py <- function(h5ad_path, tissue_name, cluster_col, paga_dir) {
  lines <- c(
    "import scanpy as sc",
    "import pandas as pd",
    "import numpy as np",
    "import json",
    sprintf("adata = sc.read_h5ad(r'%s', backed='r')", h5ad_path),
    sprintf("mask = adata.obs['tissue'] == r'%s'", tissue_name),
    "adata_sub = adata[mask].to_memory()",
    "if 'X_pca' not in adata_sub.obsm:",
    "    sc.pp.pca(adata_sub, n_comps=30)",
    "sc.pp.neighbors(adata_sub, use_rep='X_pca', n_neighbors=30)",
    sprintf("sc.tl.paga(adata_sub, groups=r'%s')", cluster_col),
    "conn = adata_sub.uns['paga']['connectivities'].toarray()",
    sprintf("cats = list(adata_sub.obs[r'%s'].cat.categories)", cluster_col),
    sprintf("pd.DataFrame(conn, index=cats, columns=cats).to_csv(r'%s')", file.path(paga_dir, "paga_connectivities.csv")),
    sprintf("manifest = {'groupby_key': r'%s', 'n_groups': len(cats), 'n_edges': int((conn > 0).sum()), 'connectivity_csv': r'%s'}", cluster_col, file.path(paga_dir, "paga_connectivities.csv")),
    sprintf("json.dump(manifest, open(r'%s', 'w'))", file.path(paga_dir, "paga_manifest.json")),
    "print(json.dumps(manifest))"
  )
  py_file <- file.path(paga_dir, "run_paga.py")
  writeLines(lines, con = py_file)
  Sys.chmod(py_file, "0755")
  return(py_file)
}

clp_run_paga <- function(seu, lineage_name, tissue_name, out_dir, h5ad_path) {
  paga_dir <- clp_ensure_dir(file.path(out_dir, "paga"))

  edge_path <- file.path(paga_dir, "paga_connectivities.csv")
  if (SKIP_EXISTING && file.exists(edge_path)) {
    clp_log("  PAGA: reusing existing output")
    conn <- as.matrix(utils::read.csv(edge_path, row.names = 1))
    return(list(status = "reused", output_dir = paga_dir,
                topology_packet = list(n_groups = nrow(conn), n_edges = sum(conn > 0))))
  }

  clp_log("  PAGA: running via Python helper...")
  py_file <- clp_build_paga_py(h5ad_path, tissue_name, CLUSTER_COL, paga_dir)
  status <- system2(PYTHON_BIN, args = py_file, stdout = TRUE, stderr = TRUE)
  writeLines(py_lines, con = py_file)
  status <- system2(PYTHON_BIN, args = py_file, stdout = TRUE, stderr = TRUE)

  if (file.exists(edge_path)) {
    conn <- as.matrix(utils::read.csv(edge_path, row.names = 1))
    clp_log("  PAGA: done. ", nrow(conn), " groups, ", sum(conn > 0), " edges.")
    return(list(status = "ok", output_dir = paga_dir,
                topology_packet = list(n_groups = nrow(conn), n_edges = sum(conn > 0))))
  } else {
    clp_log("  PAGA: ERROR - ", paste(status, collapse = "; "))
    return(list(status = "error", output_dir = paga_dir, error = paste(status, collapse = "; ")))
  }
}

# ── Gene trend heatmap ───────────────────────────────────────────────────────
clp_run_gene_trends <- function(seu, slingshot_res, monocle3_res, lineage_name, tissue_name, out_dir) {
  trend_dir <- clp_ensure_dir(file.path(out_dir, "gene_trends"))

  # Select top dynamic genes from Slingshot
  clp_log("  GeneTrends: selecting dynamic genes...")

  # Use Slingshot pseudotime to find correlated genes
  if (identical(slingshot_res$status, "ok") || identical(slingshot_res$status, "reused")) {
    pt_tbl <- slingshot_res$pseudotime_table

    # Get primary pseudotime column
    pt_cols <- grep("_pseudotime$", colnames(pt_tbl), value = TRUE)
    if (length(pt_cols) > 0) {
      primary_pt_col <- pt_cols[1]  # Use first lineage pseudotime

      # Get expression matrix
      expr <- GetAssayData(seu, assay = ASSAY_NAME, layer = "data")

      # Filter genes: exclude IG, MT, RP, lncRNA, ENSG-prefixed
      valid_genes <- rownames(expr)[!grepl("^(IG[HKL]|MT-|MTRNR|RP[SL]|ENSG|AC\\d+\\.|AL\\d+\\.|LINC|MIR|SNOR|SCARNA)", rownames(expr))]

      # Compute Spearman correlation with pseudotime for each gene
      cells_use <- intersect(pt_tbl$cell_id, colnames(expr))
      cells_use <- cells_use[!is.na(pt_tbl[match(cells_use, pt_tbl$cell_id), primary_pt_col])]

      if (length(cells_use) >= 50) {
        pt_vals <- pt_tbl[match(cells_use, pt_tbl$cell_id), primary_pt_col]
        pt_vals <- as.numeric(pt_vals)

        # Sample genes if too many
        genes_sample <- valid_genes
        if (length(genes_sample) > 5000) {
          # Pre-filter: keep genes expressed in >=10% of cells
          gene_expr_frac <- Matrix::rowSums(expr[genes_sample, cells_use] > 0) / length(cells_use)
          genes_sample <- genes_sample[gene_expr_frac >= 0.1]
          if (length(genes_sample) > 5000) {
            genes_sample <- sample(genes_sample, 5000)
          }
        }

        # Fast matrix-based Spearman correlation (Pearson on ranks)
        expr_sub <- as.matrix(expr[genes_sample, cells_use, drop = FALSE])
        pt_ranked <- rank(pt_vals, ties.method = "average")
        gene_ranks <- t(apply(expr_sub, 1, function(x) rank(x, ties.method = "average")))
        pt_c <- pt_ranked - mean(pt_ranked)
        gene_c <- gene_ranks - rowMeans(gene_ranks)
        cors <- as.numeric((gene_c %*% pt_c) / (sqrt(rowSums(gene_c^2)) * sqrt(sum(pt_c^2))))
        names(cors) <- rownames(gene_c)
        cors[is.na(cors)] <- 0

        # Select top N by absolute correlation
        top_genes <- names(sort(abs(cors), decreasing = TRUE))[1:min(MAX_TREND_GENES, sum(abs(cors) > 0.1))]
        top_genes <- top_genes[!is.na(top_genes)]

        clp_log("  GeneTrends: selected ", length(top_genes), " dynamic genes")
        clp_write_tsv(data.frame(gene = top_genes, spearman_rho = cors[top_genes], stringsAsFactors = FALSE),
                       file.path(trend_dir, "dynamic_genes_spearman.tsv"))
      } else {
        clp_log("  GeneTrends: insufficient cells (", length(cells_use), ") for correlation")
        top_genes <- head(valid_genes, MAX_TREND_GENES)
      }
    } else {
      top_genes <- head(VariableFeatures(seu), MAX_TREND_GENES)
    }
  } else {
    top_genes <- head(VariableFeatures(seu), MAX_TREND_GENES)
  }

  if (length(top_genes) == 0) {
    clp_log("  GeneTrends: no genes selected, skipping")
    return(list(status = "no_genes"))
  }

  # Generate Slingshot gene trends
  sling_trend_res <- NULL
  if ((identical(slingshot_res$status, "ok") || identical(slingshot_res$status, "reused")) &&
      !is.null(slingshot_res$pseudotime_table)) {
    clp_log("  GeneTrends: generating Slingshot gene×pseudotime trends...")
    sling_trend_res <- tryCatch({
      smcti_write_gene_pseudotime_trend_bundle(
        seurat_obj = seu,
        pseudotime_table = slingshot_res$pseudotime_table,
        output_dir = clp_ensure_dir(file.path(out_dir, "slingshot", "gene_trends")),
        assay_name = ASSAY_NAME,
        method_name = "Slingshot",
        gene_panel = top_genes,
        cluster_col = CLUSTER_COL,
        phenotype_col = "tissue",
        max_genes = length(top_genes)
      )
    }, error = function(e) {
      clp_log("  GeneTrends Slingshot: ERROR - ", conditionMessage(e))
      NULL
    })
  }

  # Generate Monocle3 gene trends
  m3_trend_res <- NULL
  if ((identical(monocle3_res$status, "ok") || identical(monocle3_res$status, "reused")) &&
      !is.null(monocle3_res$pseudotime_table)) {
    clp_log("  GeneTrends: generating Monocle3 gene×pseudotime trends...")
    m3_trend_res <- tryCatch({
      smcti_write_gene_pseudotime_trend_bundle(
        seurat_obj = seu,
        pseudotime_table = monocle3_res$pseudotime_table,
        output_dir = clp_ensure_dir(file.path(out_dir, "monocle3", "gene_trends")),
        assay_name = ASSAY_NAME,
        method_name = "Monocle3",
        gene_panel = top_genes,
        cluster_col = CLUSTER_COL,
        phenotype_col = "tissue",
        max_genes = length(top_genes)
      )
    }, error = function(e) {
      clp_log("  GeneTrends Monocle3: ERROR - ", conditionMessage(e))
      NULL
    })
  }

  # Generate combined heatmap
  clp_log("  GeneTrends: generating pseudotime×gene heatmap...")
  tryCatch({
    clp_gene_pseudotime_heatmap(seu, slingshot_res, top_genes,
                                 file.path(trend_dir, "gene_pseudotime_heatmap.pdf"),
                                 paste(LINEAGE_NAME, tissue_name, "Gene×Pseudotime Heatmap"))
  }, error = function(e) clp_log("  GeneTrends heatmap: WARNING - ", conditionMessage(e)))

  list(status = "ok", slingshot = sling_trend_res, monocle3 = m3_trend_res, genes = top_genes)
}

# ── Gene×pseudotime heatmap ──────────────────────────────────────────────────
clp_gene_pseudotime_heatmap <- function(seu, slingshot_res, genes, output_path, title_text) {
  if (!requireNamespace("ComplexHeatmap", quietly = TRUE) &&
      !requireNamespace("pheatmap", quietly = TRUE)) {
    clp_log("  Heatmap: no heatmap package available, using base R")
    return(invisible(NULL))
  }

  pt_tbl <- slingshot_res$pseudotime_table
  pt_cols <- grep("_pseudotime$", colnames(pt_tbl), value = TRUE)
  if (length(pt_cols) == 0) return(invisible(NULL))

  primary_pt_col <- pt_cols[1]

  # Order cells by pseudotime
  cells_ordered <- pt_tbl$cell_id[order(as.numeric(pt_tbl[[primary_pt_col]]), na.last = NA)]
  cells_ordered <- intersect(cells_ordered, colnames(seu))

  if (length(cells_ordered) < 20) return(invisible(NULL))

  # Get expression for selected genes
  genes_use <- intersect(genes, rownames(seu))
  if (length(genes_use) < 3) return(invisible(NULL))

  expr <- GetAssayData(seu, assay = ASSAY_NAME, layer = "data")[genes_use, cells_ordered, drop = FALSE]

  # Bin cells for smoother heatmap (max 200 columns)
  n_bins <- min(200, length(cells_ordered))
  bin_size <- max(1, floor(length(cells_ordered) / n_bins))
  bin_starts <- seq(1, length(cells_ordered), by = bin_size)
  binned_expr <- matrix(NA, nrow = length(genes_use), ncol = length(bin_starts))
  rownames(binned_expr) <- genes_use
  colnames(binned_expr) <- paste0("bin", seq_along(bin_starts))

  for (i in seq_along(bin_starts)) {
    idx <- bin_starts[i]:min(bin_starts[i] + bin_size - 1, length(cells_ordered))
    binned_expr[, i] <- Matrix::rowMeans(expr[, idx, drop = FALSE])
  }

  # Z-score normalize per gene
  binned_z <- t(scale(t(binned_expr)))
  binned_z[is.na(binned_z)] <- 0

  # Use pheatmap if available, otherwise ComplexHeatmap
  if (requireNamespace("pheatmap", quietly = TRUE)) {
    # Create pseudotime annotation
    bin_pt <- seq(0, 1, length.out = ncol(binned_z))
    ann_col <- data.frame(Pseudotime = bin_pt, row.names = colnames(binned_z))

    pdf(output_path, width = 12, height = max(6, length(genes_use) * 0.25))
    pheatmap::pheatmap(binned_z, cluster_rows = TRUE, cluster_cols = FALSE,
                        show_colnames = FALSE, main = title_text,
                        annotation_col = ann_col,
                        color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
                        fontsize_row = 8, border_color = NA)
    dev.off()
    clp_log("  Heatmap: saved to ", output_path)
  } else if (requireNamespace("ComplexHeatmap", quietly = TRUE)) {
    pdf(output_path, width = 12, height = max(6, length(genes_use) * 0.25))
    ht <- ComplexHeatmap::Heatmap(binned_z, name = "Z-score",
                                   cluster_rows = TRUE, cluster_columns = FALSE,
                                   show_column_names = FALSE,
                                   column_title = title_text,
                                   row_names_gp = grid::gpar(fontsize = 8))
    ComplexHeatmap::draw(ht)
    dev.off()
  }

  # Also save the binned matrix
  clp_write_tsv(as.data.frame(binned_z), sub("\\.pdf$", "_binned_matrix.tsv", output_path))

  invisible(output_path)
}

# ── Cross-method summary ─────────────────────────────────────────────────────
clp_write_cross_method_summary <- function(slingshot_res, monocle3_res, paga_res, out_dir, tissue_name) {
  sling_summary <- NULL
  if (!is.null(slingshot_res) && (identical(slingshot_res$status, "ok") || identical(slingshot_res$status, "reused"))) {
    sling_summary <- list(
      pseudotime_table = slingshot_res$pseudotime_table,
      pseudotime_mat = slingshot_res$pseudotime_mat,
      curve_weight_mat = slingshot_res$curve_weight_mat,
      lineage_summary = slingshot_res$lineage_summary,
      cluster_col = CLUSTER_COL,
      reduction_name = REDUCTION_NAME,
      status = "ok"
    )
  }

  m3_summary <- if (!is.null(monocle3_res) && (identical(monocle3_res$status, "ok") || identical(monocle3_res$status, "reused"))) {
    list(status = "ok", pseudotime_table = monocle3_res$pseudotime_table)
  } else {
    list(status = if (is.null(monocle3_res)) "not_run" else monocle3_res$status)
  }

  paga_summary <- if (!is.null(paga_res) && (identical(paga_res$status, "ok") || identical(paga_res$status, "reused"))) {
    paga_res
  } else {
    list(status = if (is.null(paga_res)) "not_run" else paga_res$status)
  }

  summary_df <- tryCatch({
    if (!is.null(sling_summary)) {
      smcti_build_cross_method_summary(sling_summary, m3_summary, NULL, paga_summary)
    } else {
      data.frame(method = c("Slingshot", "Monocle3", "PAGA"),
                 status = c("not_run", "not_run", "not_run"),
                 n_cells = NA_integer_, stringsAsFactors = FALSE)
    }
  }, error = function(e) {
    data.frame(method = c("Slingshot", "Monocle3", "PAGA"),
               status = c("error", "error", "error"),
               error = conditionMessage(e), stringsAsFactors = FALSE)
  })

  summary_df$lineage <- LINEAGE_NAME
  summary_df$tissue <- tissue_name
  summary_df$n_total_cells <- nrow(slingshot_res$pseudotime_table) %||% NA_integer_
  summary_df$n_l3_clusters <- length(unique(slingshot_res$pseudotime_table[[CLUSTER_COL]])) %||% NA_integer_

  clp_write_tsv(summary_df, file.path(out_dir, "cross_method_summary.tsv"))
  clp_log("  CrossMethod: summary written.")
  return(summary_df)
}

# ── Main driver ──────────────────────────────────────────────────────────────
clp_driver_main <- function() {
  cat("\n", strrep("=", 80), "\n", sep = "")
  cat("CROSS-LINEAGE PSEUDOTIME DRIVER\n")
  cat("Lineage: ", LINEAGE_NAME, "\n", sep = "")
  cat("H5AD:    ", H5AD_PATH, "\n", sep = "")
  cat("Output:  ", OUTPUT_BASE, "\n", sep = "")
  cat(strrep("=", 80), "\n\n", sep = "")

  # Setup
  lineage_dir <- clp_ensure_dir(file.path(OUTPUT_BASE, LINEAGE_NAME))
  LOG_FILE <<- file.path(lineage_dir, paste0("pseudotime_driver_", LINEAGE_NAME, ".log"))
  if (file.exists(LOG_FILE)) unlink(LOG_FILE)

  # Read tissue distribution from h5ad
  clp_log("Reading tissue distribution from h5ad...")
  sc <- import("scanpy")
  adata <- sc$read_h5ad(H5AD_PATH, backed = "r")

  tissue_counts <- table(as.character(adata$obs[["tissue"]]))
  clp_log("Tissue distribution:")
  for (tn in names(tissue_counts)) {
    clp_log("  ", tn, ": ", tissue_counts[tn], " cells")
  }

  # Filter tissues by minimum cells
  tissues_use <- names(tissue_counts)[tissue_counts >= MIN_CELLS]
  clp_log("Tissues with >= ", MIN_CELLS, " cells: ", paste(tissues_use, collapse = ", "))

  if (length(tissues_use) == 0) {
    clp_log("ERROR: No tissues meet the minimum cell threshold!")
    return(invisible(NULL))
  }

  # Pipeline run log
  run_log <- data.frame(
    lineage = LINEAGE_NAME,
    tissue = tissues_use,
    n_cells = as.integer(tissue_counts[tissues_use]),
    slingshot_status = NA_character_,
    slingshot_n_lineages = NA_integer_,
    monocle3_status = NA_character_,
    paga_status = NA_character_,
    gene_trends_status = NA_character_,
    n_dynamic_genes = NA_integer_,
    cross_method_cor = NA_real_,
    error_message = NA_character_,
    stringsAsFactors = FALSE
  )

  # Process each tissue
  for (i in seq_along(tissues_use)) {
    tissue_name <- tissues_use[i]
    cat("\n", strrep("-", 60), "\n", sep = "")
    clp_log("PROCESSING: ", LINEAGE_NAME, " / ", tissue_name, " (", i, "/", length(tissues_use), ")")
    cat(strrep("-", 60), "\n", sep = "")

    tissue_dir <- clp_ensure_dir(file.path(lineage_dir, clp_sanitize(tissue_name)))

    # Import subset
    seu <- tryCatch(
      clp_import_h5ad_subset(H5AD_PATH, tissue_name, ASSAY_NAME),
      error = function(e) {
        clp_log("FATAL: Failed to import tissue subset - ", conditionMessage(e))
        NULL
      }
    )

    if (is.null(seu) || ncol(seu) < MIN_CELLS) {
      run_log$slingshot_status[i] <- "import_failed"
      run_log$error_message[i] <- "Import failed or insufficient cells"
      next
    }

    run_log$n_cells[i] <- ncol(seu)
    clp_log("Loaded ", ncol(seu), " cells for tissue='", tissue_name, "'")

    # 1. Slingshot
    slingshot_res <- NULL
    if (RUN_SLINGSHOT) {
      slingshot_res <- clp_run_slingshot(seu, LINEAGE_NAME, tissue_name, tissue_dir)
      run_log$slingshot_status[i] <- slingshot_res$status
      if (!is.null(slingshot_res$lineage_summary)) {
        run_log$slingshot_n_lineages[i] <- nrow(slingshot_res$lineage_summary)
      }
      if (identical(slingshot_res$status, "error")) {
        run_log$error_message[i] <- paste0("Slingshot: ", slingshot_res$error)
      }
    }

    # 2. Monocle3
    monocle3_res <- NULL
    if (RUN_MONOCLE3) {
      monocle3_res <- clp_run_monocle3(seu, LINEAGE_NAME, tissue_name, tissue_dir)
      run_log$monocle3_status[i] <- monocle3_res$status
    }

    # 3. PAGA
    paga_res <- NULL
    if (RUN_PAGA && ncol(seu) >= 100) {
      paga_res <- clp_run_paga(seu, LINEAGE_NAME, tissue_name, tissue_dir, H5AD_PATH)
      run_log$paga_status[i] <- paga_res$status
    } else if (RUN_PAGA) {
      run_log$paga_status[i] <- "skipped_too_few_cells"
    }

    # 4. Cross-method summary
    summary_df <- clp_write_cross_method_summary(slingshot_res, monocle3_res, paga_res, tissue_dir, tissue_name)
    # Extract correlation
    if ("cluster_median_rank_cor_vs_slingshot" %in% colnames(summary_df)) {
      m3_row <- summary_df[summary_df$method == "Monocle3", ]
      if (nrow(m3_row) == 1 && !is.na(m3_row$cluster_median_rank_cor_vs_slingshot)) {
        run_log$cross_method_cor[i] <- m3_row$cluster_median_rank_cor_vs_slingshot
      }
    }

    # 5. Gene trends (after cross-method summary so we can use pseudotime)
    if (RUN_GENE_TRENDS) {
      trend_res <- clp_run_gene_trends(seu, slingshot_res, monocle3_res, LINEAGE_NAME, tissue_name, tissue_dir)
      run_log$gene_trends_status[i] <- trend_res$status
      if (!is.null(trend_res$genes)) {
        run_log$n_dynamic_genes[i] <- length(trend_res$genes)
      }
    }

    # Clean up
    rm(seu)
    gc()
    clp_log("COMPLETED: ", LINEAGE_NAME, " / ", tissue_name)
  }

  # Write run log
  clp_write_tsv(run_log, file.path(lineage_dir, paste0("pipeline_run_log_", LINEAGE_NAME, ".tsv")))

  clp_log("\n=== PIPELINE COMPLETE FOR ", LINEAGE_NAME, " ===")
  clp_log("Tissues processed: ", nrow(run_log))
  clp_log("Slingshot successes: ", sum(run_log$slingshot_status %in% c("ok", "reused"), na.rm = TRUE))
  clp_log("Monocle3 successes: ", sum(run_log$monocle3_status %in% c("ok", "reused"), na.rm = TRUE))

  invisible(run_log)
}

# ── Auto-run if not sourced ──────────────────────────────────────────────────
`%||%` <- function(x, y) if (is.null(x)) y else x

if (sys.nframe() == 0L) {
  # Running as script - validate inputs
  if (!exists("H5AD_PATH") || !file.exists(H5AD_PATH)) {
    stop("H5AD_PATH must be set to a valid h5ad file path")
  }
  clp_driver_main()
}
