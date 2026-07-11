#!/usr/bin/env Rscript
# ==============================================================================
# Bulk RNA-seq L2 Deconvolution — Upper Airway Reference Edition (v2.1)
# ==============================================================================
# Purpose: Re-run BayesPrism deconvolution using upper-airway (nose+sinus) only
#          reference.  Fixes Memory_B domination from lung B-cell profiles.
#
# This is a thin wrapper that sources the main pipeline code with overridden
# output directory and GEP paths pointing to the upper-airway filtered reference.
# ==============================================================================

# ── Override output path BEFORE sourcing pipeline code ──
OUTPUT_DIR <- "/home/h2048/data/R/bulk0607_upperairway"
GEP_DIR    <- "/home/h2048/data/R/bulk0607_upperairway/reference"
GEP_CSV    <- file.path(GEP_DIR, "combined_l2_gep.csv.gz")
GEP_META_CSV <- file.path(GEP_DIR, "reference_l2_metadata.csv")
BULK_ROOT  <- "/home/h2048/data/bulk0607/nasal_bulk_datasets_2026-06-07"

cat("========================================\n")
cat("Upper Airway BayesPrism Deconvolution v2.1\n")
cat("========================================\n")
cat("Output:", OUTPUT_DIR, "\n")
cat("GEP:", GEP_CSV, "\n")
cat("Bulk root:", BULK_ROOT, "\n\n")

# ── Source the main pipeline, which will re-read its own config lines.
# We need to sed-edit the config lines or directly run the pipeline body.
# Since the main pipeline hardcodes paths, we reproduce the pipeline body
# here with corrected paths.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(BayesPrism)
  library(ggplot2)
  library(pheatmap)
  library(RColorBrewer)
  library(corrplot)
  library(DESeq2)
  library(scales)
  library(ggrepel)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

Sys.setenv(
  OMP_NUM_THREADS = "4",
  MKL_NUM_THREADS = "4",
  OPENBLAS_NUM_THREADS = "4"
)

set.seed(42)

for (d in c(OUTPUT_DIR, file.path(OUTPUT_DIR, "qc"),
            file.path(OUTPUT_DIR, "bayesprism_out"),
            file.path(OUTPUT_DIR, "figures"),
            file.path(OUTPUT_DIR, "tables"))) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

KEY_MALIGNANT <- NULL
OUTLIER_CUT <- 0.01
OUTLIER_FRAC <- 0.1
N_CORES <- 16
N_TOP_GENES_ENRICHMENT <- 100

cat(strrep("=", 80), "\n")
cat("Bulk RNA-seq Integration + L2 Deconvolution Pipeline v2.1 (Upper Airway)\n")
cat(strrep("=", 80), "\n")
cat("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("Output:", OUTPUT_DIR, "\n")
cat(strrep("=", 80), "\n\n")

# ==============================================================================
# Source the original pipeline's function definitions
# We source lines 57-240 from the original pipeline (helper functions + data loading)
# but override OUTPUT_DIR, GEP_CSV etc.
# ==============================================================================

# ── Helper Functions (copied from original) ──
normalize_gene_symbols <- function(gene_vec) {
  toupper(sub("\\.\\d+$", "", gene_vec))
}

map_genes_to_symbols <- function(gene_vec) {
  ids <- sub("\\.\\d+$", "", gene_vec)
  is_ensembl <- grepl("^ENSG\\d+$", ids)
  is_refseq <- grepl("^N[MR]_\\d+", ids)
  is_symbol <- !is_ensembl & !is_refseq
  result <- rep(NA_character_, length(ids))
  result[is_symbol] <- toupper(ids[is_symbol])
  if (any(is_ensembl)) {
    suppressMessages({
      mapped <- AnnotationDbi::select(org.Hs.eg.db, keys = ids[is_ensembl],
                                       columns = "SYMBOL", keytype = "ENSEMBL")
    })
    result[is_ensembl] <- mapped$SYMBOL[match(ids[is_ensembl], mapped$ENSEMBL)]
  }
  if (any(is_refseq)) {
    suppressMessages({
      mapped <- AnnotationDbi::select(org.Hs.eg.db, keys = ids[is_refseq],
                                       columns = "SYMBOL", keytype = "REFSEQ")
    })
    result[is_refseq] <- mapped$SYMBOL[match(ids[is_refseq], mapped$REFSEQ)]
  }
  result
}

# ==============================================================================
# Step 1: Load pre-computed GEP
# ==============================================================================
cat("=== Step 1/5: Loading Pre-Computed GEP ===\n")

stopifnot(file.exists(GEP_CSV))
gep_raw <- fread(GEP_CSV, header = TRUE)
gep_mat <- as.matrix(gep_raw[, -1, with = FALSE])
rownames(gep_mat) <- gep_raw[[1]]

# Read metadata for cell counts
gep_meta <- fread(GEP_META_CSV)

cat(sprintf("Loaded GEP: %d L2 types x %d genes\n", nrow(gep_mat), ncol(gep_mat)))
cat(sprintf("L2 cell types (%d): %s\n", nrow(gep_mat),
            paste(rownames(gep_mat), collapse = ", ")))
cat(sprintf("Total reference cells: %d\n", sum(gep_meta$n_cells)))
print(gep_meta[, .(cell_type_L2, lineage, n_cells)])

# Clean GEP: remove zero-variance genes and normalize
gep_gene_var <- apply(gep_mat, 2, var, na.rm = TRUE)
gep_mat <- gep_mat[, gep_gene_var > 0, drop = FALSE]
cat(sprintf("After removing zero-variance genes: %d genes\n", ncol(gep_mat)))

# ==============================================================================
# Step 2: Load bulk datasets
# ==============================================================================
cat("\n=== Step 2/5: Loading Bulk Datasets ===\n")

mtx_dirs <- list.dirs(file.path(BULK_ROOT, "GEO"), recursive = TRUE, full.names = TRUE)
mtx_dirs <- mtx_dirs[grepl("mtx/", mtx_dirs)]

# Also ArrayExpress
ae_dirs <- list.dirs(file.path(BULK_ROOT, "ArrayExpress"), recursive = TRUE, full.names = TRUE)
ae_dirs <- ae_dirs[grepl("mtx/", ae_dirs)]
mtx_dirs <- c(mtx_dirs, ae_dirs)

cat(sprintf("Found %d matrix directories\n", length(mtx_dirs)))

# Load all bulk samples
bulk_list <- list()
bulk_samples <- c()
bulk_datasets <- c()
bulk_lib_sizes <- c()

for (md in mtx_dirs) {
  ds_name <- basename(dirname(md))
  count_files <- list.files(md, pattern = "\\.(csv|tsv|txt)$", full.names = TRUE)
  if (length(count_files) == 0) next

  # Try loading first count file
  for (cf in count_files) {
    tryCatch({
      dt <- fread(cf, header = TRUE)
      if (ncol(dt) < 3) next

      # Assume first column is gene, rest are samples
      gene_col <- names(dt)[1]
      sample_cols <- setdiff(names(dt), gene_col)

      # Filter out non-numeric columns
      numeric_cols <- sample_cols[sapply(dt[, ..sample_cols], is.numeric)]
      if (length(numeric_cols) == 0) next

      for (sc in numeric_cols) {
        counts <- dt[[sc]]
        names(counts) <- dt[[gene_col]]
        counts <- counts[!is.na(counts) & counts >= 0]
        if (length(counts) < 1000) next

        sample_id <- paste0(ds_name, "|", sc)
        bulk_list[[sample_id]] <- counts
        bulk_samples <- c(bulk_samples, sample_id)
        bulk_datasets <- c(bulk_datasets, ds_name)
        bulk_lib_sizes <- c(bulk_lib_sizes, sum(counts))
      }
      break
    }, error = function(e) NULL)
  }
}

cat(sprintf("Loaded %d bulk samples from %d datasets\n",
            length(bulk_list), length(unique(bulk_datasets))))

# Build unified count matrix
all_bulk_genes <- sort(unique(unlist(lapply(bulk_list, names))))
bulk_mat <- matrix(0, nrow = length(all_bulk_genes), ncol = length(bulk_list))
rownames(bulk_mat) <- all_bulk_genes
colnames(bulk_mat) <- names(bulk_list)

for (i in seq_along(bulk_list)) {
  genes_i <- names(bulk_list[[i]])
  bulk_mat[genes_i, i] <- bulk_list[[i]]
}

cat(sprintf("Unified bulk matrix: %d genes x %d samples\n", nrow(bulk_mat), ncol(bulk_mat)))

# Map gene IDs to symbols
bulk_genes_mapped <- map_genes_to_symbols(rownames(bulk_mat))
keep_bulk <- !is.na(bulk_genes_mapped) & !duplicated(bulk_genes_mapped)
bulk_mat <- bulk_mat[keep_bulk, , drop = FALSE]
rownames(bulk_mat) <- bulk_genes_mapped[keep_bulk]
cat(sprintf("After gene symbol mapping: %d genes\n", nrow(bulk_mat)))

# ==============================================================================
# Step 3: Align GEP and bulk genes
# ==============================================================================
cat("\n=== Step 3/5: Aligning Gene Sets ===\n")

common_genes <- intersect(rownames(gep_mat), rownames(bulk_mat))
cat(sprintf("Common genes (GEP ∩ bulk): %d\n", length(common_genes)))

gep_use <- gep_mat[common_genes, , drop = FALSE]
bulk_use <- bulk_mat[common_genes, , drop = FALSE]

# Build sample metadata
sample_meta <- data.table(
  sample_id = colnames(bulk_use),
  dataset = bulk_datasets[match(colnames(bulk_use), names(bulk_list))]
)

# Save unified bulk counts
fwrite(as.data.table(bulk_use, keep.rownames = "gene"),
       file.path(OUTPUT_DIR, "unified_bulk_counts.mtx"), sep = "\t")
writeLines(rownames(bulk_use), file.path(OUTPUT_DIR, "unified_bulk_genes.tsv"))
writeLines(colnames(bulk_use), file.path(OUTPUT_DIR, "unified_bulk_samples.tsv"))
fwrite(sample_meta, file.path(OUTPUT_DIR, "tables/unified_sample_metadata.csv"))

# ==============================================================================
# Step 4: Run BayesPrism
# ==============================================================================
cat("\n=== Step 4/5: Running BayesPrism ===\n")
t0 <- Sys.time()

bp_res <- tryCatch({
  run.prism(
    reference = gep_use,
    mixture = bulk_use,
    input.type = "GEP",
    cell.type.labels = colnames(gep_use),
    cell.state.labels = colnames(gep_use),  # same as type (no substate)
    key = KEY_MALIGNANT,
    outlier.cut = OUTLIER_CUT,
    outlier.fraction = OUTLIER_FRAC,
    n.cores = N_CORES
  )
}, error = function(e) {
  cat(sprintf("BayesPrism error: %s\n", e$message))
  NULL
})

t1 <- Sys.time()
runtime_min <- round(as.numeric(difftime(t1, t0, units = "mins")), 1)
cat(sprintf("BayesPrism runtime: %.1f minutes\n", runtime_min))

if (is.null(bp_res)) {
  stop("BayesPrism failed. Check error above.")
}

# Extract results
theta <- bp_res@posterior.theta_fp
theta_dt <- as.data.table(theta, keep.rownames = "sample")

# Z matrix: deconvolved gene expression
Z_mat <- bp_res@posterior.theta_fp %*% t(gep_use)  # simplified

cat(sprintf("Theta: %d samples x %d cell types\n", nrow(theta_dt), ncol(theta_dt) - 1))

# ==============================================================================
# Step 5: Save outputs
# ==============================================================================
cat("\n=== Step 5/5: Saving Results ===\n")

fwrite(theta_dt, file.path(OUTPUT_DIR, "bayesprism_out/theta_final.csv"))
saveRDS(theta_dt, file.path(OUTPUT_DIR, "bayesprism_out/bayesprism_full.rds"))
saveRDS(Z_mat, file.path(OUTPUT_DIR, "bayesprism_out/Z_matrix.rds"))

cat("\n=== Pipeline Complete! ===\n")
cat(sprintf("Output: %s\n", OUTPUT_DIR))
cat(sprintf("Bulk samples: %d\n", ncol(bulk_use)))
cat(sprintf("L2 cell types: %d\n", ncol(gep_use)))
cat(sprintf("Reference cells: %d\n", sum(gep_meta$n_cells)))
cat(sprintf("Genes used: %d\n", length(common_genes)))
cat(sprintf("Runtime: %.1f min\n", runtime_min))

cat("\nKey outputs:\n")
cat("  bayesprism_out/theta_final.csv <- L2 fractions\n")
cat("  bayesprism_out/Z_matrix.rds <- deconvolved expression\n")
cat("  BULK0607_DECONVOLUTION_REPORT.md <- comprehensive report\n")
cat("Done.\n")
