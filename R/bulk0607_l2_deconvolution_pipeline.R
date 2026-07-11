#!/usr/bin/env Rscript
# ==============================================================================
# Bulk RNA-seq Integration + QC + BayesPrism L2 Deconvolution Pipeline (v2.0)
# ==============================================================================
# Purpose: Integrate 12 nasal bulk RNA-seq datasets, run QC, then deconvolve
#          into L2 cell types using the largest single-cell reference atlas.
#
# GEP (Gene Expression Profile) is pre-computed by:
#   script/py/precompute_l2_gep_for_bayesprism.py
# Source: 7 full-gene lineage h5ad files (423K cells, 25 L2 types, 57K genes)
#
# Output: /home/h2048/data/R/bulk0607/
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

# Thread limiting
Sys.setenv(
  OMP_NUM_THREADS = "4",
  MKL_NUM_THREADS = "4",
  OPENBLAS_NUM_THREADS = "4"
)

set.seed(42)

# ==============================================================================
# 0. Configuration
# ==============================================================================

BULK_ROOT <- "/home/h2048/data/bulk0607/nasal_bulk_datasets_2026-06-07"
OUTPUT_DIR <- "/home/h2048/data/R/bulk0607"
GEP_DIR <- file.path(OUTPUT_DIR, "reference")
GEP_CSV <- file.path(GEP_DIR, "combined_l2_gep.csv.gz")
GEP_META_CSV <- file.path(GEP_DIR, "reference_l2_metadata.csv")

for (d in c(OUTPUT_DIR, file.path(OUTPUT_DIR, "qc"),
            file.path(OUTPUT_DIR, "bayesprism_out"),
            file.path(OUTPUT_DIR, "figures"),
            file.path(OUTPUT_DIR, "tables"))) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

# BayesPrism parameters
KEY_MALIGNANT <- NULL
OUTLIER_CUT <- 0.01
OUTLIER_FRAC <- 0.1
N_CORES <- 16  # memory-safe; 64 cores OOM-killed
N_TOP_GENES_ENRICHMENT <- 100

cat("\n")
cat(strrep("=", 80), "\n", sep = "")
cat("Bulk RNA-seq Integration + L2 Deconvolution Pipeline v2.0\n")
cat(strrep("=", 80), "\n", sep = "")
cat("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("Output:", OUTPUT_DIR, "\n")
cat(strrep("=", 80), "\n\n", sep = "")

# ==============================================================================
# 1. Helper Functions
# ==============================================================================

normalize_gene_symbols <- function(gene_vec) {
  toupper(sub("\\.\\d+$", "", gene_vec))
}

# Map diverse gene IDs (Ensembl, RefSeq, symbols) to unified gene symbols
# Uses org.Hs.eg.db for Ensembl/RefSeq → Symbol; preserves symbols as-is
map_genes_to_symbols <- function(gene_vec) {
  # Strip version suffixes first
  ids <- sub("\\.\\d+$", "", gene_vec)

  # Classify ID types
  is_ensembl <- grepl("^ENSG\\d+$", ids)
  is_refseq <- grepl("^N[MR]_\\d+", ids)
  is_symbol <- !is_ensembl & !is_refseq

  result <- rep(NA_character_, length(ids))
  result[is_symbol] <- toupper(ids[is_symbol])

  # Map Ensembl → Symbol
  if (any(is_ensembl)) {
    ensembl_ids <- ids[is_ensembl]
    suppressMessages({
      mapped <- AnnotationDbi::select(
        org.Hs.eg.db,
        keys = ensembl_ids,
        columns = "SYMBOL",
        keytype = "ENSEMBL",
        multiVals = "first"
      )
    })
    ensembl_map <- setNames(mapped$SYMBOL, mapped$ENSEMBL)
    result[is_ensembl] <- ensembl_map[ensembl_ids]
  }

  # Map RefSeq → Symbol
  if (any(is_refseq)) {
    refseq_ids <- ids[is_refseq]
    suppressMessages({
      mapped <- AnnotationDbi::select(
        org.Hs.eg.db,
        keys = refseq_ids,
        columns = "SYMBOL",
        keytype = "REFSEQ",
        multiVals = "first"
      )
    })
    refseq_map <- setNames(mapped$SYMBOL, mapped$REFSEQ)
    result[is_refseq] <- refseq_map[refseq_ids]
  }

  # Replace NAs with original IDs (keep genes that couldn't be mapped)
  na_idx <- is.na(result)
  result[na_idx] <- toupper(ids[na_idx])

  result
}

filter_technical_genes <- function(gene_vec) {
  bad <- grepl("^MT-", gene_vec) |
    grepl("^RPS", gene_vec) |
    grepl("^RPL", gene_vec) |
    grepl("^MRPS", gene_vec) |
    grepl("^MRPL", gene_vec) |
    grepl("^HBA", gene_vec) |
    grepl("^HBB", gene_vec) |
    grepl("^HBG", gene_vec) |
    grepl("^HBD", gene_vec) |
    grepl("^HBE", gene_vec) |
    grepl("^HSPA", gene_vec) |
    grepl("^HSPB", gene_vec) |
    grepl("^DNAJ", gene_vec) |
    gene_vec %in% c("MALAT1", "NEAT1", "XIST")
  !bad
}

# Fast duplicate removal: for duplicated gene symbols, keep first occurrence
remove_duplicate_genes <- function(mat) {
  g <- rownames(mat)
  dup_idx <- which(duplicated(g))
  if (length(dup_idx) == 0) return(mat)
  message(sprintf("  Removed %d duplicate genes", length(dup_idx)))
  mat[-dup_idx, , drop = FALSE]
}

load_mtx_dir <- function(mtx_dir) {
  mtx_file <- file.path(mtx_dir, "matrix.mtx")
  barcodes_file <- file.path(mtx_dir, "barcodes.tsv")
  features_file <- file.path(mtx_dir, "features.tsv")

  stopifnot(file.exists(mtx_file))
  stopifnot(file.exists(barcodes_file))
  stopifnot(file.exists(features_file))

  mat <- Matrix::readMM(mtx_file)
  barcodes <- fread(barcodes_file, header = FALSE)[[1]]
  features <- fread(features_file, header = FALSE)

  if (ncol(features) >= 2) {
    raw_genes <- features[[2]]
  } else {
    raw_genes <- features[[1]]
  }

  # Validate: gene identifiers should look like real genes, not metadata
  # Gene types like "protein_coding", "miRNA" are not gene symbols
  raw_genes_clean <- sub("\\.\\d+$", "", raw_genes)
  is_ensembl_like <- grepl("^ENSG\\d+$", raw_genes_clean)
  is_refseq_like <- grepl("^N[MR]_\\d+", raw_genes_clean)
  is_gene_type_like <- raw_genes_clean %in% c(
    "protein_coding", "miRNA", "lincRNA", "lncRNA", "snRNA", "snoRNA",
    "rRNA", "misc_RNA", "processed_pseudogene", "unprocessed_pseudogene",
    "transcribed_unprocessed_pseudogene", "transcribed_processed_pseudogene",
    "TEC", "IG_C_gene", "IG_V_gene", "TR_V_gene", "TR_C_gene"
  )

  n_gene_type <- sum(is_gene_type_like)
  if (n_gene_type > length(raw_genes) * 0.3) {
    stop(sprintf(
      "Likely corrupted features.tsv: %d/%d rows are gene types, not gene symbols. Skipping dataset.",
      n_gene_type, length(raw_genes)
    ))
  }

  # Map to gene symbols
  genes <- map_genes_to_symbols(raw_genes)
  n_mapped <- sum(!is.na(genes) & genes != toupper(sub("\\.\\d+$", "", raw_genes)))
  message(sprintf("  Gene mapping: %d/%d mapped to symbols", n_mapped, length(genes)))

  colnames(mat) <- barcodes
  rownames(mat) <- genes
  mat
}

# ==============================================================================
# 2. Load Pre-Computed L2 GEP
# ==============================================================================

cat("=== Step 1/5: Loading Pre-Computed L2 GEP ===\n")

cat(sprintf("GEP file: %s\n", GEP_CSV))
stopifnot(file.exists(GEP_CSV))

# Load GEP: L2 types x genes
gep_raw <- fread(GEP_CSV, header = TRUE)
gep_genes <- colnames(gep_raw)[-1]  # first col is cell_type_L2
l2_types_orig <- gep_raw[[1]]
gep_mat <- as.matrix(gep_raw[, -1, with = FALSE])
rownames(gep_mat) <- l2_types_orig
colnames(gep_mat) <- gep_genes

cat(sprintf("Loaded GEP: %d L2 types x %d genes\n", nrow(gep_mat), ncol(gep_mat)))
cat(sprintf("L2 cell types (%d): %s\n", nrow(gep_mat),
            paste(rownames(gep_mat), collapse = ", ")))

# Load L2 metadata
if (file.exists(GEP_META_CSV)) {
  l2_meta <- fread(GEP_META_CSV)
  cat(sprintf("Total reference cells: %d\n", sum(l2_meta$n_cells)))
  print(l2_meta[, .(cell_type_L2, lineage, n_cells)])
}

# ==============================================================================
# 3. Load and Integrate Bulk RNA-seq Data
# ==============================================================================

cat("\n=== Step 2/5: Loading Bulk RNA-seq MTX Exports ===\n")

# Discover all MTX directories
mtx_dirs <- list.dirs(file.path(BULK_ROOT, "GEO"), recursive = TRUE, full.names = TRUE)
mtx_dirs <- mtx_dirs[basename(mtx_dirs) != "mtx" & grepl("/mtx/", mtx_dirs)]
ae_mtx_dirs <- list.dirs(file.path(BULK_ROOT, "ArrayExpress"), recursive = TRUE, full.names = TRUE)
ae_mtx_dirs <- ae_mtx_dirs[grepl("/mtx/", ae_mtx_dirs)]
mtx_dirs <- c(mtx_dirs, ae_mtx_dirs)

cat(sprintf("Found %d MTX directories\n", length(mtx_dirs)))

# Load each MTX directory
bulk_list <- list()
bulk_meta_list <- list()
sample_to_dataset <- character(0)

for (mtx_dir in mtx_dirs) {
  parts <- strsplit(mtx_dir, "/")[[1]]
  dataset_id <- parts[length(parts)]
  cat(sprintf("\n--- %s ---\n", dataset_id))

  tryCatch({
    mat <- load_mtx_dir(mtx_dir)
    cat(sprintf("  Loaded: %d genes x %d samples\n", nrow(mat), ncol(mat)))

    bulk_list[[dataset_id]] <- mat
    bulk_meta_list[[dataset_id]] <- list(
      dataset = dataset_id,
      n_genes = nrow(mat),
      n_samples = ncol(mat),
      sample_ids = colnames(mat)
    )
  }, error = function(e) {
    cat(sprintf("  [ERROR] %s: %s\n", dataset_id, e$message))
  })
  gc()
}

cat(sprintf("\nLoaded %d / %d datasets\n", length(bulk_list), length(mtx_dirs)))

# Integrate: use genes present in GEP reference AND widely across bulk datasets
cat("\n=== Step 3/5: Integrating Bulk Expression Matrices ===\n")

# First, remove duplicates and find genes per dataset
bulk_genes_clean_list <- list()
for (ds in names(bulk_list)) {
  mat <- bulk_list[[ds]]
  mat <- remove_duplicate_genes(mat)
  bulk_genes_clean_list[[ds]] <- toupper(rownames(mat))
}

# Reference genes (uppercased for matching)
ref_genes_upper <- toupper(gep_genes)
cat(sprintf("Reference genes: %d\n", length(ref_genes_upper)))

# For each dataset, find intersection with reference
dataset_ref_overlap <- sapply(bulk_genes_clean_list, function(g) {
  length(intersect(g, ref_genes_upper))
})
cat(sprintf("Genes overlapping with reference per dataset: median=%.0f, range=[%.0f, %.0f]\n",
            as.numeric(median(dataset_ref_overlap, na.rm = TRUE)),
            as.numeric(min(dataset_ref_overlap, na.rm = TRUE)),
            as.numeric(max(dataset_ref_overlap, na.rm = TRUE))))

# Identify datasets with very poor overlap (likely ID mapping issues)
poor_overlap_ds <- names(dataset_ref_overlap)[dataset_ref_overlap < 100]
if (length(poor_overlap_ds) > 0) {
  cat(sprintf("[WARN] %d datasets with <100 gene overlap — excluding: %s\n",
              length(poor_overlap_ds), paste(poor_overlap_ds, collapse = ", ")))
  bulk_genes_clean_list <- bulk_genes_clean_list[setdiff(names(bulk_genes_clean_list), poor_overlap_ds)]
  bulk_list <- bulk_list[setdiff(names(bulk_list), poor_overlap_ds)]
}

# Keep genes that are in the reference AND in at least 50% of (remaining) datasets
min_datasets <- max(2, floor(length(bulk_genes_clean_list) * 0.5))
cat(sprintf("Using %d datasets, requiring gene presence in ≥%d datasets\n",
            length(bulk_genes_clean_list), min_datasets))
gene_dataset_counts <- table(unlist(lapply(bulk_genes_clean_list, function(g) {
  intersect(g, ref_genes_upper)
})))
common_genes <- names(gene_dataset_counts)[gene_dataset_counts >= min_datasets]

cat(sprintf("Genes in reference ∩ ≥%d datasets: %d\n", min_datasets, length(common_genes)))

# Also filter technical genes
keep_genes <- common_genes[filter_technical_genes(common_genes)]
cat(sprintf("After technical gene filter: %d genes\n", length(keep_genes)))

# Build unified matrix: these genes only, fill missing with 0
bulk_filtered_list <- list()
for (ds in names(bulk_list)) {
  mat <- bulk_list[[ds]]
  mat_genes_upper <- toupper(rownames(mat))

  # Build mapping: uppercase -> original, keeping FIRST occurrence only
  row_map <- setNames(rownames(mat), mat_genes_upper)
  # Remove duplicates from map (keep first)
  row_map <- row_map[!duplicated(names(row_map))]

  # Find which keep_genes are in this dataset
  present <- keep_genes[keep_genes %in% names(row_map)]
  missing <- setdiff(keep_genes, names(row_map))

  # Subset — row_map[present] should have no NAs since present ⊆ names(row_map)
  mapped_names <- row_map[present]
  stopifnot(!anyNA(mapped_names))
  mat_sub <- mat[mapped_names, , drop = FALSE]
  rownames(mat_sub) <- present

  # Add missing as zero rows
  if (length(missing) > 0) {
    zero_block <- Matrix(0, nrow = length(missing), ncol = ncol(mat), sparse = TRUE)
    rownames(zero_block) <- missing
    colnames(zero_block) <- colnames(mat)
    mat_sub <- rbind(mat_sub, zero_block)
  }
  mat_sub <- mat_sub[keep_genes, , drop = FALSE]
  bulk_filtered_list[[ds]] <- mat_sub
  cat(sprintf("  %s: %d genes (%d present, %d zero-filled)\n",
              ds, nrow(mat_sub), length(present), length(missing)))
}

# Combine: prefix sample names
for (ds in names(bulk_filtered_list)) {
  mat <- bulk_filtered_list[[ds]]
  new_names <- paste0(ds, "|", colnames(mat))
  colnames(mat) <- new_names
  sample_to_dataset[new_names] <- ds
  bulk_filtered_list[[ds]] <- mat
}

unified_mat <- do.call(cbind, unname(bulk_filtered_list))
cat(sprintf("Unified matrix: %d genes x %d samples\n", nrow(unified_mat), ncol(unified_mat)))

# Save
writeMM(unified_mat, file.path(OUTPUT_DIR, "unified_bulk_counts.mtx"))
fwrite(data.table(gene = rownames(unified_mat)),
       file.path(OUTPUT_DIR, "unified_bulk_genes.tsv"), col.names = FALSE)
fwrite(data.table(sample = colnames(unified_mat)),
       file.path(OUTPUT_DIR, "unified_bulk_samples.tsv"), col.names = FALSE)

bulk_counts <- as.matrix(unified_mat)
storage.mode(bulk_counts) <- "integer"

# Sample metadata
sample_meta_dt <- data.table(
  sample_id = colnames(unified_mat),
  dataset = sample_to_dataset[colnames(unified_mat)]
)
fwrite(sample_meta_dt, file.path(OUTPUT_DIR, "tables", "unified_sample_metadata.csv"))

cat(sprintf("Samples per dataset:\n"))
print(sample_meta_dt[, .N, by = dataset])

# ==============================================================================
# 4. Bulk RNA-seq QC
# ==============================================================================

cat("\n=== Step 4/5: Bulk RNA-seq Quality Control ===\n")

lib_sizes <- colSums(bulk_counts)
genes_detected <- colSums(bulk_counts > 0)

cat(sprintf("Library sizes (M): median=%.1f, range=[%.1f, %.1f]\n",
            median(lib_sizes / 1e6), min(lib_sizes / 1e6), max(lib_sizes / 1e6)))
cat(sprintf("Genes detected: median=%d, range=[%d, %d]\n",
            median(genes_detected), min(genes_detected), max(genes_detected)))

# Normalize with DESeq2
coldata <- data.frame(
  dataset = sample_to_dataset[colnames(bulk_counts)],
  row.names = colnames(bulk_counts)
)
dds <- DESeqDataSetFromMatrix(countData = bulk_counts, colData = coldata, design = ~ 1)
dds <- estimateSizeFactors(dds)
norm_counts <- counts(dds, normalized = TRUE)
log_norm <- log2(norm_counts + 1)

# PCA
rv <- rowVars(log_norm)
top_var <- order(rv, decreasing = TRUE)[1:min(2000, nrow(log_norm))]
pca_res <- prcomp(t(log_norm[top_var, ]), center = TRUE, scale. = TRUE)
var_exp <- round(summary(pca_res)$importance[2, 1:2] * 100, 1)

pca_dt <- data.table(
  sample = rownames(pca_res$x),
  PC1 = pca_res$x[, 1],
  PC2 = pca_res$x[, 2],
  dataset = sample_to_dataset[rownames(pca_res$x)]
)

# Plot PCA by dataset
p_pca <- ggplot(pca_dt, aes(x = PC1, y = PC2, color = dataset)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(title = "PCA of Bulk RNA-seq Samples",
       subtitle = sprintf("Top 2000 variable genes | PC1: %.1f%%, PC2: %.1f%%", var_exp[1], var_exp[2]),
       x = sprintf("PC1 (%.1f%%)", var_exp[1]),
       y = sprintf("PC2 (%.1f%%)", var_exp[2])) +
  theme_bw(base_size = 12)
ggsave(file.path(OUTPUT_DIR, "figures", "01_pca_by_dataset.pdf"), p_pca, width = 12, height = 8)

# Library size plot
lib_dt <- data.table(sample = colnames(bulk_counts), lib_size = lib_sizes / 1e6,
                     dataset = sample_to_dataset[colnames(bulk_counts)])
p_lib <- ggplot(lib_dt, aes(x = reorder(sample, lib_size), y = lib_size, fill = dataset)) +
  geom_col() + coord_flip() +
  labs(title = "Library Size per Sample", x = "Sample", y = "Millions of reads") +
  theme_bw(base_size = 10) + theme(axis.text.y = element_text(size = 5))
ggsave(file.path(OUTPUT_DIR, "figures", "02_library_sizes.pdf"), p_lib,
       width = 14, height = min(45, max(10, ncol(bulk_counts) * 0.15)), limitsize = FALSE)

# Sample correlation heatmap (capped for large sample counts)
cor_samples <- cor(log_norm, method = "pearson")
# For large sample counts, sample correlation becomes unreadable — skip if >200
if (ncol(cor_samples) <= 200) {
  pdf(file.path(OUTPUT_DIR, "figures", "03_sample_correlation.pdf"),
      width = min(40, max(14, ncol(cor_samples) * 0.35 + 2)),
      height = min(40, max(14, ncol(cor_samples) * 0.35 + 2)))
  pheatmap(cor_samples, color = colorRampPalette(rev(brewer.pal(7, "RdBu")))(100),
           border_color = NA, main = "Sample-Sample Pearson Correlation",
           fontsize_row = 5, fontsize_col = 5)
  dev.off()
  cat("  Saved: 03_sample_correlation.pdf\n")
} else {
  cat(sprintf("  Skipping sample correlation heatmap (%d samples > 200)\n", ncol(cor_samples)))
}

cat("QC figures saved.\n")

# ==============================================================================
# 5. BayesPrism L2 Deconvolution
# ==============================================================================

cat("\n=== Step 5/5: BayesPrism L2 Deconvolution ===\n")

# Align GEP and bulk — use consistent uppercase gene names
bulk_genes_upper <- toupper(rownames(bulk_counts))
gep_genes_upper <- toupper(colnames(gep_mat))

common_genes <- intersect(gep_genes_upper, bulk_genes_upper)
cat(sprintf("Common genes (ref ∩ bulk): %d\n", length(common_genes)))

# Subset using uppercase names, then assign consistent names
gep_col_map <- setNames(colnames(gep_mat), gep_genes_upper)
bulk_row_map <- setNames(rownames(bulk_counts), bulk_genes_upper)

gep_use <- gep_mat[, gep_col_map[common_genes], drop = FALSE]
colnames(gep_use) <- common_genes  # ensure consistent uppercase names

bulk_use <- bulk_counts[bulk_row_map[common_genes], , drop = FALSE]
rownames(bulk_use) <- common_genes  # ensure consistent uppercase names

stopifnot(all(colnames(gep_use) == rownames(bulk_use)))

l2_levels <- rownames(gep_use)
l2_safe <- make.names(l2_levels)
rownames(gep_use) <- l2_safe

stopifnot(all(rownames(gep_use) == l2_safe))

cat(sprintf("GEP: %d L2 types x %d genes\n", nrow(gep_use), ncol(gep_use)))
cat(sprintf("Bulk: %d genes x %d samples\n", nrow(bulk_use), ncol(bulk_use)))

# Run BayesPrism
cat("Running BayesPrism...\n")

# Final sanity check RIGHT before BayesPrism call
cat(sprintf("  pre-BP: GEP colnames[1:3] = %s\n", paste(head(colnames(gep_use), 3), collapse = ", ")))
cat(sprintf("  pre-BP: Bulk rownames[1:3] = %s\n", paste(head(rownames(bulk_use), 3), collapse = ", ")))
cat(sprintf("  pre-BP: all(gep.colnames %%in%% bulk.rownames) = %s\n",
            all(colnames(gep_use) %in% rownames(bulk_use))))
cat(sprintf("  pre-BP: gep.colnames length = %d, bulk.rownames length = %d\n",
            length(colnames(gep_use)), length(rownames(bulk_use))))

t0 <- Sys.time()

# BayesPrism expects mixture = samples x genes (colnames are gene names)
bulk_use_t <- t(bulk_use)

bp_prism <- new.prism(
  reference = gep_use,
  input.type = "GEP",
  cell.type.labels = l2_safe,
  cell.state.labels = l2_safe,
  key = KEY_MALIGNANT,
  mixture = bulk_use_t,
  outlier.cut = OUTLIER_CUT,
  outlier.fraction = OUTLIER_FRAC
)

bp_res <- run.prism(prism = bp_prism, n.cores = N_CORES)

elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
cat(sprintf("BayesPrism completed in %.1f minutes\n", elapsed))

# Save full BayesPrism object FIRST (before any extraction that might fail)
saveRDS(bp_res, file.path(OUTPUT_DIR, "bayesprism_out", "bayesprism_full.rds"))
cat("Saved: bayesprism_full.rds\n")

# Extract theta (cell type fractions)
theta <- get.fraction(bp_res, which.theta = "final", state.or.type = "type")
colnames(theta) <- l2_safe

fwrite(as.data.table(theta, keep.rownames = "sample"),
       file.path(OUTPUT_DIR, "bayesprism_out", "theta_final.csv"))
cat("Saved: theta_final.csv\n")

# Extract Z matrix (deconvolved expression)
# get.exp() returns 3D array: samples × genes × types
Z_3d <- get.exp(bp_res, state.or.type = "type")
cat(sprintf("Z matrix (3D): %d samples x %d genes x %d types\n",
            dim(Z_3d)[1], dim(Z_3d)[2], dim(Z_3d)[3]))

# Save full 3D Z array
saveRDS(Z_3d, file.path(OUTPUT_DIR, "bayesprism_out", "Z_3d_array.rds"))
cat("Saved: Z_3d_array.rds\n")

# Also save a 2D summary: mean expression per gene per cell type
Z_2d <- apply(Z_3d, c(2, 3), mean)  # genes × types
colnames(Z_2d) <- l2_safe
saveRDS(Z_2d, file.path(OUTPUT_DIR, "bayesprism_out", "Z_matrix.rds"))
cat("Saved: Z_matrix.rds (genes x types, averaged across samples)\n")

# Extract theta CV (uncertainty) via get.fraction
theta_cv <- tryCatch(
  get.fraction(bp_res, which.theta = "cv", state.or.type = "type"),
  error = function(e) {
    cat(sprintf("  [NOTE] Could not extract theta CV: %s\n", e$message))
    NULL
  }
)
if (!is.null(theta_cv)) {
  colnames(theta_cv) <- l2_safe
  fwrite(as.data.table(theta_cv, keep.rownames = "sample"),
         file.path(OUTPUT_DIR, "bayesprism_out", "theta_cv.csv"))
  cat("Saved: theta_cv.csv\n")
}

cat(sprintf("Theta: %d samples x %d cell types\n", nrow(theta), ncol(theta)))

# ==============================================================================
# 6. Visualization and Reporting
# ==============================================================================

cat("\n=== Generating Visualizations and Report ===\n")

n_samples <- nrow(theta)
n_ct <- ncol(theta)
cell_types <- colnames(theta)

# Color palette
if (n_ct <= 12) {
  ct_colors <- brewer.pal(max(n_ct, 3), "Paired")[1:n_ct]
} else {
  ct_colors <- colorRampPalette(brewer.pal(12, "Paired"))(n_ct)
}
names(ct_colors) <- cell_types

# ---- 6a. Stacked bar ----
theta_dt <- as.data.table(theta, keep.rownames = "sample")
theta_long <- melt(theta_dt, id.vars = "sample", variable.name = "cell_type", value.name = "fraction")
theta_long[, cell_type := factor(cell_type, levels = cell_types)]

sample_order <- theta_long[, .SD[which.max(fraction)], by = sample]
sample_order <- sample_order[order(cell_type, -fraction), sample]
theta_long[, sample := factor(sample, levels = sample_order)]

p_stack <- ggplot(theta_long, aes(x = sample, y = fraction, fill = cell_type)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.15) +
  scale_fill_manual(values = ct_colors) +
  scale_y_continuous(expand = c(0, 0), labels = percent_format()) +
  labs(title = "BayesPrism L2 Deconvolution: Cell Type Composition",
       subtitle = sprintf("%d nasal bulk samples x %d L2 types", n_samples, n_ct),
       x = "Sample", y = "Estimated Fraction", fill = "L2 Cell Type") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 4),
        panel.grid.major.x = element_blank())
ggsave(file.path(OUTPUT_DIR, "figures", "04_l2_stacked_bar.pdf"), p_stack,
       width = max(16, n_samples * 0.25 + 4), height = 10, limitsize = FALSE)

# ---- 6b. Mean fractions ----
mean_dt <- theta_long[, .(mean_frac = mean(fraction), sd_frac = sd(fraction)), by = cell_type]
mean_dt[, cell_type := factor(cell_type, levels = mean_dt[order(-mean_frac), cell_type])]

p_mean <- ggplot(mean_dt, aes(x = cell_type, y = mean_frac, fill = cell_type)) +
  geom_col() +
  geom_errorbar(aes(ymin = pmax(0, mean_frac - sd_frac), ymax = mean_frac + sd_frac), width = 0.2) +
  scale_fill_manual(values = ct_colors) +
  scale_y_continuous(labels = percent_format()) +
  labs(title = "Mean L2 Cell Type Fractions Across All Samples",
       subtitle = sprintf("Error bars: ±1 SD | n = %d samples", n_samples),
       x = "L2 Cell Type", y = "Mean Estimated Fraction") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
ggsave(file.path(OUTPUT_DIR, "figures", "05_l2_mean_fractions.pdf"), p_mean,
       width = max(10, n_ct * 0.6 + 2), height = 8)

# ---- 6c. Theta heatmap ----
pdf(file.path(OUTPUT_DIR, "figures", "06_theta_heatmap.pdf"),
    width = max(12, n_ct * 0.7 + 4), height = max(8, n_samples * 0.35 + 3))
pheatmap(theta,
         cluster_rows = n_samples > 2, cluster_cols = TRUE,
         color = colorRampPalette(c("white", "#4393c3", "#08306b"))(100),
         border_color = "grey80",
         main = "L2 Cell Type Fractions (theta)",
         display_numbers = n_samples <= 30,
         number_format = "%.3f",
         fontsize_number = 8,
         fontsize_col = 9, fontsize_row = 7,
         angle_col = 45)
dev.off()

# ---- 6d. PCA in theta space ----
if (n_samples >= 3 && n_ct >= 2) {
  theta_scale <- scale(theta)
  theta_scale <- theta_scale[, apply(theta_scale, 2, sd, na.rm = TRUE) > 0, drop = FALSE]

  if (ncol(theta_scale) >= 2) {
    pca_t <- prcomp(theta_scale, center = FALSE, scale. = FALSE)
    var_t <- round(summary(pca_t)$importance[2, 1:2] * 100, 1)
    pca_t_dt <- data.table(
      sample = rownames(theta),
      PC1 = pca_t$x[, 1], PC2 = pca_t$x[, 2],
      dataset = sample_to_dataset[rownames(theta)]
    )

    p_pca_t <- ggplot(pca_t_dt, aes(x = PC1, y = PC2, color = dataset)) +
      geom_point(size = 4, alpha = 0.8) +
      geom_text_repel(aes(label = sample), size = 2.5, max.overlaps = 25) +
      labs(title = "PCA in L2 Cell Type Composition Space",
           x = sprintf("PC1 (%.1f%%)", var_t[1]),
           y = sprintf("PC2 (%.1f%%)", var_t[2])) +
      theme_bw(base_size = 12)
    ggsave(file.path(OUTPUT_DIR, "figures", "07_theta_pca.pdf"), p_pca_t, width = 12, height = 8)
  }
}

# ---- 6e. L2 type correlation ----
theta_nz <- theta[, apply(theta, 2, sd, na.rm = TRUE) > 0, drop = FALSE]
if (n_samples >= 3 && ncol(theta_nz) >= 2) {
  cor_ct <- cor(theta_nz, method = "pearson")
  pdf(file.path(OUTPUT_DIR, "figures", "08_l2_correlation.pdf"),
      width = max(10, ncol(cor_ct) * 0.7 + 2),
      height = max(10, ncol(cor_ct) * 0.7 + 2))
  corrplot(cor_ct, method = "color", type = "upper",
           tl.col = "black", tl.srt = 45, tl.cex = 0.7,
           addCoef.col = "black", number.cex = 0.5,
           col = colorRampPalette(rev(brewer.pal(11, "RdBu")))(200),
           title = "L2 Cell Type Fraction Correlation",
           mar = c(0, 0, 2, 0))
  dev.off()
  fwrite(as.data.table(cor_ct, keep.rownames = "cell_type"),
         file.path(OUTPUT_DIR, "tables", "l2_correlation_matrix.csv"))
}

# ---- 6f. Top specific genes per L2 type ----
cat("Computing top specific genes per L2 cell type...\n")

get_top_specific_genes <- function(Z, cell_types, n_top = 100) {
  tech_pat <- "^MT-|^RPS|^RPL|^MRPS|^MRPL|^HBA|^HBB|^HBG|^HSPA|^HSPB|^MALAT1|^NEAT1|^XIST"
  res <- lapply(cell_types, function(ct) {
    ct_expr <- Z[, ct]
    other_cols <- setdiff(cell_types, ct)
    other_mean <- if (length(other_cols) > 0) rowMeans(Z[, other_cols, drop = FALSE]) else rep(0, nrow(Z))
    specificity <- log2((ct_expr + 1e-8) / (other_mean + 1e-8))
    dt <- data.table(gene = rownames(Z), cell_type = ct,
                     expression = as.numeric(ct_expr),
                     specificity = as.numeric(specificity))
    dt <- dt[is.finite(specificity)]
    dt <- dt[!grepl(tech_pat, gene)]
    dt <- dt[!duplicated(gene)]
    setorder(dt, -specificity, -expression)
    dt[seq_len(min(n_top, .N))]
  })
  rbindlist(res, use.names = TRUE)
}

top_genes_dt <- get_top_specific_genes(Z_2d, cell_types, N_TOP_GENES_ENRICHMENT)
fwrite(top_genes_dt, file.path(OUTPUT_DIR, "tables", "top_specific_genes_per_L2.csv"))

# ---- 6g. Report ----
cat("Generating report...\n")

report_path <- file.path(OUTPUT_DIR, "BULK0607_DECONVOLUTION_REPORT.md")
sink(report_path)

cat("# Bulk RNA-seq L2 Deconvolution Report\n\n")
cat(sprintf("**Date:** %s  \n", format(Sys.Date(), "%Y-%m-%d")))
cat(sprintf("**Pipeline version:** 2.0  \n"))
cat(sprintf("**Output directory:** %s  \n\n", OUTPUT_DIR))

cat("---\n\n")
cat("## 1. Data Summary\n\n")
cat(sprintf("- **Bulk datasets:** %d  \n", length(bulk_list)))
cat(sprintf("- **Total bulk samples:** %d  \n", n_samples))
cat(sprintf("- **Common genes (ref ∩ bulk, post-filter):** %d  \n", length(common_genes)))
cat(sprintf("- **Single-cell reference:** %d L2 types (from %d total cells across 7 lineages)  \n",
            nrow(gep_use), if (exists("l2_meta")) sum(l2_meta$n_cells) else nrow(gep_use)))
cat(sprintf("- **BayesPrism runtime:** %.1f minutes  \n\n", elapsed))

cat("### Bulk Datasets\n\n")
cat("| Dataset | Samples |\n|---------|--------|\n")
for (ds in names(bulk_meta_list)) {
  cat(sprintf("| %s | %d |\n", ds, bulk_meta_list[[ds]]$n_samples))
}
cat("\n")

if (exists("l2_meta")) {
  cat("### L2 Reference Composition\n\n")
  cat("| L2 Cell Type | Lineage | Cells |\n|-------------|---------|------:|\n")
  for (i in seq_len(nrow(l2_meta))) {
    cat(sprintf("| %s | %s | %d |\n", l2_meta$cell_type_L2[i], l2_meta$lineage[i], l2_meta$n_cells[i]))
  }
  cat("\n")
}

cat("## 2. Deconvolution Results\n\n")
cat("### Mean L2 Fractions\n\n")
cat("| L2 Cell Type | Mean Fraction | SD |\n|-------------|:-------------:|:--:|\n")
top_n <- mean_dt[order(-mean_frac)]
for (i in seq_len(nrow(top_n))) {
  cat(sprintf("| %s | %.3f | %.3f |\n", top_n$cell_type[i], top_n$mean_frac[i], top_n$sd_frac[i]))
}
cat("\n")

cat("## 3. Output Files\n\n")
for (sub in c("figures", "tables", "bayesprism_out")) {
  cat(sprintf("### %s\n", sub))
  fs <- list.files(file.path(OUTPUT_DIR, sub), full.names = FALSE)
  for (f in sort(fs)) cat(sprintf("- `%s/%s`\n", sub, f))
  cat("\n")
}

cat("## 4. Session Info\n\n```\n")
print(sessionInfo())
cat("```\n")

sink()
cat(sprintf("Report saved: %s\n", report_path))

# ==============================================================================
# Final Summary
# ==============================================================================

cat("\n")
cat(strrep("=", 80), "\n", sep = "")
cat("Pipeline Complete!\n")
cat(strrep("=", 80), "\n", sep = "")
cat(sprintf("Output: %s\n", OUTPUT_DIR))
cat(sprintf("Bulk samples: %d\n", n_samples))
cat(sprintf("L2 cell types: %d\n", n_ct))
cat(sprintf("Reference cells: %d\n", if (exists("l2_meta")) sum(l2_meta$n_cells) else 0))
cat(sprintf("Genes used: %d\n", length(common_genes)))
cat(sprintf("Runtime: %.1f min\n", elapsed))
cat("\nKey outputs:\n")
cat("  figures/04_l2_stacked_bar.pdf  <- cell type composition\n")
cat("  figures/05_l2_mean_fractions.pdf <- mean L2 fractions\n")
cat("  figures/06_theta_heatmap.pdf   <- fraction heatmap\n")
cat("  figures/07_theta_pca.pdf       <- sample PCA in theta space\n")
cat("  bayesprism_out/theta_final.csv <- L2 fractions\n")
cat("  bayesprism_out/Z_matrix.rds    <- deconvolved expression\n")
cat("  BULK0607_DECONVOLUTION_REPORT.md <- comprehensive report\n")
cat(strrep("=", 80), "\n", sep = "")

cat("\nDone.\n")
