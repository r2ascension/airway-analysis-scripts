#!/usr/bin/env Rscript
# Quick recovery: extract Z matrix + theta CV from existing BayesPrism RDS
suppressPackageStartupMessages({
  library(data.table)
  library(BayesPrism)
})

OUTPUT_DIR <- "/home/h2048/data/R/bulk0607"

cat("Loading existing BayesPrism RDS...\n")
bp_res <- readRDS(file.path(OUTPUT_DIR, "fast_results/bayesprism_full.rds"))

# Extract Z matrix (3D array: samples × genes × types)
Z_3d <- get.exp(bp_res, state.or.type = "type")
cat(sprintf("Z 3D: %d samples x %d genes x %d types\n",
            dim(Z_3d)[1], dim(Z_3d)[2], dim(Z_3d)[3]))

# Save 3D array
saveRDS(Z_3d, file.path(OUTPUT_DIR, "fast_results/Z_3d_array.rds"))
cat("Saved: Z_3d_array.rds\n")

# 2D summary: mean expression per gene per cell type
Z_2d <- apply(Z_3d, c(2, 3), mean)
l2_types <- dimnames(Z_3d)[[3]]
colnames(Z_2d) <- l2_types
saveRDS(Z_2d, file.path(OUTPUT_DIR, "fast_results/Z_matrix.rds"))
cat("Saved: Z_matrix.rds (genes x types)\n")

# Top specific genes per cell type
tech_pat <- "^MT-|^RPS|^RPL|^MRPS|^MRPL|^HBA|^HBB|^HBG|^HSPA|^HSPB|^MALAT1|^NEAT1|^XIST"
top_genes <- lapply(l2_types, function(ct) {
  ct_expr <- Z_2d[, ct]
  other_cols <- setdiff(l2_types, ct)
  other_mean <- if (length(other_cols) > 0) rowMeans(Z_2d[, other_cols, drop = FALSE]) else rep(0, nrow(Z_2d))
  specificity <- log2((ct_expr + 1e-8) / (other_mean + 1e-8))
  dt <- data.table(gene = rownames(Z_2d), cell_type = ct,
                   expression = as.numeric(ct_expr),
                   specificity = as.numeric(specificity))
  dt <- dt[is.finite(specificity)]
  dt <- dt[!grepl(tech_pat, gene)]
  dt <- dt[!duplicated(gene)]
  setorder(dt, -specificity, -expression)
  dt[seq_len(min(100, .N))]
})
top_dt <- rbindlist(top_genes, use.names = TRUE)
fwrite(top_dt, file.path(OUTPUT_DIR, "fast_results/top_specific_genes_per_L2.csv"))
cat(sprintf("Saved: top_specific_genes_per_L2.csv (%d rows)\n", nrow(top_dt)))

# Theta CV
theta_cv <- tryCatch(
  get.fraction(bp_res, which.theta = "cv", state.or.type = "type"),
  error = function(e) { cat("CV not available:", e$message, "\n"); NULL }
)
if (!is.null(theta_cv)) {
  colnames(theta_cv) <- l2_types
  fwrite(as.data.table(theta_cv, keep.rownames = "sample"),
         file.path(OUTPUT_DIR, "fast_results/theta_cv.csv"))
  cat("Saved: theta_cv.csv\n")
}

cat("\n=== Recovery complete ===\n")
cat(sprintf("Results in: %s/fast_results/\n", OUTPUT_DIR))
cat("Files:\n")
for (f in sort(list.files(file.path(OUTPUT_DIR, "fast_results"), recursive = TRUE))) {
  cat(sprintf("  %s\n", f))
}
