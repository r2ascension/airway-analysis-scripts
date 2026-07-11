#!/usr/bin/env Rscript
#' B/Plasma Continuity Analysis — Slingshot Trajectory
#'
#' Purpose: Assess whether Naive_B → Memory_B → Plasma_IgA/IgG
#' form a continuous, branching humoral axis per the 2026-06-15 runbook.
#'
#' Outputs:
#'   results/trajectory_bcell_optional_pseudotime.tsv
#'   results/trajectory_bcell_optional_branch_summary.tsv
#'   figures/quicklook_bcell_continuity_umap.png
#'   figures/quicklook_bcell_gene_trend.png
#'   docs/bcell_continuity_summary_20260615.md

suppressPackageStartupMessages({
  library(reticulate)
  library(slingshot)
  library(SingleCellExperiment)
  library(ggplot2)
  library(viridis)
  library(dplyr)
  library(tidyr)
  library(mgcv)
})

# ── Config ──────────────────────────────────────────────────────────────────
H5AD_PATH <- "/home/h2048/data/py/20260614/sctour_7lineage/bcell/all/bcell_all_sctour.h5ad"
OUT_DIR   <- "/home/h2048/docs/experiments/airway_fig_staging_20260611"
CELLTYPES <- c("Naive_B", "Memory_B", "Plasma_IgA", "Plasma_IgG")
DATE_TAG  <- "20260615"

# ── Load data via scanpy ────────────────────────────────────────────────────
message("Loading h5ad via scanpy...")
use_condaenv("bbknn_env", required = TRUE)
sc <- import("scanpy")
adata <- sc$read_h5ad(H5AD_PATH)

message(sprintf("Total cells: %d", adata$n_obs))

# ── Subset to B/plasma cells of interest ────────────────────────────────────
mask <- adata$obs[["cell_type_L3"]] %in% CELLTYPES
adata_sub <- adata[mask, ]$copy()
message(sprintf("Cells after subsetting to Naive_B/Memory_B/Plasma_IgA/Plasma_IgG: %d", adata_sub$n_obs))

# Force cell_type_L3 as factor with desired order
ct_vec <- adata_sub$obs[["cell_type_L3"]]
adata_sub$obs[["cell_type_L3"]] <- factor(ct_vec, levels = CELLTYPES)

# ── Extract data for Slingshot ──────────────────────────────────────────────
# UMAP coordinates
umap_coords <- as.matrix(adata_sub$obsm[["X_umap"]])
rownames(umap_coords) <- adata_sub$obs_names$to_list()

# scTour pseudotime (pre-computed)
sctour_pt <- adata_sub$obs[["sctour_ptime"]]

# ── Build SingleCellExperiment ──────────────────────────────────────────────
sce <- SingleCellExperiment(
  assays = list(logcounts = Matrix::t(adata_sub$X)),
  colData = data.frame(
    cell_type_L3 = adata_sub$obs[["cell_type_L3"]],
    sctour_ptime = sctour_pt,
    tissue = adata_sub$obs[["tissue"]],
    row.names = adata_sub$obs_names$to_list()
  ),
  reducedDims = list(UMAP = umap_coords)
)

# ── Run Slingshot ──────────────────────────────────────────────────────────
message("Running Slingshot...")
set.seed(42)

# Use cell_type_L3 as cluster labels; start from Naive_B
sce_sling <- slingshot(
  sce,
  clusterLabels = "cell_type_L3",
  reducedDim = "UMAP",
  start.clus = "Naive_B",
  allow.breaks = TRUE,
  approx_points = 200L
)

# ── Extract Slingshot results ──────────────────────────────────────────────
n_lineages <- length(slingLineages(sce_sling))
message(sprintf("Slingshot found %d lineage(s)", n_lineages))

# Get pseudotime for each lineage
sling_pt <- slingPseudotime(sce_sling, na = TRUE)
colnames(sling_pt) <- paste0("sling_pt_lineage", seq_len(ncol(sling_pt)))

# Get curve weights (branch assignment probabilities)
sling_weights <- slingCurveWeights(sce_sling)
if (!is.null(sling_weights)) {
  colnames(sling_weights) <- paste0("sling_weight_lineage", seq_len(ncol(sling_weights)))
}

# Combine all pseudotime metrics
pseudo_df <- data.frame(
  cell_barcode = colnames(sce_sling),
  cell_type_L3 = as.character(colData(sce_sling)$cell_type_L3),
  tissue = as.character(colData(sce_sling)$tissue),
  sctour_ptime = colData(sce_sling)$sctour_ptime,
  stringsAsFactors = FALSE
)

if (!is.null(sling_pt)) {
  pseudo_df <- cbind(pseudo_df, as.data.frame(sling_pt))
}
if (!is.null(sling_weights)) {
  pseudo_df <- cbind(pseudo_df, as.data.frame(sling_weights))
}

# ── Branch summary ──────────────────────────────────────────────────────────
# For each cell type, compute mean/median pseudotime per lineage
branch_summary <- pseudo_df %>%
  group_by(cell_type_L3) %>%
  summarise(
    n_cells = n(),
    mean_sctour_ptime = mean(sctour_ptime, na.rm = TRUE),
    median_sctour_ptime = median(sctour_ptime, na.rm = TRUE),
    sd_sctour_ptime = sd(sctour_ptime, na.rm = TRUE),
    .groups = "drop"
  )

# Add lineage-specific stats if Slingshot found multiple lineages
if (!is.null(sling_pt) && ncol(sling_pt) > 0) {
  for (i in seq_len(ncol(sling_pt))) {
    lname <- paste0("sling_pt_lineage", i)
    branch_summary[[paste0("mean_", lname)]] <-
      tapply(sling_pt[, i], colData(sce_sling)$cell_type_L3, mean, na.rm = TRUE)[branch_summary$cell_type_L3]
    branch_summary[[paste0("median_", lname)]] <-
      tapply(sling_pt[, i], colData(sce_sling)$cell_type_L3, median, na.rm = TRUE)[branch_summary$cell_type_L3]
    branch_summary[[paste0("frac_non_na_", lname)]] <-
      tapply(sling_pt[, i], colData(sce_sling)$cell_type_L3, function(x) mean(!is.na(x)))[branch_summary$cell_type_L3]
  }
}

# Add lineage curve descriptions
if (!is.null(sling_weights) && ncol(sling_weights) > 0) {
  for (i in seq_len(ncol(sling_weights))) {
    wname <- paste0("sling_weight_lineage", i)
    # Which cell type dominates this lineage?
    dom_ct <- tapply(sling_weights[, i], colData(sce_sling)$cell_type_L3, mean, na.rm = TRUE)
    branch_summary[[paste0("mean_weight_", wname)]] <- dom_ct[branch_summary$cell_type_L3]
  }
}

# ── Write output tables ────────────────────────────────────────────────────
write.table(
  pseudo_df,
  file.path(OUT_DIR, "results", "trajectory_bcell_optional_pseudotime.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
message("Wrote trajectory_bcell_optional_pseudotime.tsv")

write.table(
  branch_summary,
  file.path(OUT_DIR, "results", "trajectory_bcell_optional_branch_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
message("Wrote trajectory_bcell_optional_branch_summary.tsv")

# ── Figure 1: UMAP colored by pseudotime ────────────────────────────────────
umap_df <- as.data.frame(umap_coords)
colnames(umap_df) <- c("UMAP_1", "UMAP_2")
umap_df$cell_type_L3 <- colData(sce_sling)$cell_type_L3
umap_df$sctour_ptime <- colData(sce_sling)$sctour_ptime

# Main lineage pseudotime (use first lineage or sctour)
if (!is.null(sling_pt) && ncol(sling_pt) > 0) {
  umap_df$sling_ptime <- sling_pt[, 1]
} else {
  umap_df$sling_ptime <- umap_df$sctour_ptime
}

# Plot A: UMAP by cell type
p_ct <- ggplot(umap_df, aes(x = UMAP_1, y = UMAP_2, color = cell_type_L3)) +
  geom_point(size = 0.3, alpha = 0.7) +
  scale_color_manual(
    values = c("Naive_B" = "#4477AA", "Memory_B" = "#EE7733",
               "Plasma_IgA" = "#CC3311", "Plasma_IgG" = "#AA3377"),
    name = "Cell Type"
  ) +
  theme_minimal(base_size = 10) +
  labs(
    title = "B/Plasma Continuity — Cell Types",
    subtitle = sprintf("n = %d cells | %d lineages detected",
                       nrow(umap_df), n_lineages),
    x = "UMAP 1", y = "UMAP 2"
  ) +
  guides(color = guide_legend(override.aes = list(size = 2))) +
  theme(legend.position = "bottom")

# Plot B: UMAP by pseudotime
p_pt <- ggplot(umap_df, aes(x = UMAP_1, y = UMAP_2, color = sctour_ptime)) +
  geom_point(size = 0.3, alpha = 0.7) +
  scale_color_viridis_c(option = "plasma", name = "Pseudotime", na.value = "grey80") +
  theme_minimal(base_size = 10) +
  labs(
    title = "B/Plasma Continuity — scTour Pseudotime",
    x = "UMAP 1", y = "UMAP 2"
  ) +
  guides(color = guide_colorbar(barwidth = 10)) +
  theme(legend.position = "bottom")

# Plot C: Slingshot curves on UMAP
p_sling <- ggplot(umap_df, aes(x = UMAP_1, y = UMAP_2)) +
  geom_point(aes(color = cell_type_L3), size = 0.2, alpha = 0.5) +
  scale_color_manual(
    values = c("Naive_B" = "#4477AA", "Memory_B" = "#EE7733",
               "Plasma_IgA" = "#CC3311", "Plasma_IgG" = "#AA3377"),
    name = "Cell Type"
  )

# Add Slingshot curves
sling_curves <- slingCurves(sce_sling)
linetype_vec <- c("solid", "dashed", "dotted", "dotdash")
for (i in seq_along(sling_curves)) {
  curve_df <- as.data.frame(sling_curves[[i]]$s[sling_curves[[i]]$ord, seq_len(2)])
  colnames(curve_df) <- c("UMAP_1", "UMAP_2")
  p_sling <- p_sling +
    geom_path(data = curve_df, aes(x = UMAP_1, y = UMAP_2),
              linewidth = 0.8, color = "black",
              linetype = linetype_vec[[i]])
}
p_sling <- p_sling +
  theme_minimal(base_size = 10) +
  labs(
    title = "B/Plasma Continuity — Slingshot Lineages",
    subtitle = sprintf("%d lineage(s) detected; black curves = fitted trajectories", n_lineages),
    x = "UMAP 1", y = "UMAP 2"
  ) +
  guides(color = guide_legend(override.aes = list(size = 2))) +
  theme(legend.position = "bottom")

# Combine into one figure
png(
  file.path(OUT_DIR, "figures", "quicklook_bcell_continuity_umap.png"),
  width = 3600, height = 1500, res = 300
)
gridExtra::grid.arrange(p_ct, p_pt, p_sling, ncol = 3)
dev.off()
message("Wrote quicklook_bcell_continuity_umap.png")

# ── Figure 2: Gene trend along pseudotime ────────────────────────────────────
# Key B cell genes from the project's B-cell gene chain
KEY_GENES <- c("KDM6B", "NFKBID", "RILPL2", "BACH2",
               "CXCR4", "IGHM", "IGHE", "COL19A1",
               "BCL6", "IRF4", "PRDM1", "XBP1",
               "CD27", "CD38", "SDC1", "MZB1")

# Get expression matrix (log-normalized)
# adata_sub$X is a sparse matrix: obs x vars
expr_mat <- as.matrix(adata_sub$X)
colnames(expr_mat) <- as.character(adata_sub$var_names$to_list())
rownames(expr_mat) <- as.character(adata_sub$obs_names$to_list())

# Keep genes present in data
genes_present <- intersect(KEY_GENES, colnames(expr_mat))
message(sprintf("Genes for trend plot: %s", paste(genes_present, collapse = ", ")))

# Build trend data
trend_data <- data.frame(
  cell_barcode = adata_sub$obs_names$to_list(),
  cell_type = adata_sub$obs[["cell_type_L3"]],
  pseudotime = colData(sce_sling)$sctour_ptime,
  stringsAsFactors = FALSE
)

for (g in genes_present) {
  trend_data[[g]] <- expr_mat[, g]
}

# Reshape and fit GAM smooths per gene
trend_long <- trend_data %>%
  tidyr::pivot_longer(
    cols = all_of(genes_present),
    names_to = "gene", values_to = "expression"
  ) %>%
  filter(!is.na(pseudotime), is.finite(pseudotime))

n_genes <- length(genes_present)
n_cols <- 4
n_rows <- ceiling(n_genes / n_cols)

p_gene <- ggplot(trend_long, aes(x = pseudotime, y = expression, color = cell_type)) +
  geom_point(size = 0.1, alpha = 0.15) +
  geom_smooth(aes(group = 1), method = "gam", formula = y ~ s(x, bs = "cs", k = 6),
              color = "black", linewidth = 0.8, se = TRUE, alpha = 0.2) +
  facet_wrap(~ gene, scales = "free_y", ncol = n_cols) +
  scale_color_manual(
    values = c("Naive_B" = "#4477AA", "Memory_B" = "#EE7733",
               "Plasma_IgA" = "#CC3311", "Plasma_IgG" = "#AA3377"),
    guide = "none"
  ) +
  theme_minimal(base_size = 9) +
  labs(
    title = "B/Plasma Gene Expression Trends Along Pseudotime",
    subtitle = sprintf("GAM smooth (k=6); %d genes | colored by cell type",
                       length(genes_present)),
    x = "scTour Pseudotime", y = "Log-normalized Expression"
  )

ggsave(
  file.path(OUT_DIR, "figures", "quicklook_bcell_gene_trend.png"),
  p_gene, width = 14, height = 3.5 * n_rows, dpi = 300, limitsize = FALSE
)
message("Wrote quicklook_bcell_gene_trend.png")

# ── Diagnostics ─────────────────────────────────────────────────────────────
message("\n=== Slingshot Summary ===")
message(sprintf("Number of lineages: %d", n_lineages))
message(sprintf("Lineage curve lengths: %s", paste(sapply(sling_curves, function(x) nrow(x$s)), collapse = ", ")))

message("\n=== Pseudotime Ranges by Cell Type ===")
for (ct in CELLTYPES) {
  ct_mask <- colData(sce_sling)$cell_type_L3 == ct
  pt_vals <- colData(sce_sling)$sctour_ptime[ct_mask]
  message(sprintf("  %s: mean=%.3f median=%.3f range=[%.3f, %.3f] n=%d",
                  ct, mean(pt_vals, na.rm=TRUE), median(pt_vals, na.rm=TRUE),
                  min(pt_vals, na.rm=TRUE), max(pt_vals, na.rm=TRUE), sum(ct_mask)))
}

message("\nDone.")
