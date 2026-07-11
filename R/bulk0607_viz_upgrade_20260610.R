#!/usr/bin/env Rscript
# ==============================================================================
# Bulk RNA-seq L2 Deconvolution — Publication-Grade Visualization Upgrade
# ==============================================================================
# Input:  /home/h2048/data/R/bulk0607/ (existing pipeline outputs)
# Output: /home/h2048/data/R/bulk0607/figures_upgraded/
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(pheatmap)
  library(RColorBrewer)
  library(corrplot)
  library(scales)
  library(ggrepel)
  library(ggridges)
  library(patchwork)
})

set.seed(42)

OUTPUT_DIR  <- "/home/h2048/data/R/bulk0607"
FIG_DIR     <- file.path(OUTPUT_DIR, "figures_upgraded")
PLOT_DIR    <- file.path(FIG_DIR, "plot_data")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(PLOT_DIR, showWarnings = FALSE, recursive = TRUE)

# ---- 0. Load data ----
theta         <- fread(file.path(OUTPUT_DIR, "bayesprism_out/theta_final.csv"))
sample_meta   <- fread(file.path(OUTPUT_DIR, "tables/unified_sample_metadata.csv"))
top_genes     <- fread(file.path(OUTPUT_DIR, "tables/top_specific_genes_per_L2.csv"))

# Reshape theta to long
theta_long <- melt(theta, id.vars = "sample", variable.name = "cell_type", value.name = "fraction")
theta_long[, dataset := sample_meta$dataset[match(sample, sample_meta$sample_id)]]
theta_long[, short_dataset := sub("_.*", "", dataset)]

# ---- Lineage mapping ----
lineage_map <- c(
  "Atypical_Memory_B" = "B cell", "GC_B" = "B cell", "Memory_B" = "B cell",
  "Naive_B" = "B cell", "Plasma" = "B cell",
  "CD4.T.cells" = "T/NK", "CD8.T.cells" = "T/NK", "NK.cells" = "T/NK",
  "Alveolar_Macrophage" = "Myeloid", "DC" = "Myeloid",
  "Interstitial_Macrophage" = "Myeloid", "Mast_cell" = "Myeloid",
  "Monocyte" = "Myeloid", "Neutrophil" = "Myeloid",
  "Alveolar" = "Epithelial", "Basal_Lineage" = "Epithelial",
  "Ciliated_Lineage" = "Epithelial", "Rare_Specialized" = "Epithelial",
  "SMG" = "Epithelial", "Secretory_Lineage" = "Epithelial",
  "Endothelial" = "Stromal", "Fibroblast" = "Stromal",
  "Pericyte" = "Stromal", "Peripheral_neuron_like" = "Stromal",
  "Smooth_Muscle" = "Stromal"
)
theta_long[, lineage := factor(lineage_map[as.character(cell_type)],
                                levels = c("Epithelial", "Stromal", "Myeloid", "T/NK", "B cell"))]

# ---- Color palettes ----
lineage_colors <- c(
  "Epithelial" = "#E41A1C",
  "Stromal"    = "#377EB8",
  "Myeloid"    = "#4DAF4A",
  "T/NK"       = "#984EA3",
  "B cell"     = "#FF7F00"
)

# Per-cell-type colors within each lineage
set_ct_color <- function(cts, pal) {
  n <- length(cts)
  if (n <= 8) {
    brewer.pal(max(n, 3), pal)[seq_len(n)]
  } else {
    colorRampPalette(brewer.pal(8, pal))(n)
  }
}

ct_list <- split(as.character(unique(theta_long$cell_type)), theta_long$lineage[match(unique(theta_long$cell_type), theta_long$cell_type)])
ct_colors <- unlist(lapply(names(ct_list), function(lin) {
  setNames(set_ct_color(ct_list[[lin]], "Set2"), ct_list[[lin]])
}))

# ---- Compute derived tables ----
# Mean fractions by cell type and dataset
mean_ds <- theta_long[, .(mean_frac = mean(fraction), sd_frac = sd(fraction), n = .N),
                       by = .(cell_type, dataset, lineage)]
mean_ds[, se_frac := sd_frac / sqrt(n)]

# Top cell types overall
ct_order <- theta_long[, .(mean = mean(fraction)), by = cell_type][order(-mean)]
top_cts <- ct_order[mean > 0.01, as.character(cell_type)]
cat(sprintf("Top cell types (mean > 1%%): %s\n", paste(top_cts, collapse = ", ")))

# ==============================================================================
# FIGURE 1 — Lineage-level composition faceted by dataset
# ==============================================================================
cat("\n[1/8] Lineage composition by dataset...\n")

lineage_summary <- theta_long[, .(fraction = sum(fraction)), by = .(sample, dataset, lineage)]

p1 <- ggplot(lineage_summary, aes(x = dataset, y = fraction, fill = lineage)) +
  geom_boxplot(outlier.size = 0.4, linewidth = 0.25, width = 0.65) +
  scale_fill_manual(values = lineage_colors) +
  scale_y_continuous(labels = percent_format(), expand = c(0, 0), limits = c(0, NA)) +
  labs(title = "Lineage-Level Composition by Dataset",
       subtitle = sprintf("%d nasal bulk RNA-seq samples across %d datasets",
                          length(unique(theta_long$sample)), uniqueN(theta_long$dataset)),
       x = NULL, y = "Estimated Fraction", fill = "Lineage") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 8),
        legend.position = "bottom",
        panel.grid.major.x = element_blank())

ggsave(file.path(FIG_DIR, "fig01_lineage_by_dataset.pdf"), p1, width = 12, height = 7)
ggsave(file.path(FIG_DIR, "fig01_lineage_by_dataset.png"), p1, width = 12, height = 7, dpi = 200)

# ---- Plot data ----
fwrite(lineage_summary[, .(mean = mean(fraction), sd = sd(fraction), n = .N),
                        by = .(dataset, lineage)],
       file.path(PLOT_DIR, "fig01_lineage_by_dataset.tsv"), sep = "\t")

# ==============================================================================
# FIGURE 2 — Top cell type boxplots by dataset
# ==============================================================================
cat("[2/8] Top cell type distributions by dataset...\n")

theta_top <- theta_long[cell_type %in% top_cts]
theta_top[, cell_type := factor(cell_type, levels = top_cts)]

p2 <- ggplot(theta_top, aes(x = dataset, y = fraction, fill = cell_type)) +
  geom_boxplot(outlier.size = 0.3, linewidth = 0.2, width = 0.7) +
  facet_wrap(~ cell_type, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = ct_colors, guide = "none") +
  scale_y_continuous(labels = percent_format()) +
  labs(title = "Top Cell Type Distributions Across Datasets",
       subtitle = sprintf("Cell types with mean fraction > 1%% (%d types)", length(top_cts)),
       x = NULL, y = "Estimated Fraction") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
        strip.background = element_rect(fill = "grey90"),
        panel.grid.major.x = element_blank())

ggsave(file.path(FIG_DIR, "fig02_top_celltypes_by_dataset.pdf"), p2,
       width = 16, height = 3.5 * ceiling(length(top_cts) / 4), limitsize = FALSE)
ggsave(file.path(FIG_DIR, "fig02_top_celltypes_by_dataset.png"), p2,
       width = 16, height = 3.5 * ceiling(length(top_cts) / 4), dpi = 200, limitsize = FALSE)

fwrite(theta_top, file.path(PLOT_DIR, "fig02_top_celltypes.tsv"), sep = "\t")

# ==============================================================================
# FIGURE 3 — Composition PCA with dataset ellipses
# ==============================================================================
cat("[3/8] Composition PCA with improved styling...\n")

theta_mat <- as.matrix(theta[, -1, with = FALSE])
rownames(theta_mat) <- theta$sample
theta_clr <- log(theta_mat + 1e-6)
theta_clr <- sweep(theta_clr, 1, rowMeans(theta_clr), "-")
theta_scale <- scale(theta_clr)
theta_scale <- theta_scale[, apply(theta_scale, 2, sd, na.rm = TRUE) > 0, drop = FALSE]

pca_res <- prcomp(theta_scale, center = FALSE, scale. = FALSE)
var_exp <- round(summary(pca_res)$importance[2, 1:3] * 100, 1)

pca_dt <- data.table(
  sample = rownames(pca_res$x),
  PC1 = pca_res$x[, 1], PC2 = pca_res$x[, 2], PC3 = pca_res$x[, 3],
  dataset = sample_meta$dataset[match(rownames(pca_res$x), sample_meta$sample_id)]
)
pca_dt[, short_ds := sub("_.*", "", dataset)]

# Loadings
loadings_dt <- data.table(
  cell_type = colnames(theta_scale),
  PC1_load = pca_res$rotation[, 1],
  PC2_load = pca_res$rotation[, 2]
)
loadings_dt[, lineage := factor(lineage_map[cell_type], levels = names(lineage_colors))]
top_load <- loadings_dt[order(-sqrt(PC1_load^2 + PC2_load^2))][1:12]

p3a <- ggplot(pca_dt, aes(x = PC1, y = PC2, color = dataset)) +
  stat_ellipse(level = 0.68, linewidth = 0.4, alpha = 0.25, geom = "polygon") +
  geom_point(size = 1.8, alpha = 0.55, stroke = 0.15) +
  geom_segment(data = top_load, aes(x = 0, y = 0, xend = PC1_load * max(abs(pca_dt$PC1)) * 1.05,
                                     yend = PC2_load * max(abs(pca_dt$PC2)) * 1.05),
               arrow = arrow(length = unit(0.12, "cm")), color = "grey30", linewidth = 0.3,
               inherit.aes = FALSE) +
  geom_text_repel(data = top_load,
                  aes(x = PC1_load * max(abs(pca_dt$PC1)) * 1.1,
                      y = PC2_load * max(abs(pca_dt$PC2)) * 1.1,
                      label = cell_type),
                  size = 2.8, color = "grey20", inherit.aes = FALSE, max.overlaps = 20) +
  scale_color_brewer(palette = "Paired") +
  labs(title = "PCA of L2 Cell Type Composition (CLR-transformed)",
       subtitle = sprintf("PC1: %.1f%%, PC2: %.1f%%  |  %d samples, %d cell types",
                          var_exp[1], var_exp[2], nrow(pca_dt), ncol(theta_scale)),
       x = sprintf("PC1 (%.1f%%)", var_exp[1]),
       y = sprintf("PC2 (%.1f%%)", var_exp[2]),
       color = "Dataset") +
  theme_bw(base_size = 11) +
  guides(color = guide_legend(ncol = 2, override.aes = list(size = 2.5, alpha = 1)))

ggsave(file.path(FIG_DIR, "fig03a_composition_pca.pdf"), p3a, width = 12, height = 8)
ggsave(file.path(FIG_DIR, "fig03a_composition_pca.png"), p3a, width = 12, height = 8, dpi = 200)

# ---- PCA loadings barplot ----
loadings_long <- melt(loadings_dt[order(-abs(PC1_load))][1:15],
                       id.vars = c("cell_type", "lineage"),
                       measure.vars = c("PC1_load", "PC2_load"),
                       variable.name = "PC", value.name = "loading")
loadings_long[, PC := gsub("_load", "", PC)]
loadings_long[, cell_type := factor(cell_type, levels = rev(unique(cell_type)))]

p3b <- ggplot(loadings_long, aes(x = loading, y = cell_type, fill = lineage)) +
  geom_col(width = 0.65) +
  facet_wrap(~ PC, scales = "free_x") +
  scale_fill_manual(values = lineage_colors) +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  labs(title = "Top Cell Type Loadings on PC1/PC2",
       x = "Loading", y = NULL) +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom")

ggsave(file.path(FIG_DIR, "fig03b_pca_loadings.pdf"), p3b, width = 10, height = 5)
ggsave(file.path(FIG_DIR, "fig03b_pca_loadings.png"), p3b, width = 10, height = 5, dpi = 200)

fwrite(pca_dt, file.path(PLOT_DIR, "fig03_pca_scores.tsv"), sep = "\t")
fwrite(loadings_dt, file.path(PLOT_DIR, "fig03_pca_loadings.tsv"), sep = "\t")

# ==============================================================================
# FIGURE 4 — Mean fraction dotplot (cell types × datasets)
# ==============================================================================
cat("[4/8] Mean fraction dotplot...\n")

# Focus on cell types with at least 0.5% mean in at least one dataset
ct_dataset_max <- mean_ds[, .(max_mean = max(mean_frac)), by = cell_type]
cts_keep <- ct_dataset_max[max_mean > 0.005, as.character(cell_type)]

dot_dt <- mean_ds[cell_type %in% cts_keep]
dot_dt[, cell_type := factor(cell_type, levels = rev(ct_order[mean > 0.005, as.character(cell_type)]))]

p4 <- ggplot(dot_dt, aes(x = dataset, y = cell_type, size = mean_frac, color = lineage)) +
  geom_point() +
  scale_size_continuous(range = c(0.5, 8), labels = percent_format(), name = "Mean Fraction") +
  scale_color_manual(values = lineage_colors, name = "Lineage") +
  labs(title = "Mean Cell Type Fractions: Datasets × Cell Types",
       subtitle = sprintf("Cell types with > 0.5%% mean in at least one dataset (%d types shown)",
                          length(cts_keep)),
       x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 8.5),
        panel.grid.minor = element_blank())

ggsave(file.path(FIG_DIR, "fig04_mean_fraction_dotplot.pdf"), p4, width = 13, height = 8)
ggsave(file.path(FIG_DIR, "fig04_mean_fraction_dotplot.png"), p4, width = 13, height = 8, dpi = 200)

fwrite(dot_dt, file.path(PLOT_DIR, "fig04_mean_fraction_dotplot.tsv"), sep = "\t")

# ==============================================================================
# FIGURE 5 — Cell type correlation (improved)
# ==============================================================================
cat("[5/8] Cell type correlation with lineage annotation...\n")

theta_use <- theta_mat[, apply(theta_mat, 2, sd, na.rm = TRUE) > 0, drop = FALSE]
cor_ct <- cor(theta_use, method = "spearman")

# Annotation
ann_row <- data.frame(
  Lineage = lineage_map[colnames(cor_ct)],
  row.names = colnames(cor_ct)
)
ann_colors <- list(Lineage = lineage_colors)

pdf(file.path(FIG_DIR, "fig05_celltype_correlation.pdf"), width = 14, height = 12)
pheatmap(cor_ct,
         color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(200),
         border_color = NA,
         annotation_row = ann_row, annotation_col = ann_row,
         annotation_colors = ann_colors,
         annotation_names_row = FALSE, annotation_names_col = FALSE,
         main = "L2 Cell Type Fraction Correlation (Spearman)",
         fontsize = 9, fontsize_row = 8, fontsize_col = 8,
         display_numbers = TRUE, number_format = "%.2f",
         fontsize_number = 6, number_color = "grey30",
         angle_col = 45,
         clustering_method = "ward.D2")
dev.off()

png(file.path(FIG_DIR, "fig05_celltype_correlation.png"), width = 14, height = 12, units = "in", res = 200)
pheatmap(cor_ct,
         color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(200),
         border_color = NA,
         annotation_row = ann_row, annotation_col = ann_row,
         annotation_colors = ann_colors,
         annotation_names_row = FALSE, annotation_names_col = FALSE,
         main = "L2 Cell Type Fraction Correlation (Spearman)",
         fontsize = 9, fontsize_row = 8, fontsize_col = 8,
         display_numbers = TRUE, number_format = "%.2f",
         fontsize_number = 6, number_color = "grey30",
         angle_col = 45,
         clustering_method = "ward.D2")
dev.off()

fwrite(as.data.table(cor_ct, keep.rownames = "cell_type"),
       file.path(PLOT_DIR, "fig05_correlation_matrix.tsv"), sep = "\t")

# ==============================================================================
# FIGURE 6 — Per-dataset stacked bar (top 5 datasets by sample count)
# ==============================================================================
cat("[6/8] Per-dataset stacked bar for largest datasets...\n")

ds_counts <- sample_meta[, .N, by = dataset][order(-N)]
top5_datasets <- ds_counts[1:min(5, .N), dataset]
cat(sprintf("  Top datasets: %s\n", paste(top5_datasets, collapse = ", ")))

# Use top 10 cell types + "Other" for readability
top15_cts <- ct_order[1:15, as.character(cell_type)]
theta_stacked <- theta_long[dataset %in% top5_datasets]
theta_stacked[, display_ct := ifelse(cell_type %in% top15_cts, as.character(cell_type), "Other")]
theta_stacked <- theta_stacked[, .(fraction = sum(fraction)), by = .(sample, dataset, display_ct)]

ct_colors_stacked <- c(ct_colors[intersect(top15_cts, names(ct_colors))], "Other" = "grey85")

p6 <- ggplot(theta_stacked, aes(x = sample, y = fraction, fill = display_ct)) +
  geom_col(width = 0.8, color = NA) +
  facet_wrap(~ dataset, scales = "free_x", ncol = 1) +
  scale_fill_manual(values = ct_colors_stacked) +
  scale_y_continuous(expand = c(0, 0), labels = percent_format()) +
  labs(title = "Sample-Level Cell Type Composition (Top 5 Datasets)",
       subtitle = sprintf("Top 15 cell types + Other  |  %d samples shown",
                          uniqueN(theta_stacked$sample)),
       x = "Sample", y = "Estimated Fraction", fill = "Cell Type") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        panel.grid.major.x = element_blank(),
        strip.background = element_rect(fill = "grey90"))

ggsave(file.path(FIG_DIR, "fig06_stacked_by_dataset.pdf"), p6,
       width = 16, height = 3 * length(top5_datasets), limitsize = FALSE)
ggsave(file.path(FIG_DIR, "fig06_stacked_by_dataset.png"), p6,
       width = 16, height = 3 * length(top5_datasets), dpi = 200, limitsize = FALSE)

fwrite(theta_stacked, file.path(PLOT_DIR, "fig06_stacked_data.tsv"), sep = "\t")

# ==============================================================================
# FIGURE 7 — Lineage composition ridge/box by dataset (compact view)
# ==============================================================================
cat("[7/8] Top 8 cell type violin plots...\n")

top8_cts <- head(top_cts, 8)
theta_ridge <- theta_long[cell_type %in% top8_cts]
theta_ridge[, cell_type := factor(cell_type, levels = top8_cts)]

p7 <- ggplot(theta_ridge, aes(x = fraction, y = dataset, fill = lineage)) +
  ggridges::geom_density_ridges(alpha = 0.7, scale = 1.2, linewidth = 0.2,
                                 quantile_lines = TRUE, quantiles = 2) +
  facet_wrap(~ cell_type, scales = "free_x", ncol = 4) +
  scale_fill_manual(values = lineage_colors, guide = "none") +
  scale_x_continuous(labels = percent_format()) +
  labs(title = "Top 8 Cell Type Distributions Across Datasets",
       subtitle = "Ridgeline density plots  |  median line shown",
       x = "Estimated Fraction", y = NULL) +
  theme_bw(base_size = 10) +
  theme(strip.background = element_rect(fill = "grey90"))

ggsave(file.path(FIG_DIR, "fig07_ridge_by_dataset.pdf"), p7, width = 16, height = 8)
ggsave(file.path(FIG_DIR, "fig07_ridge_by_dataset.png"), p7, width = 16, height = 8, dpi = 200)

fwrite(theta_ridge, file.path(PLOT_DIR, "fig07_ridge_data.tsv"), sep = "\t")

# ==============================================================================
# FIGURE 8 — Combined multi-panel summary figure (Figure X for manuscript)
# ==============================================================================
cat("[8/8] Combined multi-panel summary figure...\n")

# Panel A: Lineage boxplot (p1 simplified)
pA <- ggplot(lineage_summary, aes(x = dataset, y = fraction, fill = lineage)) +
  geom_boxplot(outlier.size = 0.3, linewidth = 0.2, width = 0.7) +
  scale_fill_manual(values = lineage_colors) +
  scale_y_continuous(labels = percent_format()) +
  labs(x = NULL, y = "Fraction", tag = "A") +
  theme_bw(base_size = 9) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 7),
        legend.position = "right", legend.key.size = unit(0.4, "cm"),
        legend.text = element_text(size = 7), legend.title = element_text(size = 8))

# Panel B: Top cell type mean dotplot (simplified)
dot_simple <- mean_ds[cell_type %in% top_cts]
dot_simple[, cell_type := factor(cell_type, levels = rev(top_cts))]
pB <- ggplot(dot_simple, aes(x = dataset, y = cell_type, size = mean_frac, color = cell_type)) +
  geom_point() +
  scale_size_continuous(range = c(0.8, 6), labels = percent_format(), name = "Fraction") +
  scale_color_manual(values = ct_colors, guide = "none") +
  labs(x = NULL, y = NULL, tag = "B") +
  theme_bw(base_size = 9) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 7),
        axis.text.y = element_text(size = 8), legend.position = "right")

# Panel C: PCA
pC <- ggplot(pca_dt, aes(x = PC1, y = PC2, color = dataset)) +
  stat_ellipse(level = 0.68, linewidth = 0.3, alpha = 0.2, geom = "polygon") +
  geom_point(size = 1.2, alpha = 0.5) +
  scale_color_brewer(palette = "Paired") +
  labs(x = sprintf("PC1 (%.1f%%)", var_exp[1]),
       y = sprintf("PC2 (%.1f%%)", var_exp[2]),
       color = NULL, tag = "C") +
  theme_bw(base_size = 9) +
  theme(legend.position = "right", legend.key.size = unit(0.35, "cm"),
        legend.text = element_text(size = 6.5)) +
  guides(color = guide_legend(ncol = 2))

# Panel D: Mean fractions bar chart
mean_all <- theta_long[, .(mean = mean(fraction), sd = sd(fraction)),
                        by = .(cell_type, lineage)]
mean_all[, cell_type := factor(cell_type, levels = mean_all[order(-mean), cell_type])]
mean_all <- mean_all[mean > 0.001]

pD <- ggplot(mean_all, aes(x = cell_type, y = mean, fill = lineage)) +
  geom_col(width = 0.7) +
  geom_errorbar(aes(ymin = pmax(0, mean - sd), ymax = mean + sd), width = 0.2, linewidth = 0.25) +
  scale_fill_manual(values = lineage_colors, guide = "none") +
  scale_y_continuous(labels = percent_format()) +
  labs(x = NULL, y = "Mean Fraction", tag = "D") +
  theme_bw(base_size = 9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7.5))

# Combine: A top row, B+C+D bottom row
combined <- (pA | pB) / (pC | pD) +
  plot_layout(heights = c(1, 1.3), guides = "collect") +
  plot_annotation(
    title = "BayesPrism L2 Deconvolution of Nasal Bulk RNA-seq",
    subtitle = sprintf("%d samples × %d datasets  |  25 L2 cell types  |  423K scRNA-seq reference cells",
                       uniqueN(theta_long$sample), uniqueN(theta_long$dataset)),
    theme = theme(plot.title = element_text(size = 14, face = "bold"),
                  plot.subtitle = element_text(size = 10, color = "grey40"))
  )

ggsave(file.path(FIG_DIR, "fig08_combined_summary.pdf"), combined, width = 18, height = 12)
ggsave(file.path(FIG_DIR, "fig08_combined_summary.png"), combined, width = 18, height = 12, dpi = 250)

# ==============================================================================
# Final manifest
# ==============================================================================
cat("\n=== Visualization Upgrade Complete ===\n")
fig_files <- sort(list.files(FIG_DIR, pattern = "\\.pdf$|\\.png$", recursive = TRUE))
cat(sprintf("Output: %s/\n", FIG_DIR))
cat(sprintf("  %d figure files generated\n", length(fig_files)))
for (f in fig_files) {
  fi <- file.info(file.path(FIG_DIR, f))
  cat(sprintf("  %-50s %6.1f KB\n", f, fi$size / 1024))
}
cat(sprintf("  %s/ — plot data TSVs\n", PLOT_DIR))
cat(sprintf("  %d plot data files\n", length(list.files(PLOT_DIR))))

# Write figure manifest
manifest <- data.table(
  figure = fig_files,
  description = c(
    "fig01_lineage_by_dataset: lineage boxplots",
    "fig02_top_celltypes_by_dataset: top CT distributions",
    "fig03a_composition_pca: CLR PCA with loadings",
    "fig03b_pca_loadings: PC1/PC2 loading barplots",
    "fig04_mean_fraction_dotplot: dataset x CT dotplot",
    "fig05_celltype_correlation: Spearman correlation heatmap",
    "fig06_stacked_by_dataset: per-dataset stacked bars",
    "fig07_ridge_by_dataset: ridgeline density plots",
    "fig08_combined_summary: multi-panel manuscript figure"
  )[match(gsub("\\.(pdf|png)$", "", fig_files),
          c("fig01_lineage_by_dataset", "fig02_top_celltypes_by_dataset",
            "fig03a_composition_pca", "fig03b_pca_loadings",
            "fig04_mean_fraction_dotplot", "fig05_celltype_correlation",
            "fig06_stacked_by_dataset", "fig07_ridge_by_dataset",
            "fig08_combined_summary"))]
)
fwrite(manifest, file.path(FIG_DIR, "figure_manifest.csv"))
cat("\nManifest saved.\n")
cat("Done.\n")
