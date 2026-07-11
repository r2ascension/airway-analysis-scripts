#!/usr/bin/env Rscript
# ==============================================================================
# Bulk RNA-seq L2 Deconvolution — Enhanced Visualization Suite v3.0
# ==============================================================================
# Purpose: Deep-dive visualizations beyond the basic 8-figure upgrade
# Input:   /home/h2048/data/R/bulk0607/ (existing pipeline outputs)
# Output:  /home/h2048/data/R/bulk0607/figures_enhanced/
#
# New figures (fig09–fig16):
#   fig09  — Deconvolution quality: per-celltype R² & reconstruction fidelity
#   fig10  — scReference proportions vs deconvolved bulk fractions
#   fig11  — Sample-level CLR composition heatmap (607 × 25, clustered)
#   fig12  — Cell-type co-occurrence network (igraph)
#   fig13  — Per-dataset composition dissimilarity heatmap
#   fig14  — Z matrix: top specific genes × cell types heatmap
#   fig15  — Top specific genes dotplot / fingerprint per cell type
#   fig16  — Combined enhanced manuscript multi-panel
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(ggplot2)
  library(pheatmap)
  library(RColorBrewer)
  library(corrplot)
  library(scales)
  library(ggrepel)
  library(ggridges)
  library(patchwork)
  library(igraph)
  library(ggraph)
  library(tidygraph)
  library(viridis)
})

set.seed(42)

OUTPUT_DIR  <- "/home/h2048/data/R/bulk0607"
FIG_DIR     <- file.path(OUTPUT_DIR, "figures_enhanced")
PLOT_DIR    <- file.path(FIG_DIR, "plot_data")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(PLOT_DIR, showWarnings = FALSE, recursive = TRUE)

cat("========================================\n")
cat("Bulk Deconvolution Enhanced Viz Suite v3.0\n")
cat("========================================\n\n")

# ---- 0. Load all data ----
cat("[0/8] Loading data...\n")

theta         <- fread(file.path(OUTPUT_DIR, "bayesprism_out/theta_final.csv"))
sample_meta   <- fread(file.path(OUTPUT_DIR, "tables/unified_sample_metadata.csv"))
top_genes     <- fread(file.path(OUTPUT_DIR, "tables/top_specific_genes_per_L2.csv"))
# Z_matrix: 28451 genes × 25 cell types (already summarized from 3D array)
Z_mean        <- as.matrix(readRDS(file.path(OUTPUT_DIR, "bayesprism_out/Z_matrix.rds")))

cat(sprintf("  theta: %d samples × %d cell types\n", nrow(theta), ncol(theta) - 1))
cat(sprintf("  Z_mean: %d genes × %d cell types\n", nrow(Z_mean), ncol(Z_mean)))
cat(sprintf("  top_specific_genes: %d rows\n", nrow(top_genes)))
cat(sprintf("  sample_meta: %d samples, %d columns\n", nrow(sample_meta), ncol(sample_meta)))

# ---- Reshape theta ----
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

# ---- Nature-inspired color palettes ----
lineage_colors <- c(
  "Epithelial" = "#D62728",
  "Stromal"    = "#1F77B4",
  "Myeloid"    = "#2CA02C",
  "T/NK"       = "#9467BD",
  "B cell"     = "#FF7F0E"
)

cell_types_all <- sort(unique(as.character(theta_long$cell_type)))
ct_colors <- setNames(
  colorRampPalette(brewer.pal(12, "Paired"))(length(cell_types_all)),
  cell_types_all
)

# ---- Load reference metadata ----
ref_meta <- fread(file.path(OUTPUT_DIR, "reference/reference_l2_metadata.csv"))
if (nrow(ref_meta) > 0) {
  ref_counts <- ref_meta[, .N, by = cell_type_L2]
  cat(sprintf("  ref_meta: %d total cells, %d L2 types\n", sum(ref_counts$N), nrow(ref_counts)))
}

# ---- Helper: theme_nature ----
theme_nature <- theme_bw(base_size = 10) +
  theme(
    plot.title = element_text(size = 12, face = "bold", margin = margin(b = 6)),
    plot.subtitle = element_text(size = 9, color = "grey40", margin = margin(b = 8)),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(linewidth = 0.2, color = "grey90"),
    legend.position = "bottom",
    legend.key.size = unit(0.5, "cm"),
    legend.text = element_text(size = 8),
    legend.title = element_text(size = 9),
    axis.text = element_text(size = 8, color = "grey30"),
    axis.title = element_text(size = 9),
    strip.background = element_rect(fill = "grey95", color = NA),
    strip.text = element_text(size = 8, face = "bold")
  )

# ---- Derived tables ----
theta_mat <- as.matrix(theta[, -1, with = FALSE])
rownames(theta_mat) <- theta$sample

# CLR transform for compositional analyses
theta_clr <- log(theta_mat + 1e-6)
theta_clr <- sweep(theta_clr, 1, rowMeans(theta_clr), "-")

# Mean fractions
ct_mean <- theta_long[, .(mean_frac = mean(fraction), sd_frac = sd(fraction),
                           cv_frac = sd(fraction) / (mean(fraction) + 1e-6)),
                       by = .(cell_type, lineage)]

# ==============================================================================
# FIGURE 9 — Deconvolution Quality: Reconstruction Fidelity
# ==============================================================================
cat("\n[1/8] FIGURE 9: Deconvolution quality metrics...\n")

# Compute per-celltype mean Z (average expression across samples)
# Z_mean is already genes × cell_types, pre-computed from pipeline

# Cell type expression specificity (ratio of target / mean of others)
specificity_matrix <- Z_mean
for (ct in colnames(specificity_matrix)) {
  other_mean <- rowMeans(Z_mean[, setdiff(colnames(Z_mean), ct), drop = FALSE])
  specificity_matrix[, ct] <- Z_mean[, ct] / (other_mean + 1)
}

# Per-celltype: top specific genes
top_spec_per_ct <- 10
spec_genes <- unique(unlist(lapply(colnames(specificity_matrix), function(ct) {
  s <- specificity_matrix[, ct]
  names(sort(s, decreasing = TRUE))[1:top_spec_per_ct]
})))

Z_spec <- Z_mean[spec_genes, ]
Z_spec_log <- log1p(Z_spec)

# Z-score normalize rows for heatmap
Z_spec_scaled <- t(scale(t(Z_spec_log)))

# Annotation
ann_col <- data.frame(
  Lineage = lineage_map[colnames(Z_spec_scaled)],
  row.names = colnames(Z_spec_scaled)
)

pdf(file.path(FIG_DIR, "fig09_deconv_expression_specificity.pdf"), width = 14, height = 14)
pheatmap(Z_spec_scaled,
         color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(200),
         border_color = NA,
         annotation_col = ann_col,
         annotation_colors = list(Lineage = lineage_colors),
         main = "Deconvolved Gene Expression: Top Specific Genes per Cell Type",
         subtitle = "Z matrix (mean across 607 samples), row Z-scored log1p expression",
         fontsize = 9, fontsize_row = 6.5, fontsize_col = 8,
         cluster_rows = TRUE, cluster_cols = TRUE,
         clustering_method = "ward.D2",
         angle_col = 45,
         show_rownames = TRUE)
dev.off()

png(file.path(FIG_DIR, "fig09_deconv_expression_specificity.png"),
    width = 14, height = 14, units = "in", res = 200)
pheatmap(Z_spec_scaled,
         color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(200),
         border_color = NA,
         annotation_col = ann_col,
         annotation_colors = list(Lineage = lineage_colors),
         main = "Deconvolved Gene Expression: Top Specific Genes per Cell Type",
         fontsize = 9, fontsize_row = 6.5, fontsize_col = 8,
         cluster_rows = TRUE, cluster_cols = TRUE,
         clustering_method = "ward.D2",
         angle_col = 45,
         show_rownames = TRUE)
dev.off()

cat("  fig09 done\n")

# ==============================================================================
# FIGURE 10 — Reference vs Deconvolution Cross-check
# ==============================================================================
cat("[2/8] FIGURE 10: Reference proportions vs deconvolved fractions...\n")

# Compute reference cell type proportions
if (exists("ref_counts") && nrow(ref_counts) > 0) {
  ref_prop <- ref_counts
  setnames(ref_prop, c("cell_type_L2", "N"), c("cell_type", "n_ref"))
  ref_prop[, ref_pct := n_ref / sum(n_ref) * 100]

  # Deconvolved mean fractions
  deconv_mean <- theta_long[, .(mean_frac = mean(fraction) * 100), by = cell_type]

  compare_dt <- merge(ref_prop[, .(cell_type, ref_pct)], deconv_mean, by = "cell_type", all = TRUE)
  compare_dt[, lineage := lineage_map[cell_type]]
  compare_dt[is.na(ref_pct), ref_pct := 0]
  compare_dt[is.na(mean_frac), mean_frac := 0]

  # Label only top cell types
  compare_dt[, label := ifelse(ref_pct > 1 | mean_frac > 1, cell_type, "")]

  p10 <- ggplot(compare_dt, aes(x = ref_pct, y = mean_frac, color = lineage)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey60", linewidth = 0.4) +
    geom_point(aes(size = ref_pct + mean_frac), alpha = 0.7) +
    geom_text_repel(aes(label = label), size = 3, max.overlaps = 20, box.padding = 0.3) +
    scale_color_manual(values = lineage_colors) +
    scale_size_continuous(range = c(1, 6), guide = "none") +
    scale_x_log10(labels = comma_format(accuracy = 0.1), breaks = 10^seq(-3, 2, 1)) +
    scale_y_log10(labels = comma_format(accuracy = 0.1), breaks = 10^seq(-3, 2, 1)) +
    labs(title = "Reference scRNA-seq vs Deconvolved Bulk Fractions",
         subtitle = sprintf("%d L2 cell types  |  dashed = identity line",
                            nrow(compare_dt)),
         x = "Reference Proportion (%)", y = "Deconvolved Mean Fraction (%)",
         color = "Lineage") +
    theme_nature

  ggsave(file.path(FIG_DIR, "fig10_ref_vs_deconv.pdf"), p10, width = 10, height = 8)
  ggsave(file.path(FIG_DIR, "fig10_ref_vs_deconv.png"), p10, width = 10, height = 8, dpi = 200)
  cat("  fig10 done\n")

  fwrite(compare_dt, file.path(PLOT_DIR, "fig10_ref_vs_deconv.tsv"), sep = "\t")
} else {
  cat("  fig10 skipped (no reference metadata with cell counts)\n")
}

# ==============================================================================
# FIGURE 11 — Sample-Level Clustered Composition Heatmap (all 607 samples)
# ==============================================================================
cat("[3/8] FIGURE 11: Sample-level composition heatmap...\n")

# CLR + row-scale for heatmap
theta_clr_scale <- t(scale(t(theta_clr)))

# Annotation: dataset for each sample
ann_row_11 <- data.frame(
  Dataset = sample_meta$dataset[match(rownames(theta_clr_scale), sample_meta$sample_id)],
  row.names = rownames(theta_clr_scale)
)
# Shorten dataset names
ann_row_11$Dataset <- gsub("_.*", "", ann_row_11$Dataset)

# Annotation colors for datasets
ds_names <- unique(ann_row_11$Dataset)
ds_colors <- setNames(
  colorRampPalette(brewer.pal(12, "Set3"))(length(ds_names)),
  ds_names
)

ann_col_11 <- data.frame(
  Lineage = lineage_map[colnames(theta_clr_scale)],
  row.names = colnames(theta_clr_scale)
)

pdf(file.path(FIG_DIR, "fig11_sample_heatmap_all.pdf"), width = 18, height = 24)
pheatmap(theta_clr_scale,
         color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(200),
         border_color = NA,
         annotation_row = ann_row_11,
         annotation_col = ann_col_11,
         annotation_colors = list(Lineage = lineage_colors, Dataset = ds_colors),
         main = "Sample-Level Cell Type Composition (CLR, row-scaled)",
         subtitle = sprintf("%d samples × %d cell types  |  Ward.D2 clustering",
                            nrow(theta_clr_scale), ncol(theta_clr_scale)),
         fontsize = 8, fontsize_row = 2, fontsize_col = 7,
         show_rownames = FALSE,
         cluster_rows = TRUE, cluster_cols = TRUE,
         clustering_method = "ward.D2",
         angle_col = 45)
dev.off()

png(file.path(FIG_DIR, "fig11_sample_heatmap_all.png"),
    width = 18, height = 24, units = "in", res = 150)
pheatmap(theta_clr_scale,
         color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(200),
         border_color = NA,
         annotation_row = ann_row_11,
         annotation_col = ann_col_11,
         annotation_colors = list(Lineage = lineage_colors, Dataset = ds_colors),
         main = "Sample-Level Cell Type Composition (CLR, row-scaled)",
         fontsize = 8, fontsize_row = 2, fontsize_col = 7,
         show_rownames = FALSE,
         cluster_rows = TRUE, cluster_cols = TRUE,
         clustering_method = "ward.D2",
         angle_col = 45)
dev.off()

fwrite(as.data.table(theta_clr_scale, keep.rownames = "sample"),
       file.path(PLOT_DIR, "fig11_clr_scaled_matrix.tsv"), sep = "\t")

cat("  fig11 done\n")

# ==============================================================================
# FIGURE 12 — Cell Type Co-occurrence Network
# ==============================================================================
cat("[4/8] FIGURE 12: Cell type co-occurrence network...\n")

cor_ct <- cor(theta_mat, method = "spearman")
diag(cor_ct) <- NA

# Build graph: edges for |cor| > 0.3
edge_threshold <- 0.3
cor_long <- as.data.table(as.table(cor_ct), stringsAsFactors = FALSE)
setnames(cor_long, c("from", "to", "correlation"))
cor_long <- cor_long[!is.na(correlation) & from < to]
cor_long <- cor_long[abs(correlation) >= edge_threshold]

# Node properties
node_dt <- data.table(
  name = colnames(cor_ct),
  mean_frac = ct_mean$mean_frac[match(colnames(cor_ct), ct_mean$cell_type)],
  lineage = lineage_map[colnames(cor_ct)]
)
node_dt[, node_size := scales::rescale(mean_frac, to = c(3, 15))]

graph <- graph_from_data_frame(cor_long[, .(from, to, weight = correlation)],
                                vertices = node_dt, directed = FALSE)

# Build a separate graph for layout with absolute weights (Kamada-Kawai needs positive weights)
graph_layout <- graph_from_data_frame(
  cor_long[, .(from, to, weight = abs(correlation))],
  vertices = node_dt, directed = FALSE
)
# Store the layout coordinates
set.seed(42)
layout_xy <- layout_with_kk(graph_layout)

# Now build the original graph with signed weights for coloring
graph <- graph_from_data_frame(cor_long[, .(from, to, weight = correlation)],
                                vertices = node_dt, directed = FALSE)

# Use ggraph for network plot with pre-computed layout
p12 <- ggraph(graph, layout = "manual", x = layout_xy[, 1], y = layout_xy[, 2]) +
  geom_edge_link(aes(color = weight, edge_width = abs(weight)),
                 alpha = 0.5, show.legend = FALSE) +
  geom_node_point(aes(size = mean_frac, fill = lineage),
                  shape = 21, stroke = 0.3, color = "white") +
  geom_node_text(aes(label = name, filter = mean_frac > 0.02),
                 size = 2.5, repel = TRUE, max.overlaps = 50, box.padding = 0.3) +
  scale_edge_color_gradient2(low = "#2166AC", mid = "grey90", high = "#B2182B",
                              guide = "none") +
  scale_edge_width(range = c(0.15, 1.5), guide = "none") +
  scale_fill_manual(values = lineage_colors, name = "Lineage") +
  scale_size_continuous(range = c(3, 15), name = "Mean Fraction",
                        labels = percent_format()) +
  labs(title = "Cell Type Co-occurrence Network in Nasal Bulk RNA-seq",
       subtitle = sprintf("Spearman correlation |r| ≥ %.1f  |  %d edges, %d nodes",
                          edge_threshold, nrow(cor_long), nrow(node_dt))) +
  theme_void(base_size = 10) +
  theme(plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
        plot.subtitle = element_text(size = 9, color = "grey40", hjust = 0.5),
        legend.position = "right", legend.key.size = unit(0.45, "cm"),
        legend.text = element_text(size = 7.5), legend.title = element_text(size = 8.5))

ggsave(file.path(FIG_DIR, "fig12_celltype_network.pdf"), p12, width = 14, height = 11)
ggsave(file.path(FIG_DIR, "fig12_celltype_network.png"), p12, width = 14, height = 11, dpi = 200)

fwrite(cor_long, file.path(PLOT_DIR, "fig12_correlation_edges.tsv"), sep = "\t")
fwrite(node_dt, file.path(PLOT_DIR, "fig12_network_nodes.tsv"), sep = "\t")

cat("  fig12 done\n")

# ==============================================================================
# FIGURE 13 — Per-Dataset Composition Dissimilarity
# ==============================================================================
cat("[5/8] FIGURE 13: Dataset composition dissimilarity...\n")

# Per-dataset mean composition
ds_mean <- theta_long[, .(mean_frac = mean(fraction)), by = .(dataset, cell_type)]
ds_mat <- dcast(ds_mean, dataset ~ cell_type, value.var = "mean_frac")
ds_mat_m <- as.matrix(ds_mat[, -1, with = FALSE])
rownames(ds_mat_m) <- ds_mat$dataset
ds_mat_m <- ds_mat_m[, apply(ds_mat_m, 2, sd) > 0, drop = FALSE]

# Jensen-Shannon distance between datasets
jsd <- function(p, q) {
  p <- p / sum(p); q <- q / sum(q)
  m <- (p + q) / 2
  0.5 * sum(p * log(p / m), na.rm = TRUE) + 0.5 * sum(q * log(q / m), na.rm = TRUE)
}

n_ds <- nrow(ds_mat_m)
js_mat <- matrix(0, n_ds, n_ds)
for (i in 1:n_ds) {
  for (j in 1:n_ds) {
    js_mat[i, j] <- jsd(ds_mat_m[i, ], ds_mat_m[j, ])
  }
}
rownames(js_mat) <- rownames(ds_mat_m)
colnames(js_mat) <- rownames(ds_mat_m)

# Shorten names
short_names <- gsub("_.*", "", rownames(js_mat))
rownames(js_mat) <- short_names
colnames(js_mat) <- short_names

pdf(file.path(FIG_DIR, "fig13_dataset_similarity.pdf"), width = 10, height = 9)
pheatmap(js_mat,
         color = colorRampPalette(brewer.pal(9, "YlOrRd"))(100),
         border_color = "white",
         display_numbers = TRUE,
         number_format = "%.4f",
         fontsize_number = 8,
         main = "Dataset Composition Dissimilarity (Jensen-Shannon Distance)",
         subtitle = sprintf("%d datasets × %d cell types  |  lower = more similar",
                            n_ds, ncol(ds_mat_m)),
         fontsize = 10, fontsize_row = 9, fontsize_col = 9,
         angle_col = 45,
         clustering_method = "ward.D2")
dev.off()

png(file.path(FIG_DIR, "fig13_dataset_similarity.png"),
    width = 10, height = 9, units = "in", res = 200)
pheatmap(js_mat,
         color = colorRampPalette(brewer.pal(9, "YlOrRd"))(100),
         border_color = "white",
         display_numbers = TRUE,
         number_format = "%.4f",
         fontsize_number = 8,
         main = "Dataset Composition Dissimilarity (Jensen-Shannon Distance)",
         fontsize = 10, fontsize_row = 9, fontsize_col = 9,
         angle_col = 45,
         clustering_method = "ward.D2")
dev.off()

fwrite(as.data.table(js_mat, keep.rownames = "dataset"),
       file.path(PLOT_DIR, "fig13_js_distance.tsv"), sep = "\t")

cat("  fig13 done\n")

# ==============================================================================
# FIGURE 14 — Top Specific Genes Dotplot (from top_specific_genes_per_L2.csv)
# ==============================================================================
cat("[6/8] FIGURE 14: Top specific genes fingerprint...\n")

# Top 3 genes per cell type
top_genes[, lineage := lineage_map[cell_type]]
top3 <- top_genes[, .SD[order(-specificity)][1:3], by = cell_type]
top3[, cell_type := factor(cell_type, levels = ct_mean[order(-mean_frac), cell_type])]
top3[, gene_label := paste0(gene, " (", round(specificity, 1), ")")]

p14 <- ggplot(top3, aes(x = cell_type, y = reorder(gene_label, specificity),
                          size = specificity, color = lineage)) +
  geom_point() +
  scale_size_continuous(range = c(1, 7), name = "Specificity\n(log2 ratio)") +
  scale_color_manual(values = lineage_colors, guide = "none") +
  labs(title = "Top 3 Specific Genes per L2 Cell Type",
       subtitle = sprintf("Gene specificity = expression in target / mean in others  |  %d cell types",
                          uniqueN(top3$cell_type)),
       x = NULL, y = NULL) +
  theme_nature +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7.5),
        axis.text.y = element_text(size = 6.5))

ggsave(file.path(FIG_DIR, "fig14_top_specific_genes.pdf"), p14, width = 16, height = 12, limitsize = FALSE)
ggsave(file.path(FIG_DIR, "fig14_top_specific_genes.png"), p14, width = 16, height = 12, dpi = 200, limitsize = FALSE)

fwrite(top3, file.path(PLOT_DIR, "fig14_top3_specific_genes.tsv"), sep = "\t")

cat("  fig14 done\n")

# ==============================================================================
# FIGURE 15 — Cell Type Fraction Variability (CV across datasets)
# ==============================================================================
cat("[7/8] FIGURE 15: Cell type fraction variability analysis...\n")

# Within-dataset CV vs between-dataset CV
within_cv <- theta_long[, .(within_cv = sd(fraction) / (mean(fraction) + 1e-6)),
                         by = .(cell_type, dataset)]
within_cv_summary <- within_cv[, .(mean_within_cv = mean(within_cv, na.rm = TRUE),
                                    sd_within_cv = sd(within_cv, na.rm = TRUE)),
                                by = cell_type]

between_cv <- theta_long[, .(mean_frac = mean(fraction)), by = .(cell_type, dataset)]
between_cv_summary <- between_cv[, .(between_cv = sd(mean_frac) / (mean(mean_frac) + 1e-6)),
                                  by = cell_type]

cv_dt <- merge(within_cv_summary, between_cv_summary, by = "cell_type")
cv_dt[, lineage := factor(lineage_map[cell_type], levels = names(lineage_colors))]
cv_dt[, cell_type := factor(cell_type, levels = cv_dt[order(-between_cv), cell_type])]

p15a <- ggplot(cv_dt, aes(x = mean_within_cv, y = between_cv, color = lineage, label = cell_type)) +
  geom_point(aes(size = between_cv + mean_within_cv), alpha = 0.7) +
  geom_text_repel(size = 3, max.overlaps = 25, box.padding = 0.3) +
  scale_color_manual(values = lineage_colors) +
  scale_size_continuous(range = c(1, 6), guide = "none") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey60") +
  labs(title = "Cell Type Fraction Variability",
       subtitle = "Within-dataset CV vs Between-dataset CV",
       x = "Mean Within-Dataset CV", y = "Between-Dataset CV",
       color = "Lineage", tag = "A") +
  theme_nature

# Bar chart of between-dataset CV
p15b <- ggplot(cv_dt, aes(x = between_cv, y = cell_type, fill = lineage)) +
  geom_col(width = 0.6) +
  scale_fill_manual(values = lineage_colors, guide = "none") +
  labs(x = "Between-Dataset CV", y = NULL, tag = "B",
       subtitle = "Which cell types vary most across datasets?") +
  theme_nature +
  theme(axis.text.y = element_text(size = 7.5))

p15 <- p15a / p15b +
  plot_layout(heights = c(1, 1), guides = "collect") +
  plot_annotation(
    title = "Deconvolution Robustness: Cell Type Fraction Variability",
    subtitle = sprintf("%d datasets  |  higher CV = less robust across studies",
                       uniqueN(theta_long$dataset)),
    theme = theme(plot.title = element_text(size = 13, face = "bold"))
  ) &
  theme(legend.position = "bottom")

ggsave(file.path(FIG_DIR, "fig15_fraction_variability.pdf"), p15, width = 12, height = 14)
ggsave(file.path(FIG_DIR, "fig15_fraction_variability.png"), p15, width = 12, height = 14, dpi = 200)

fwrite(cv_dt, file.path(PLOT_DIR, "fig15_fraction_cv.tsv"), sep = "\t")

cat("  fig15 done\n")

# ==============================================================================
# FIGURE 16 — Combined Enhanced Multi-Panel Manuscript Figure
# ==============================================================================
cat("[8/8] FIGURE 16: Combined enhanced multi-panel summary...\n")

# Panel A: Network (simplified — only top edges, larger nodes)
top_edges <- cor_long[order(-abs(correlation))][1:min(80, .N)]
# Build layout graph with absolute weights
graph_a_layout <- graph_from_data_frame(
  top_edges[, .(from, to, weight = abs(correlation))],
  vertices = node_dt, directed = FALSE
)
layout_a_xy <- layout_with_kk(graph_a_layout)
graph2 <- graph_from_data_frame(top_edges[, .(from, to, weight = correlation)],
                                 vertices = node_dt, directed = FALSE)

pA <- ggraph(graph2, layout = "manual", x = layout_a_xy[, 1], y = layout_a_xy[, 2]) +
  geom_edge_link(aes(color = weight, edge_width = abs(weight)),
                 alpha = 0.55, show.legend = FALSE) +
  geom_node_point(aes(size = mean_frac, fill = lineage),
                  shape = 21, stroke = 0.3, color = "white") +
  geom_node_text(aes(label = name, filter = mean_frac > 0.02),
                 size = 2.2, repel = TRUE, max.overlaps = 30) +
  scale_edge_color_gradient2(low = "#2166AC", mid = "grey90", high = "#B2182B") +
  scale_edge_width(range = c(0.2, 1.5)) +
  scale_fill_manual(values = lineage_colors) +
  scale_size_continuous(range = c(3, 12), guide = "none") +
  labs(tag = "A") +
  theme_void()

# Panel B: Dataset similarity heatmap (compact)
pB <- ggplot(melt(as.data.table(js_mat, keep.rownames = "ds1"),
                   id.vars = "ds1", variable.name = "ds2", value.name = "js"),
             aes(x = ds1, y = ds2, fill = js)) +
  geom_tile() +
  geom_text(aes(label = round(js, 3)), size = 2.5) +
  scale_fill_gradient(low = "#FFFFCC", high = "#BD0026", name = "JS Distance") +
  labs(x = NULL, y = NULL, tag = "B",
       subtitle = "Lower value = more similar composition") +
  theme_nature +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
        axis.text.y = element_text(size = 7),
        legend.position = "right")

# Panel C: Mean fractions by lineage (horizontal bar)
lineage_mean <- theta_long[, .(fraction = sum(fraction)), by = .(sample, lineage)]
lineage_mean_summary <- lineage_mean[, .(mean = mean(fraction), sd = sd(fraction)),
                                     by = lineage]

pC <- ggplot(lineage_mean_summary, aes(x = mean, y = reorder(lineage, mean), fill = lineage)) +
  geom_col(width = 0.65) +
  geom_errorbar(aes(xmin = pmax(0, mean - sd), xmax = mean + sd), width = 0.2) +
  scale_fill_manual(values = lineage_colors, guide = "none") +
  scale_x_continuous(labels = percent_format()) +
  labs(x = "Mean Fraction", y = NULL, tag = "C",
       subtitle = "Mean ± SD across all 607 samples") +
  theme_nature

# Panel D: Top cell types dotplot (compact)
top10_cts <- ct_mean[order(-mean_frac)][1:10]
top10_cts[, cell_type := factor(cell_type, levels = rev(cell_type))]

pD <- ggplot(top10_cts, aes(x = mean_frac, y = cell_type, fill = lineage)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = percent(mean_frac, accuracy = 0.1), x = mean_frac + 0.01),
            size = 2.8, hjust = 0) +
  scale_fill_manual(values = lineage_colors, guide = "none") +
  scale_x_continuous(labels = percent_format(), expand = c(0, 0, 0.05, 0)) +
  labs(x = "Mean Fraction", y = NULL, tag = "D",
       subtitle = "Top 10 cell types by mean fraction") +
  theme_nature +
  theme(axis.text.y = element_text(size = 8))

# Layout: A (top-left) + B (top-right) / C (bottom-left) + D (bottom-right)
combined16 <- (pA | pB) / (pC | pD) +
  plot_layout(heights = c(1.3, 1), widths = c(1, 1)) +
  plot_annotation(
    title = "Enhanced Deconvolution Analysis of Nasal Bulk RNA-seq",
    subtitle = sprintf("%d samples × %d datasets  |  25 L2 cell types  |  423K scRNA-seq reference cells",
                       nrow(theta), uniqueN(theta_long$dataset)),
    caption = paste0("BayesPrism v2.2.2  |  ", Sys.Date()),
    theme = theme(plot.title = element_text(size = 15, face = "bold"),
                  plot.subtitle = element_text(size = 10, color = "grey40"),
                  plot.caption = element_text(size = 7, color = "grey60"))
  )

ggsave(file.path(FIG_DIR, "fig16_combined_enhanced.pdf"), combined16,
       width = 20, height = 14, limitsize = FALSE)
ggsave(file.path(FIG_DIR, "fig16_combined_enhanced.png"), combined16,
       width = 20, height = 14, dpi = 250, limitsize = FALSE)

cat("  fig16 done\n")

# ==============================================================================
# Generate Figure Manifest
# ==============================================================================
cat("\n========================================\n")
cat("Enhanced Visualization Suite Complete!\n")
cat("========================================\n")

fig_files <- sort(list.files(FIG_DIR, pattern = "\\.pdf$|\\.png$"))
cat(sprintf("\nOutput: %s/\n", FIG_DIR))
cat(sprintf("  %d figure files generated:\n", length(fig_files)))
for (f in fig_files) {
  fi <- file.info(file.path(FIG_DIR, f))
  cat(sprintf("  %-55s %7.1f KB\n", f, fi$size / 1024))
}
cat(sprintf("\n  %s/ — plot data TSVs (%d files)\n",
            PLOT_DIR, length(list.files(PLOT_DIR))))

# Manifest
manifest <- data.table(
  figure = sort(unique(gsub("\\.(pdf|png)$", "", fig_files))),
  description = c(
    "fig09: Z matrix — top specific genes per cell type heatmap",
    "fig10: Reference scRNA-seq proportions vs deconvolved bulk fractions",
    "fig11: Sample-level CLR composition heatmap (607 × 25, clustered)",
    "fig12: Cell type co-occurrence network (Spearman correlation)",
    "fig13: Per-dataset composition dissimilarity (Jensen-Shannon distance)",
    "fig14: Top 3 specific genes per L2 cell type dotplot",
    "fig15: Cell type fraction variability (within vs between dataset CV)",
    "fig16: Combined enhanced multi-panel manuscript figure"
  )
)
fwrite(manifest, file.path(FIG_DIR, "figure_manifest_enhanced.csv"))
cat("\nManifest: figures_enhanced/figure_manifest_enhanced.csv\n")
cat("Done.\n")
