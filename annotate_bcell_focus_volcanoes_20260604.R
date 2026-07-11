#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(scales)
})

save_plot <- function(plot_obj, path_no_ext, width = 8.2, height = 6.2, dpi = 340) {
  dir.create(dirname(path_no_ext), recursive = TRUE, showWarnings = FALSE)
  ggsave(paste0(path_no_ext, ".pdf"), plot_obj, width = width, height = height, useDingbats = FALSE)
  ggsave(paste0(path_no_ext, ".png"), plot_obj, width = width, height = height, dpi = dpi)
}

is_meaningful_gene <- function(x) {
  x <- as.character(x)
  !grepl("^(ENSG|LOC[0-9]|RP[0-9])", x, perl = TRUE)
}

prepare_df <- function(df, props_df, forced_genes, flip_lfc = FALSE, prop_min_either = 0.05, prop_diff_min = 0.05) {
  if (flip_lfc) {
    df$log2FoldChange <- -df$log2FoldChange
  }

  df <- df %>%
    mutate(
      gene = as.character(gene),
      padj_plot = ifelse(is.na(padj) | padj <= 0, NA_real_, -log10(padj)),
      sig_flag = ifelse("sig" %in% names(.), sig == "sig", !is.na(padj) & padj < 0.05),
      meaningful_flag = is_meaningful_gene(gene)
    )

  if (!is.null(props_df) && nrow(props_df) > 0) {
    props_df <- props_df %>% mutate(gene = as.character(gene))
    df <- df %>% left_join(props_df, by = "gene")
  } else {
    df <- df %>% mutate(prop_group1 = NA_real_, prop_group2 = NA_real_, prop_max = NA_real_, prop_diff = NA_real_)
  }

  df %>%
    mutate(
      prop_supported = ifelse(
        is.na(prop_max) | is.na(prop_diff),
        FALSE,
        prop_max >= prop_min_either & prop_diff >= prop_diff_min
      ),
      forced_flag = gene %in% forced_genes,
      label = ifelse(forced_flag & sig_flag & prop_supported & meaningful_flag, gene, ""),
      point_class = case_when(
        sig_flag & prop_supported & log2FoldChange > 0 ~ "supported_up",
        sig_flag & prop_supported & log2FoldChange < 0 ~ "supported_down",
        sig_flag & !prop_supported ~ "sig_prop_low",
        TRUE ~ "background"
      )
    )
}

plot_one <- function(csv_path,
                     props_path,
                     out_stem,
                     title,
                     subtitle,
                     forced_genes,
                     flip_lfc = FALSE,
                     padj_thr = 0.05,
                     lfc_thr = 0.15,
                     prop_min_either = 0.05,
                     prop_diff_min = 0.05) {
  df <- fread(csv_path)
  stopifnot(all(c("gene", "log2FoldChange", "padj") %in% names(df)))
  props_df <- if (file.exists(props_path)) fread(props_path) else data.frame()
  df2 <- prepare_df(df, props_df, forced_genes, flip_lfc, prop_min_either, prop_diff_min)

  cap_x <- df2 %>%
    filter(sig_flag, prop_supported, is.finite(log2FoldChange)) %>%
    pull(log2FoldChange) %>% abs()
  if (length(cap_x) == 0) {
    cap_x <- abs(df2$log2FoldChange[is.finite(df2$log2FoldChange)])
  }
  x_lim <- min(18, max(4, as.numeric(stats::quantile(cap_x, probs = 0.98, na.rm = TRUE)) + 0.8))

  y_cap <- df2 %>% filter(sig_flag, is.finite(padj_plot)) %>% pull(padj_plot)
  y_lim <- min(260, max(8, as.numeric(stats::quantile(y_cap, probs = 0.98, na.rm = TRUE)) + 4))

  label_df <- df2 %>% filter(nzchar(label), is.finite(padj_plot), abs(log2FoldChange) <= x_lim)
  forced_point_df <- df2 %>% filter(forced_flag, sig_flag, prop_supported, is.finite(padj_plot), abs(log2FoldChange) <= x_lim)

  p <- ggplot(df2, aes(x = log2FoldChange, y = padj_plot)) +
    geom_point(aes(color = point_class), alpha = 0.8, size = 1.2, na.rm = TRUE) +
    geom_point(
      data = forced_point_df,
      aes(fill = point_class),
      shape = 21,
      color = "black",
      stroke = 0.28,
      size = 2.6,
      show.legend = FALSE
    ) +
    geom_label_repel(
      data = label_df,
      aes(label = label),
      size = 3.1,
      seed = 42,
      box.padding = 0.38,
      point.padding = 0.18,
      label.padding = grid::unit(0.14, "lines"),
      label.r = grid::unit(0.14, "lines"),
      fill = alpha("white", 0.95),
      color = "black",
      label.size = 0.15,
      min.segment.length = 0,
      segment.color = alpha("black", 0.28),
      segment.size = 0.28,
      max.overlaps = 50,
      force = 1.1,
      force_pull = 0.15
    ) +
    scale_color_manual(
      values = c(
        supported_up = "#c53a1d",
        supported_down = "#2b6cb0",
        sig_prop_low = "#b8b8b8",
        background = "#ececec"
      ),
      breaks = c("supported_up", "supported_down", "sig_prop_low", "background"),
      labels = c("Upper-airway enriched", "Lower-airway enriched", "DEG but low proportion support", "Background"),
      name = NULL
    ) +
    scale_fill_manual(values = c(
      supported_up = "#c53a1d",
      supported_down = "#2b6cb0",
      sig_prop_low = "#b8b8b8",
      background = "#ececec"
    )) +
    geom_hline(yintercept = -log10(padj_thr), linetype = "dashed", color = alpha("#3b5bdb", 0.8), linewidth = 0.4) +
    geom_vline(xintercept = c(-lfc_thr, lfc_thr), linetype = "dashed", color = alpha("#3b5bdb", 0.8), linewidth = 0.4) +
    annotate("text", x = x_lim * 0.78, y = y_lim * 0.97, label = "Upper airway", color = "#c53a1d", size = 3.6, fontface = "bold") +
    annotate("text", x = -x_lim * 0.78, y = y_lim * 0.97, label = "Lower airway", color = "#2b6cb0", size = 3.6, fontface = "bold") +
    coord_cartesian(xlim = c(-x_lim, x_lim), ylim = c(0, y_lim), clip = "off") +
    labs(
      title = title,
      subtitle = subtitle,
      x = "log2 fold change (positive = upper-airway enriched)",
      y = expression(-log[10](adj.P))
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 15),
      plot.subtitle = element_text(size = 10, color = "#4d4d4d"),
      axis.title = element_text(face = "bold"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#efefef", linewidth = 0.35),
      axis.line = element_line(color = "#7a7a7a", linewidth = 0.25),
      legend.position = "bottom",
      legend.box = "horizontal",
      legend.text = element_text(size = 9)
    )

  save_plot(p, out_stem)
}

main <- function() {
  input_dir <- Sys.getenv("VOLCANO_INPUT_DIR", unset = ".")
  output_dir <- Sys.getenv("VOLCANO_OUTPUT_DIR", unset = file.path(input_dir, "annotated"))
  prop_min_either <- as.numeric(Sys.getenv("VOLCANO_PROP_MIN_EITHER", unset = "0.05"))
  prop_diff_min <- as.numeric(Sys.getenv("VOLCANO_PROP_DIFF_MIN", unset = "0.05"))

  jobs <- list(
    list(
      csv = file.path(input_dir, "memory_b_sinus_vs_respiratory_airway_DESeq2_results.csv"),
      props = file.path(input_dir, "memory_b_sinus_vs_respiratory_airway_gene_props.tsv"),
      stem = file.path(output_dir, "memory_b_sinus_vs_respiratory_airway_annotated_volcano"),
      title = "Memory_B: sinus vs bronchus",
      subtitle = "Positive axis indicates upper-airway enrichment; genes without proportion support are grey and unlabeled",
      forced = c("LINC02397", "MARCH1", "SELENOK", "C9orf16", "CLECL1", "STATH"),
      flip = FALSE
    ),
    list(
      csv = file.path(input_dir, "naive_b_nose_vs_lung_parenchyma_DESeq2_results.csv"),
      props = file.path(input_dir, "naive_b_nose_vs_lung_parenchyma_gene_props.tsv"),
      stem = file.path(output_dir, "naive_b_nose_vs_lung_parenchyma_annotated_volcano"),
      title = "Naive_B: nose vs lung parenchyma",
      subtitle = "Positive axis indicates upper-airway enrichment; genes without proportion support are grey and unlabeled",
      forced = c("RESF1", "C1orf63", "C19orf43", "FAM46C"),
      flip = FALSE
    ),
    list(
      csv = file.path(input_dir, "plasma_sinus_vs_lung_parenchyma_DESeq2_results.csv"),
      props = file.path(input_dir, "plasma_sinus_vs_lung_parenchyma_gene_props.tsv"),
      stem = file.path(output_dir, "plasma_sinus_vs_lung_parenchyma_annotated_volcano"),
      title = "Plasma: sinus vs lung parenchyma",
      subtitle = "Positive axis indicates upper-airway enrichment; genes without proportion support are grey and unlabeled",
      forced = c("SF3B14", "LSMD1", "VIMP", "C19orf10", "GLTSCR2", "FAM46C"),
      flip = FALSE
    )
  )

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  for (job in jobs) {
    message("Rendering: ", basename(job$csv))
    plot_one(
      csv_path = job$csv,
      props_path = job$props,
      out_stem = job$stem,
      title = job$title,
      subtitle = job$subtitle,
      forced_genes = job$forced,
      flip_lfc = isTRUE(job$flip),
      prop_min_either = prop_min_either,
      prop_diff_min = prop_diff_min
    )
  }
}

if (sys.nframe() == 0) {
  main()
}
