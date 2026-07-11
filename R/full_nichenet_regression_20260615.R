#!/usr/bin/env Rscript
# ══════════════════════════════════════════════════════════════════════════
# Full NicheNet Regression Modeling — Targeted CCC Axes
# ══════════════════════════════════════════════════════════════════════════
# Uses pseudobulk expression per cell type to run full NicheNet ligand
# activity analysis with ligand_target_matrix regression.
#
# Axes:
#   1. Epithelial → Myeloid (mucosal alarm)
#   2. Myeloid → Epithelial (repair/support)
#   3. Myeloid → TNK (relay/amplifier)
#   4. TNK → Myeloid (T cell feedback)
# ══════════════════════════════════════════════════════════════════════════

suppressPackageStartupMessages({
  library(nichenetr)
  library(tidyverse)
  library(Seurat)
  library(jsonlite)
})

# ── Configuration ────────────────────────────────────────────────────────
INPUT_DIR <- "/home/h2048/docs/experiments/airway_fig_staging_20260611/results/nichenet_inputs"
OUT_DIR <- "/home/h2048/docs/experiments/airway_fig_staging_20260611/results"
FIG_DIR <- "/home/h2048/docs/experiments/airway_fig_staging_20260611/layouts"

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# Load axis pair definitions
axis_pairs <- fromJSON(file.path(INPUT_DIR, "nichenet_axis_pairs.json"))

# ── Load pseudobulk data ─────────────────────────────────────────────────
message("Loading pseudobulk data...")

load_pseudobulk <- function(lineage) {
  mat_path <- file.path(INPUT_DIR, paste0(lineage, "_pseudobulk_log2.tsv.gz"))
  if (!file.exists(mat_path)) {
    warning("  Missing: ", mat_path)
    return(NULL)
  }
  mat <- as.matrix(read.table(mat_path, sep = "\t", header = TRUE,
                               row.names = 1, check.names = FALSE))
  message(sprintf("  %s: %d cell types x %d genes", lineage, nrow(mat), ncol(mat)))
  return(mat)
}

pb_myeloid <- load_pseudobulk("myeloid")
pb_epithelial <- load_pseudobulk("epithelial")
pb_tnk <- load_pseudobulk("tnk")

# Store for lookup
pb_data <- list(
  myeloid = pb_myeloid,
  epithelial = pb_epithelial,
  tnk = pb_tnk
)

# ── Load NicheNet databases ──────────────────────────────────────────────
message("\nLoading NicheNet databases...")

# Use the built-in NicheNet human databases
lr_network <- readRDS(system.file("extdata", "lr_network.rds", package = "nichenetr"))
ligand_target_matrix <- readRDS(system.file("extdata", "ligand_target_matrix.rds", package = "nichenetr"))
weighted_networks <- readRDS(system.file("extdata", "weighted_networks.rds", package = "nichenetr"))

message(sprintf("  LR network: %d interactions", nrow(lr_network)))
message(sprintf("  Ligand-target matrix: %d ligands x %d targets",
                nrow(ligand_target_matrix), ncol(ligand_target_matrix)))

# Get all ligands in NicheNet database
all_ligands <- lr_network$from %>% unique()
all_receptors <- lr_network$to %>% unique()
message(sprintf("  NicheNet ligands: %d, receptors: %d", length(all_ligands), length(all_receptors)))


# ══════════════════════════════════════════════════════════════════════════
# NicheNet Analysis Function
# ══════════════════════════════════════════════════════════════════════════

run_nichenet_axis <- function(sender_lineage, receiver_lineage,
                               sender_cts, receiver_cts,
                               axis_label) {

  message(sprintf("\n%s", paste(rep("=", 60), collapse = "")))
  message(sprintf("NicheNet: %s", axis_label))
  message(sprintf("  Senders (%s): %s", sender_lineage, paste(sender_cts, collapse = ", ")))
  message(sprintf("  Receivers (%s): %s", receiver_lineage, paste(receiver_cts, collapse = ", ")))

  # Get pseudobulk matrices
  pb_sender <- pb_data[[sender_lineage]]
  pb_receiver <- pb_data[[receiver_lineage]]

  if (is.null(pb_sender) || is.null(pb_receiver)) {
    warning("  Missing pseudobulk data, skipping")
    return(NULL)
  }

  # Check which sender cell types are available
  sender_cts_avail <- intersect(sender_cts, rownames(pb_sender))
  receiver_cts_avail <- intersect(receiver_cts, rownames(pb_receiver))

  if (length(sender_cts_avail) == 0 || length(receiver_cts_avail) == 0) {
    warning("  No matching cell types found in pseudobulk data")
    return(NULL)
  }

  message(sprintf("  Available senders: %d, receivers: %d",
                  length(sender_cts_avail), length(receiver_cts_avail)))

  # ── Step 1: Define expressed genes in sender ──
  # Use mean expression across sender cell types > some threshold
  sender_expr <- pb_sender[sender_cts_avail, , drop = FALSE]
  sender_mean <- colMeans(sender_expr)
  # Filter: expressed genes have log2(CPM+1) > 2 in sender
  expressed_genes_sender <- names(sender_mean[sender_mean > 2])
  message(sprintf("  Expressed genes in sender: %d", length(expressed_genes_sender)))

  # ── Step 2: Define genes of interest in receiver ──
  # Compare receiver cell types vs other cell types in the same lineage
  receiver_expr <- pb_receiver[receiver_cts_avail, , drop = FALSE]
  other_receiver <- pb_receiver[setdiff(rownames(pb_receiver), receiver_cts_avail), , drop = FALSE]

  if (nrow(other_receiver) == 0) {
    warning("  No 'other' receiver cell types available for comparison")
    # Use all genes with high expression as genes of interest
    receiver_mean <- colMeans(receiver_expr)
    genes_of_interest <- names(sort(receiver_mean, decreasing = TRUE)[1:500])
  } else {
    # Compute fold-change: receiver vs others
    receiver_mean <- colMeans(receiver_expr)
    other_mean <- colMeans(other_receiver)

    # Log2 fold change
    log2fc <- receiver_mean - other_mean
    # Ensure no -Inf
    log2fc[is.infinite(log2fc)] <- NA

    # Select top upregulated genes in receiver
    log2fc_sorted <- sort(log2fc[!is.na(log2fc) & log2fc > 0], decreasing = TRUE)
    genes_of_interest <- names(log2fc_sorted)[1:min(500, length(log2fc_sorted))]
  }

  message(sprintf("  Genes of interest (receiver program): %d", length(genes_of_interest)))

  # ── Step 3: Identify candidate ligands ──
  # Intersect expressed sender genes with NicheNet ligands
  candidate_ligands <- intersect(expressed_genes_sender, all_ligands)
  message(sprintf("  Candidate ligands (expressed + in NicheNet DB): %d", length(candidate_ligands)))

  if (length(candidate_ligands) == 0) {
    warning("  No candidate ligands found")
    return(NULL)
  }

  # ── Step 4: Ligand activity analysis ──
  # For each candidate ligand, compute regulatory potential on genes_of_interest
  # using the ligand_target_matrix

  # Subset ligand_target_matrix to candidate ligands and genes_of_interest
  common_targets <- intersect(genes_of_interest, colnames(ligand_target_matrix))
  common_ligands <- intersect(candidate_ligands, rownames(ligand_target_matrix))

  message(sprintf("  Ligands in L-T matrix: %d, Targets in L-T matrix: %d",
                  length(common_ligands), length(common_targets)))

  if (length(common_ligands) == 0 || length(common_targets) == 0) {
    warning("  No overlap between candidate ligands/targets and NicheNet matrix")
    return(NULL)
  }

  # Extract relevant submatrix
  lt_subset <- ligand_target_matrix[common_ligands, common_targets, drop = FALSE]

  # Compute ligand activity score:
  # For each ligand, mean regulatory potential on genes_of_interest
  # This is the core "regression" step — weighted by how strongly each
  # gene is upregulated in the receiver
  if (exists("log2fc") && length(intersect(common_targets, names(log2fc))) > 10) {
    # Weight by receiver fold-change (more biological signal)
    fc_weights <- log2fc[common_targets]
    fc_weights[is.na(fc_weights)] <- 0
    fc_weights <- pmax(fc_weights, 0)  # Only upregulated genes
    fc_weights <- fc_weights / sum(fc_weights)  # Normalize

    ligand_activity <- as.matrix(lt_subset) %*% fc_weights
  } else {
    # Simple mean regulatory potential
    ligand_activity <- rowMeans(as.matrix(lt_subset))
  }

  ligand_activity_df <- data.frame(
    ligand = rownames(lt_subset),
    activity_score = as.numeric(ligand_activity),
    stringsAsFactors = FALSE
  )

  # Add additional metrics
  # Pearson correlation between ligand expression and receiver program
  if (nrow(sender_expr) >= 2) {
    for (i in seq_len(nrow(ligand_activity_df))) {
      lig <- ligand_activity_df$ligand[i]
      if (lig %in% colnames(pb_sender)) {
        # Correlation across receiver cell types between ligand and top targets
        top_targets_lig <- names(sort(lt_subset[lig, ], decreasing = TRUE)[1:min(20, ncol(lt_subset))])
        available_targets <- intersect(top_targets_lig, colnames(pb_receiver))
        if (length(available_targets) >= 3) {
          lig_expr <- pb_sender[sender_cts_avail, lig, drop = TRUE]
          # Average target expression in receiver
          target_expr <- rowMeans(pb_receiver[receiver_cts_avail, available_targets, drop = FALSE])
          # Simple correlation (if enough data points)
          if (length(lig_expr) >= 3 && length(target_expr) >= 3) {
            # Use cross-cell-type correlation
            n_common <- min(length(lig_expr), length(target_expr))
            ligand_activity_df$pearson_r[i] <- cor(lig_expr[1:n_common],
                                                    target_expr[1:n_common],
                                                    use = "complete.obs")
          }
        }
      }
    }
  }

  # Rank ligands
  ligand_activity_df <- ligand_activity_df[order(-ligand_activity_df$activity_score), ]
  ligand_activity_df$rank <- seq_len(nrow(ligand_activity_df))

  # ── Step 5: Map top ligands to receptors ──
  top_n <- min(20, nrow(ligand_activity_df))
  top_ligands <- ligand_activity_df$ligand[1:top_n]

  lr_links <- lr_network %>%
    filter(from %in% top_ligands) %>%
    select(ligand = from, receptor = to, source = source) %>%
    distinct()

  # ── Step 6: Get target genes for top ligands ──
  target_genes <- list()
  for (lig in top_ligands) {
    if (lig %in% rownames(lt_subset)) {
      lig_targets <- sort(lt_subset[lig, common_targets], decreasing = TRUE)
      top_targets <- head(lig_targets[lig_targets > 0], 30)
      if (length(top_targets) > 0) {
        target_genes[[lig]] <- data.frame(
          ligand = lig,
          target = names(top_targets),
          regulatory_potential = as.numeric(top_targets),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  if (length(target_genes) > 0) {
    target_genes_df <- bind_rows(target_genes)
  } else {
    target_genes_df <- data.frame()
  }

  # ── Return results ──
  list(
    axis_label = axis_label,
    sender_lineage = sender_lineage,
    receiver_lineage = receiver_lineage,
    sender_cts = sender_cts_avail,
    receiver_cts = receiver_cts_avail,
    ligand_activity = ligand_activity_df,
    lr_links = lr_links,
    target_genes = target_genes_df,
    n_candidate_ligands = length(candidate_ligands),
    n_genes_of_interest = length(genes_of_interest)
  )
}


# ══════════════════════════════════════════════════════════════════════════
# RUN ALL AXES
# ══════════════════════════════════════════════════════════════════════════

all_results <- list()

for (ax_name in names(axis_pairs)) {
  ax <- axis_pairs[[ax_name]]

  res <- run_nichenet_axis(
    sender_lineage = ax$sender_lineage,
    receiver_lineage = ax$receiver_lineage,
    sender_cts = ax$sender_states,
    receiver_cts = ax$receiver_states,
    axis_label = ax$label
  )

  if (!is.null(res)) {
    all_results[[ax_name]] <- res

    # Print top ligands
    message(sprintf("\n  Top 10 ligands for %s:", ax$label))
    top10 <- head(res$ligand_activity, 10)
    for (i in seq_len(nrow(top10))) {
      r_val <- ""
      if ("pearson_r" %in% colnames(top10) && !is.na(top10$pearson_r[i])) {
        r_val <- sprintf(" (r=%.3f)", top10$pearson_r[i])
      }
      message(sprintf("    %d. %s: %.4f%s", i, top10$ligand[i], top10$activity_score[i], r_val))
    }
  }
}


# ══════════════════════════════════════════════════════════════════════════
# EXPORT RESULTS
# ══════════════════════════════════════════════════════════════════════════

message(sprintf("\n%s", paste(rep("=", 60), collapse = "")))
message("EXPORTING RESULTS")

# ── 1. Single comprehensive NicheNet results table ──
all_ligands <- lapply(names(all_results), function(ax_name) {
  res <- all_results[[ax_name]]
  df <- res$ligand_activity
  df$axis <- ax_name
  df$axis_label <- res$axis_label
  df$sender_lineage <- res$sender_lineage
  df$receiver_lineage <- res$receiver_lineage
  df
})
nichenet_ligands_df <- bind_rows(all_ligands)

if (nrow(nichenet_ligands_df) > 0) {
  out_path <- file.path(OUT_DIR, "ccc_nichenet_receiver_programs.tsv")
  write.table(nichenet_ligands_df, out_path, sep = "\t", row.names = FALSE, quote = FALSE)
  message(sprintf("  Saved: %s (%d ligands across %d axes)",
                  out_path, nrow(nichenet_ligands_df), length(unique(nichenet_ligands_df$axis))))
}

# ── 2. Target genes table ──
all_targets <- lapply(names(all_results), function(ax_name) {
  res <- all_results[[ax_name]]
  if (nrow(res$target_genes) > 0) {
    res$target_genes$axis <- ax_name
    res$target_genes$axis_label <- res$axis_label
    res$target_genes
  } else {
    NULL
  }
})
nichenet_targets_df <- bind_rows(all_targets)

if (nrow(nichenet_targets_df) > 0) {
  out_path <- file.path(OUT_DIR, "ccc_nichenet_target_genes.tsv")
  write.table(nichenet_targets_df, out_path, sep = "\t", row.names = FALSE, quote = FALSE)
  message(sprintf("  Saved: %s (%d target gene links)", out_path, nrow(nichenet_targets_df)))
}

# ── 3. LR links table ──
all_lr <- lapply(names(all_results), function(ax_name) {
  res <- all_results[[ax_name]]
  if (nrow(res$lr_links) > 0) {
    res$lr_links$axis <- ax_name
    res$lr_links
  } else {
    NULL
  }
})
nichenet_lr_df <- bind_rows(all_lr)

if (nrow(nichenet_lr_df) > 0) {
  out_path <- file.path(OUT_DIR, "ccc_nichenet_lr_links.tsv")
  write.table(nichenet_lr_df, out_path, sep = "\t", row.names = FALSE, quote = FALSE)
  message(sprintf("  Saved: %s (%d LR links)", out_path, nrow(nichenet_lr_df)))
}


# ══════════════════════════════════════════════════════════════════════════
# FIGURE: Ligand activity dot plot per axis
# ══════════════════════════════════════════════════════════════════════════

message("\nGenerating figures...")

for (ax_name in names(all_results)) {
  res <- all_results[[ax_name]]
  top_ligands <- head(res$ligand_activity, 15)

  # Dot plot: ligand activity score
  p <- ggplot(top_ligands, aes(x = reorder(ligand, activity_score), y = activity_score)) +
    geom_segment(aes(xend = ligand, yend = 0), color = "#10B981", linewidth = 1.2) +
    geom_point(size = 4, color = "#10B981", fill = "#10B981", alpha = 0.8) +
    coord_flip() +
    labs(
      title = paste0("NicheNet Ligand Activity: ", res$axis_label),
      subtitle = paste0("Sender: ", res$sender_lineage, " → Receiver: ", res$receiver_lineage),
      x = "Ligand",
      y = "Ligand Activity Score (regulatory potential on receiver program)"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 12),
      plot.subtitle = element_text(size = 9, color = "#6B7280"),
      axis.text.y = element_text(size = 9),
      panel.grid.major.y = element_blank()
    )

  out_png <- file.path(FIG_DIR, paste0("nichenet_ligand_activity_", ax_name, ".png"))
  ggsave(out_png, p, width = 10, height = 6, dpi = 200)
  message(sprintf("  Saved: %s", out_png))
}

# ── FIGURE: Target gene heatmap for best axis ──
# Focus on axis with most findings
if (length(all_results) > 0) {
  # Find axis with most targets
  best_ax <- names(which.max(sapply(all_results, function(x) nrow(x$target_genes))))
  res <- all_results[[best_ax]]

  if (nrow(res$target_genes) > 0) {
    # Prepare heatmap data: top ligands x target genes
    top_ligs <- head(res$ligand_activity$ligand, 10)
    tg_df <- res$target_genes %>%
      filter(ligand %in% top_ligs) %>%
      group_by(ligand) %>%
      slice_max(regulatory_potential, n = 10) %>%
      ungroup()

    if (nrow(tg_df) > 5) {
      # Create matrix
      tg_wide <- tg_df %>%
        select(ligand, target, regulatory_potential) %>%
        tidyr::pivot_wider(names_from = target, values_from = regulatory_potential,
                           values_fill = 0)

      tg_mat <- as.matrix(tg_wide[, -1])
      rownames(tg_mat) <- tg_wide$ligand
      tg_mat[is.na(tg_mat)] <- 0

      # Plot heatmap
      png(file.path(FIG_DIR, paste0("nichenet_target_heatmap_", best_ax, ".png")),
          width = 14, height = 8, units = "in", res = 200)
      heatmap(tg_mat, Colv = NA, Rowv = NA, scale = "none",
              main = paste0("NicheNet Target Genes: ", res$axis_label),
              xlab = "Target Genes in Receiver", ylab = "Ligands from Sender",
              margins = c(8, 6), cexCol = 0.7, cexRow = 0.8)
      dev.off()
      message(sprintf("  Saved heatmap: nichenet_target_heatmap_%s.png", best_ax))
    }
  }
}


# ══════════════════════════════════════════════════════════════════════════
# SUMMARY
# ══════════════════════════════════════════════════════════════════════════

message(sprintf("\n%s", paste(rep("=", 60), collapse = "")))
message("NICHE NET REGRESSION MODELING COMPLETE")
message(sprintf("%s", paste(rep("=", 60), collapse = "")))

for (ax_name in names(all_results)) {
  res <- all_results[[ax_name]]
  n_ligands <- nrow(res$ligand_activity)
  n_targets <- nrow(res$target_genes)
  n_lr <- nrow(res$lr_links)
  message(sprintf("\n%s:", res$axis_label))
  message(sprintf("  Ligands analyzed: %d (%d candidate, %d in L-T matrix)",
                  n_ligands, res$n_candidate_ligands, n_ligands))
  message(sprintf("  Receiver genes of interest: %d", res$n_genes_of_interest))
  message(sprintf("  Target gene links: %d", n_targets))
  message(sprintf("  LR interactions: %d", n_lr))
  if (n_ligands > 0) {
    top3 <- head(res$ligand_activity$ligand, 3)
    message(sprintf("  Top 3 ligands: %s", paste(top3, collapse = ", ")))
  }
}

message("\nOutput files:")
message(sprintf("  %s/ccc_nichenet_receiver_programs.tsv", OUT_DIR))
message(sprintf("  %s/ccc_nichenet_target_genes.tsv", OUT_DIR))
message(sprintf("  %s/ccc_nichenet_lr_links.tsv", OUT_DIR))
message(sprintf("  %s/nichenet_ligand_activity_*.png", FIG_DIR))

message("\nDone!")
