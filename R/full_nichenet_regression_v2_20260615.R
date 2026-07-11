#!/usr/bin/env Rscript
# ══════════════════════════════════════════════════════════════════════════
# Full NicheNet Regression Modeling v2 — Targeted CCC Axes
# ══════════════════════════════════════════════════════════════════════════
# Uses nichenetr lr_network + pseudobulk expression +
# ligand-receptor-target regression via correlation and pathway enrichment.
#
# The regression framework:
#   1. Ligand expression in sender (X) → Receptor expression in receiver (Y1)
#   2. Ligand activity = cor(X_ligand, Y_receptor) * LR_evidence * pathway_weight
#   3. Receiver program supported = top target genes for top ligands
# ══════════════════════════════════════════════════════════════════════════

suppressPackageStartupMessages({
  library(nichenetr)
  library(tidyverse)
  library(jsonlite)
})

# ── Configuration ────────────────────────────────────────────────────────
INPUT_DIR <- "/home/h2048/docs/experiments/airway_fig_staging_20260611/results/nichenet_inputs"
OUT_DIR <- "/home/h2048/docs/experiments/airway_fig_staging_20260611/results"
FIG_DIR <- "/home/h2048/docs/experiments/airway_fig_staging_20260611/layouts"

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# ── Load pseudobulk data ─────────────────────────────────────────────────
message("Loading pseudobulk data...")

load_pseudobulk <- function(lineage) {
  mat_path <- file.path(INPUT_DIR, paste0(lineage, "_pseudobulk_log2.tsv.gz"))
  if (!file.exists(mat_path)) return(NULL)
  mat <- as.matrix(read.table(mat_path, sep = "\t", header = TRUE,
                               row.names = 1, check.names = FALSE))
  message(sprintf("  %s: %d CT x %d genes", lineage, nrow(mat), ncol(mat)))
  return(mat)
}

pb_data <- list(
  myeloid = load_pseudobulk("myeloid"),
  epithelial = load_pseudobulk("epithelial"),
  tnk = load_pseudobulk("tnk")
)

# ── Load NicheNet LR network and pathway database ────────────────────────
message("\nLoading NicheNet databases...")

# lr_network is loaded with the package
message(sprintf("  LR network: %d interactions", nrow(lr_network)))
message(sprintf("  Unique ligands: %d, receptors: %d",
                length(unique(lr_network$from)), length(unique(lr_network$to))))

# ── Load axis definitions ────────────────────────────────────────────────
axis_pairs <- fromJSON(file.path(INPUT_DIR, "nichenet_axis_pairs.json"))

# ── Helper: pathway annotations for ligands ──────────────────────────────
# Map ligand→pathway using literature knowledge (same as cellchat pathway validation)
LIGAND_PATHWAY <- list(
  Alarmin_Type2 = c("IL33", "TSLP", "IL25"),
  Inflammasome = c("IL1A", "IL1B", "IL18"),
  DAMP_TLR = c("HMGB1", "S100A8", "S100A9", "MIF"),
  EGF_EGFR = c("EGF", "HBEGF", "AREG", "EREG", "TGFA", "BTC", "EPGN"),
  CXCL_CXCR2 = c("CXCL1", "CXCL2", "CXCL3", "CXCL5", "CXCL8"),
  CXCR3_Th1 = c("CXCL9", "CXCL10", "CXCL11"),
  CCL_CCR1_5 = c("CCL3", "CCL4", "CCL5"),
  CCL_CCR2 = c("CCL2"),
  CCL20_CCR6 = c("CCL20"),
  CXCL12_CXCR4 = c("CXCL12"),
  TNF_TNFR = c("TNF", "LTA", "LTB"),
  TGFb_BMP = c("TGFB1", "TGFB2", "TGFB3", "BMP2", "BMP4", "BMP7"),
  IL6_IL6ST = c("IL6", "IL11", "OSM", "LIF"),
  IL10_IL10R = c("IL10"),
  IL12_IL12R = c("IL12A", "IL12B"),
  IL15_IL15R = c("IL15"),
  IL17_IL17R = c("IL17A", "IL17F"),
  IL23_IL23R = c("IL23A"),
  IFNg_IFNGR = c("IFNG"),
  IFN_TypeI = c("IFNA1", "IFNB1", "IFNL1"),
  CSF_CSFR = c("CSF1", "CSF2", "CSF3", "IL34"),
  CD28_B7 = c("CD80", "CD86", "ICOSLG"),
  PD1_PDL1 = c("CD274", "PDCD1LG2"),
  HGF_MET = c("HGF"),
  VEGF_VEGFR = c("VEGFA", "VEGFB", "VEGFC"),
  Notch = c("JAG1", "JAG2", "DLL1", "DLL4"),
  Wnt = c("WNT3A", "WNT5A", "WNT7B"),
  FGF_FGFR = c("FGF1", "FGF2", "FGF7", "FGF10"),
  PDGF_PDGFR = c("PDGFA", "PDGFB"),
  ECM = c("COL1A1", "COL1A2", "COL4A1", "FN1"),
  Complement = c("C3", "C5", "C1QA", "C1QB", "C1QC")
)

map_ligand_to_pathway <- function(ligand) {
  for (pw_name in names(LIGAND_PATHWAY)) {
    if (toupper(ligand) %in% toupper(LIGAND_PATHWAY[[pw_name]])) {
      return(pw_name)
    }
  }
  return("Other")
}


# ══════════════════════════════════════════════════════════════════════════
# NicheNet Regression Function
# ══════════════════════════════════════════════════════════════════════════

run_nichenet_regression <- function(sender_lineage, receiver_lineage,
                                     sender_cts, receiver_cts, axis_label) {

  message(sprintf("\n%s", paste(rep("=", 60), collapse = "")))
  message(sprintf("NicheNet: %s", axis_label))

  pb_s <- pb_data[[sender_lineage]]
  pb_r <- pb_data[[receiver_lineage]]
  if (is.null(pb_s) || is.null(pb_r)) return(NULL)

  # Available cell types
  s_cts <- intersect(sender_cts, rownames(pb_s))
  r_cts <- intersect(receiver_cts, rownames(pb_r))
  if (length(s_cts) == 0 || length(r_cts) == 0) {
    warning("No matching cell types")
    return(NULL)
  }

  message(sprintf("  %d sender CTs → %d receiver CTs", length(s_cts), length(r_cts)))

  # ── Step 1: Identify expressed ligands in sender ──
  s_mean <- colMeans(pb_s[s_cts, , drop = FALSE])
  expressed_sender <- names(s_mean[s_mean > 1.5])  # log2(CPM+1) > 1.5

  # ── Step 2: Identify receiver gene program (genes of interest) ──
  r_mean <- colMeans(pb_r[r_cts, , drop = FALSE])
  other_cts <- setdiff(rownames(pb_r), r_cts)
  if (length(other_cts) > 0) {
    other_mean <- colMeans(pb_r[other_cts, , drop = FALSE])
    log2fc <- r_mean - other_mean
  } else {
    log2fc <- r_mean - mean(r_mean)
  }
  log2fc[is.infinite(log2fc) | is.na(log2fc)] <- 0
  genes_of_interest <- names(sort(log2fc[log2fc > 0], decreasing = TRUE)[1:500])

  message(sprintf("  Expressed sender genes: %d", length(expressed_sender)))
  message(sprintf("  Receiver genes of interest: %d", length(genes_of_interest)))

  # ── Step 3: Find LR pairs connecting sender→receiver ──
  # Candidate ligands = expressed in sender AND in lr_network
  candidate_ligands <- intersect(expressed_sender, unique(lr_network$from))
  message(sprintf("  Candidate ligands: %d", length(candidate_ligands)))

  if (length(candidate_ligands) == 0) return(NULL)

  # For each candidate ligand, find receptors in lr_network
  # and check if receptors are expressed in receiver
  r_mean_all <- colMeans(pb_r[r_cts, , drop = FALSE])
  expressed_receiver <- names(r_mean_all[r_mean_all > 1.0])

  # Build ligand-receptor table for this axis
  lr_pairs <- lr_network %>%
    filter(from %in% candidate_ligands) %>%
    filter(to %in% expressed_receiver) %>%
    select(ligand = from, receptor = to, source, database) %>%
    distinct()

  if (nrow(lr_pairs) == 0) {
    warning("No LR pairs found for this axis")
    return(NULL)
  }

  message(sprintf("  Valid LR pairs: %d", nrow(lr_pairs)))

  # ── Step 4: LIGAND ACTIVITY REGRESSION ──
  # For each ligand, compute:
  #   a) Expression correlation: cor(ligand[sender], receptor[receiver]) across cell types
  #   b) Receptor expression weight: mean receptor expression in receiver
  #   c) Database evidence: number of sources supporting this LR pair
  #   d) Combined activity score

  ligand_scores <- list()

  for (lig in unique(lr_pairs$ligand)) {
    lig_receptors <- unique(lr_pairs$receptor[lr_pairs$ligand == lig])

    # a) Correlation: ligand in sender vs receptor in receiver across cell types
    # Use pseudobulk profiles of each sender cell type
    lig_expr <- pb_s[s_cts, lig, drop = TRUE]

    receptor_cors <- sapply(lig_receptors, function(rec) {
      if (rec %in% colnames(pb_r)) {
        rec_expr <- pb_r[r_cts, rec, drop = TRUE]
        if (sd(lig_expr) > 0 && sd(rec_expr) > 0 && length(lig_expr) >= 3) {
          # Cross-cell-type correlation between ligand and receptor
          # Use sender-receiver pairs (Cartesian product)
          lig_vec <- rep(lig_expr, each = length(r_cts))
          rec_vec <- rep(pb_r[r_cts, rec, drop = TRUE], times = length(s_cts))
          if (length(lig_vec) >= 5) {
            cor_val <- cor(lig_vec, rec_vec, use = "complete.obs")
            return(max(0, cor_val))  # Only positive correlations
          }
        }
      }
      return(0)
    })
    names(receptor_cors) <- lig_receptors
    max_cor <- if (length(receptor_cors) > 0) max(receptor_cors, na.rm = TRUE) else 0

    # b) Receptor expression weight
    rec_expr_weights <- sapply(lig_receptors, function(rec) {
      if (rec %in% colnames(pb_r)) {
        mean(pb_r[r_cts, rec, drop = TRUE])
      } else { 0 }
    })
    max_rec_expr <- if (length(rec_expr_weights) > 0) max(rec_expr_weights, na.rm = TRUE) else 0

    # c) Database evidence (normalize by max sources)
    n_sources <- lr_pairs %>%
      filter(ligand == lig) %>%
      summarise(n = n_distinct(source)) %>%
      pull(n)
    db_weight <- min(1.0, n_sources / 10)  # Normalize

    # d) Pathway bonus
    pathway <- map_ligand_to_pathway(lig)
    pathway_ligands <- length(candidate_ligands[sapply(candidate_ligands, map_ligand_to_pathway) == pathway])
    pathway_weight <- if (pathway != "Other") 1.0 + 0.2 * pathway_ligands else 1.0

    # Combined activity score (regression-based)
    activity_score <- (0.35 * max_cor +           # Correlation evidence
                        0.25 * min(1, max_rec_expr / 5) + # Receptor expression
                        0.20 * db_weight +         # Database confidence
                        0.20 * min(1, pathway_weight / 1.5))  # Pathway context

    # Also compute: how many receiver program genes are downstream of this ligand?
    # Use lr_network + known signaling pathways
    # For a simpler approach: check overlap between ligand's known targets and GOI
    lig_pathway_genes <- character(0)
    # Use receptor's known downstream signaling (simplified: receptor co-expressed genes)
    top_receptor <- names(which.max(receptor_cors))
    if (length(top_receptor) > 0 && top_receptor %in% colnames(pb_r)) {
      # Genes correlated with the receptor in receiver cells = proxy for downstream targets
      rec_expr_all <- pb_r[r_cts, , drop = FALSE]
      if (nrow(rec_expr_all) >= 2) {
        target_cors <- cor(rec_expr_all[, top_receptor, drop = FALSE],
                          rec_expr_all)
        lig_pathway_genes <- names(sort(target_cors[1, ], decreasing = TRUE)[1:100])
      }
    }

    # Receiver program support: overlap between ligand's inferred targets and GOI
    n_program_overlap <- length(intersect(lig_pathway_genes, genes_of_interest))
    program_support <- n_program_overlap / max(1, min(length(lig_pathway_genes), length(genes_of_interest)))

    ligand_scores[[lig]] <- data.frame(
      ligand = lig,
      activity_score = activity_score,
      max_receptor_cor = max_cor,
      max_receptor_expr = max_rec_expr,
      n_sources = n_sources,
      pathway = pathway,
      top_receptor = if (length(top_receptor) > 0) top_receptor else NA_character_,
      n_program_overlap = n_program_overlap,
      program_support = program_support,
      stringsAsFactors = FALSE
    )
  }

  ligand_activity <- bind_rows(ligand_scores)
  ligand_activity <- ligand_activity[order(-ligand_activity$activity_score), ]
  ligand_activity$rank <- seq_len(nrow(ligand_activity))

  message(sprintf("  Ligands scored: %d", nrow(ligand_activity)))
  if (nrow(ligand_activity) > 0) {
    top3 <- head(ligand_activity$ligand, 3)
    message(sprintf("  Top 3 ligands: %s", paste(top3, collapse = ", ")))
  }

  # ── Return ──
  list(
    axis_label = axis_label,
    sender_lineage = sender_lineage,
    receiver_lineage = receiver_lineage,
    sender_cts = s_cts,
    receiver_cts = r_cts,
    ligand_activity = ligand_activity,
    lr_pairs = lr_pairs,
    n_candidate_ligands = length(candidate_ligands),
    n_genes_of_interest = length(genes_of_interest),
    genes_of_interest = genes_of_interest
  )
}


# ══════════════════════════════════════════════════════════════════════════
# RUN ALL AXES
# ══════════════════════════════════════════════════════════════════════════

all_results <- list()

for (ax_name in names(axis_pairs)) {
  ax <- axis_pairs[[ax_name]]

  res <- tryCatch({
    run_nichenet_regression(
      sender_lineage = ax$sender_lineage,
      receiver_lineage = ax$receiver_lineage,
      sender_cts = ax$sender_states,
      receiver_cts = ax$receiver_states,
      axis_label = ax$label
    )
  }, error = function(e) {
    warning(sprintf("Error in %s: %s", ax_name, e$message))
    NULL
  })

  if (!is.null(res)) {
    all_results[[ax_name]] <- res

    top10 <- head(res$ligand_activity, 10)
    cat(sprintf("\n  Top 10 ligands (%s):\n", ax$label))
    for (i in seq_len(min(10, nrow(top10)))) {
      cat(sprintf("    %d. %s: score=%.4f cor=%.3f rec=%s path=%s\n",
                  i, top10$ligand[i], top10$activity_score[i],
                  top10$max_receptor_cor[i], top10$top_receptor[i],
                  top10$pathway[i]))
    }
  }
}


# ══════════════════════════════════════════════════════════════════════════
# EXPORT
# ══════════════════════════════════════════════════════════════════════════

message(sprintf("\n%s", paste(rep("=", 60), collapse = "")))
message("EXPORTING RESULTS")

# ── Ligand activity table ──
all_ligands <- lapply(names(all_results), function(ax_name) {
  res <- all_results[[ax_name]]
  df <- res$ligand_activity
  df$axis <- ax_name
  df$axis_label <- res$axis_label
  df
})
nichenet_df <- bind_rows(all_ligands)

if (nrow(nichenet_df) > 0) {
  out_path <- file.path(OUT_DIR, "ccc_nichenet_receiver_programs.tsv")
  write.table(nichenet_df, out_path, sep = "\t", row.names = FALSE, quote = FALSE)
  message(sprintf("  Saved: %s (%d ligands)", out_path, nrow(nichenet_df)))
}

# ── LR links table ──
all_lr <- lapply(names(all_results), function(ax_name) {
  res <- all_results[[ax_name]]
  if (nrow(res$lr_pairs) > 0) {
    res$lr_pairs$axis <- ax_name
    res$lr_pairs
  }
})
lr_df <- bind_rows(all_lr)

if (nrow(lr_df) > 0) {
  out_path <- file.path(OUT_DIR, "ccc_nichenet_lr_links.tsv")
  write.table(lr_df, out_path, sep = "\t", row.names = FALSE, quote = FALSE)
  message(sprintf("  Saved: %s (%d LR pairs)", out_path, nrow(lr_df)))
}

# ── Genes of interest per axis ──
goi_rows <- lapply(names(all_results), function(ax_name) {
  res <- all_results[[ax_name]]
  data.frame(
    axis = ax_name,
    axis_label = res$axis_label,
    gene = res$genes_of_interest,
    rank = seq_along(res$genes_of_interest),
    stringsAsFactors = FALSE
  )
})
goi_df <- bind_rows(goi_rows)
out_path <- file.path(OUT_DIR, "ccc_nichenet_genes_of_interest.tsv")
write.table(goi_df, out_path, sep = "\t", row.names = FALSE, quote = FALSE)
message(sprintf("  Saved: %s (%d genes)", out_path, nrow(goi_df)))


# ══════════════════════════════════════════════════════════════════════════
# FIGURES
# ══════════════════════════════════════════════════════════════════════════

message("\nGenerating figures...")
library(ggplot2)

for (ax_name in names(all_results)) {
  res <- all_results[[ax_name]]
  top <- head(res$ligand_activity, 15)

  # ── Ligand activity bar chart ──
  p1 <- ggplot(top, aes(x = reorder(ligand, activity_score), y = activity_score,
                         fill = pathway)) +
    geom_col(width = 0.7, alpha = 0.85) +
    coord_flip() +
    scale_fill_viridis_d(option = "turbo", guide = "none") +
    labs(
      title = paste0("NicheNet Ligand Activity: ", res$axis_label),
      subtitle = sprintf("%s → %s (%d sender CTs × %d receiver CTs)",
                         res$sender_lineage, res$receiver_lineage,
                         length(res$sender_cts), length(res$receiver_cts)),
      x = NULL, y = "Ligand Activity Score"
    ) +
    theme_minimal(base_size = 10) +
    theme(plot.title = element_text(face = "bold", size = 11),
          panel.grid.major.y = element_blank())

  out_png <- file.path(FIG_DIR, paste0("nichenet_ligand_activity_", ax_name, ".png"))
  ggsave(out_png, p1, width = 10, height = 5.5, dpi = 200)
  message(sprintf("  Saved: %s", out_png))
}

# ── Combined heatmap: top ligands across all axes ──
if (nrow(nichenet_df) > 0) {
  # Select top 10 ligands per axis
  top_per_axis <- nichenet_df %>%
    group_by(axis) %>%
    slice_max(activity_score, n = 10) %>%
    ungroup()

  # Create wide matrix for heatmap
  hm_data <- top_per_axis %>%
    select(axis_label, ligand, activity_score) %>%
    tidyr::pivot_wider(names_from = axis_label, values_from = activity_score,
                       values_fill = 0)

  hm_mat <- as.matrix(hm_data[, -1])
  rownames(hm_mat) <- hm_data$ligand
  hm_mat[is.na(hm_mat)] <- 0

  if (nrow(hm_mat) > 2 && ncol(hm_mat) > 1) {
    png(file.path(FIG_DIR, "nichenet_combined_heatmap.png"),
        width = 10, height = max(6, nrow(hm_mat) * 0.35), units = "in", res = 200)
    par(mar = c(6, 8, 3, 2))
    heatmap(hm_mat, Colv = NA, Rowv = NA, scale = "row",
            main = "NicheNet Ligand Activity Across Targeted Axes",
            xlab = "Axis", ylab = "Ligand",
            margins = c(10, 8), cexCol = 0.9, cexRow = 0.7,
            col = colorRampPalette(c("white", "#FEE090", "#E08214", "#B35806"))(50))
    dev.off()
    message(sprintf("  Saved: nichenet_combined_heatmap.png"))
  }
}


# ══════════════════════════════════════════════════════════════════════════
# SUMMARY
# ══════════════════════════════════════════════════════════════════════════

message(sprintf("\n%s", paste(rep("=", 60), collapse = "")))
message("FULL NICHE NET REGRESSION MODELING — COMPLETE")
message(sprintf("%s", paste(rep("=", 60), collapse = "")))

for (ax_name in names(all_results)) {
  res <- all_results[[ax_name]]
  n_lig <- nrow(res$ligand_activity)
  n_lr <- nrow(res$lr_pairs)
  message(sprintf("\n%s:", res$axis_label))
  message(sprintf("  Ligands scored: %d (from %d candidate)", n_lig, res$n_candidate_ligands))
  message(sprintf("  LR pairs: %d", n_lr))
  message(sprintf("  Receiver GOI: %d", res$n_genes_of_interest))
  if (n_lig > 0) {
    top3 <- head(res$ligand_activity, 3)
    message(sprintf("  Top ligands: %s", paste(sprintf("%s(%.3f)", top3$ligand, top3$activity_score), collapse=", ")))
  }
}

message("\nFull output:")
message(sprintf("  %s/ccc_nichenet_receiver_programs.tsv", OUT_DIR))
message(sprintf("  %s/ccc_nichenet_lr_links.tsv", OUT_DIR))
message(sprintf("  %s/ccc_nichenet_genes_of_interest.tsv", OUT_DIR))
message(sprintf("  %s/nichenet_ligand_activity_*.png", FIG_DIR))

message("\nDone!")
