#!/usr/bin/env Rscript
# ==============================================================================
# Synthesis Bridge Helper (2026-04-28 v1)
# ==============================================================================

PA_CORE_HELPER_PATH_20260428_V1 <- "/home/h2048/script/R/program_architecture_core_20260428_v1.R"
if (!exists("pa_new_analysis_unit", mode = "function")) source(PA_CORE_HELPER_PATH_20260428_V1)

PA_TISSUE_COMPARISON_ADVANCED_HELPER_PATH_20260408 <- "/home/h2048/script/R/tissue_comparison_advanced_helper_20260408.R"
PA_INTERPRET_HELPER_PATH_20260408 <- "/home/h2048/script/R/interpret.R"

pa_resolve_orgdb <- function(species = "human") {
  species_key <- tolower(pa_scalar_chr(species, "species"))
  pkg <- switch(
    species_key,
    human = "org.Hs.eg.db",
    homo_sapiens = "org.Hs.eg.db",
    mouse = "org.Mm.eg.db",
    mus_musculus = "org.Mm.eg.db",
    stop(sprintf("Unsupported species for enrichment runner: %s", species), call. = FALSE)
  )
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("Required OrgDb package is not installed: %s", pkg), call. = FALSE)
  }
  list(
    package = pkg,
    object = get(pkg, envir = asNamespace(pkg)),
    msigdbr_species = if (identical(pkg, "org.Hs.eg.db")) "Homo sapiens" else "Mus musculus"
  )
}

pa_prepare_gene_stats <- function(gene_stats) {
  if (is.null(gene_stats)) return(NULL)
  if (is.numeric(gene_stats) && !is.null(names(gene_stats))) {
    out <- gene_stats
    out <- out[is.finite(out)]
    return(sort(out, decreasing = TRUE))
  }
  if (is.data.frame(gene_stats)) {
    gene_col <- c("gene", "symbol", "feature")[c("gene", "symbol", "feature") %in% colnames(gene_stats)][1]
    stat_col <- c("log2FC", "avg_log2FC", "avg_logFC", "stat")[c("log2FC", "avg_log2FC", "avg_logFC", "stat") %in% colnames(gene_stats)][1]
    if (is.na(gene_col) || is.na(stat_col)) return(NULL)
    vals <- suppressWarnings(as.numeric(gene_stats[[stat_col]]))
    names(vals) <- as.character(gene_stats[[gene_col]])
    vals <- vals[is.finite(vals) & nzchar(names(vals))]
    return(sort(vals, decreasing = TRUE))
  }
  NULL
}

pa_top_enrichment_terms_text <- function(enrichment_packet, n = 12L) {
  ora_tbl <- if (is.list(enrichment_packet)) enrichment_packet$ora_table else NULL
  if (is.null(ora_tbl) || !is.data.frame(ora_tbl) || nrow(ora_tbl) == 0L) return("No enrichment terms available.")
  desc_col <- c("Description", "term", "ID")[c("Description", "term", "ID") %in% colnames(ora_tbl)][1]
  db_col <- if ("db" %in% colnames(ora_tbl)) "db" else NA_character_
  padj_col <- c("p.adjust", "qvalue", "pvalue")[c("p.adjust", "qvalue", "pvalue") %in% colnames(ora_tbl)][1]
  rows <- head(ora_tbl, max(1L, as.integer(n)))
  vapply(seq_len(nrow(rows)), function(i) {
    bits <- c()
    if (!is.na(db_col)) bits <- c(bits, sprintf("[%s]", pa_safe_trim(rows[[db_col]][i])))
    bits <- c(bits, pa_safe_trim(rows[[desc_col]][i]))
    if (!is.na(padj_col)) bits <- c(bits, sprintf("padj=%s", signif(as.numeric(rows[[padj_col]][i]), 3)))
    paste(bits, collapse = " ")
  }, character(1)) |> paste(collapse = "\n")
}

pa_top_gene_fc_text <- function(gene_fc, n = 12L) {
  if (is.null(gene_fc)) return("No gene-level fold-change evidence provided.")
  stats <- pa_prepare_gene_stats(gene_fc)
  if (is.null(stats) || length(stats) == 0L) return("No gene-level fold-change evidence provided.")
  top_stats <- head(stats, max(1L, as.integer(n)))
  paste(sprintf("%s(%.2f)", names(top_stats), as.numeric(top_stats)), collapse = ", ")
}

pa_strip_json_fence <- function(text) {
  text <- paste(as.character(text), collapse = "\n")
  text <- trimws(text)
  text <- gsub("^```[A-Za-z0-9_+-]*\\s*", "", text, perl = TRUE)
  text <- gsub("\\s*```$", "", text, perl = TRUE)
  trimws(text)
}

pa_parse_interpret_json <- function(text) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) return(NULL)
  clean <- pa_strip_json_fence(text)
  tryCatch(jsonlite::fromJSON(clean, simplifyVector = TRUE), error = function(e) NULL)
}

pa_interpret_payload_to_table <- function(payload, raw_text, status) {
  if (is.null(payload) || !is.list(payload)) {
    return(data.frame(
      overview = if (identical(status, "raw_text")) pa_safe_trim(raw_text) else NA_character_,
      key_mechanisms = NA_character_,
      hypothesis = NA_character_,
      narrative = if (identical(status, "raw_text")) pa_safe_trim(raw_text) else NA_character_,
      key_drivers = NA_character_,
      evidence = NA_character_,
      limitations = NA_character_,
      status = status,
      stringsAsFactors = FALSE,
      check.names = FALSE
    ))
  }

  if (is.list(payload) && !is.null(names(payload)) && !is.null(payload[[1]]) && is.list(payload[[1]]) && is.null(payload$overview)) {
    rows <- lapply(names(payload), function(cluster_name) {
      row <- pa_interpret_payload_to_table(payload[[cluster_name]], raw_text = raw_text, status = status)
      row$cluster <- cluster_name
      row
    })
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    return(out)
  }

  key_drivers <- payload$key_drivers
  if (is.list(key_drivers)) key_drivers <- unlist(key_drivers, use.names = FALSE)
  if (length(key_drivers) == 0L) {
    key_drivers <- payload$regulatory_drivers
    if (is.list(key_drivers)) key_drivers <- unlist(key_drivers, use.names = FALSE)
  }
  evidence_val <- pa_null_coalesce(pa_safe_trim(payload$evidence), pa_safe_trim(payload$network_evidence), NA_character_)
  data.frame(
    overview = pa_null_coalesce(pa_safe_trim(payload$overview), NA_character_),
    key_mechanisms = pa_null_coalesce(pa_safe_trim(payload$key_mechanisms), NA_character_),
    hypothesis = pa_null_coalesce(pa_safe_trim(payload$hypothesis), NA_character_),
    narrative = pa_null_coalesce(pa_safe_trim(payload$narrative), NA_character_),
    key_drivers = if (length(key_drivers) == 0L) NA_character_ else paste(as.character(key_drivers), collapse = ", "),
    evidence = evidence_val,
    limitations = pa_null_coalesce(pa_safe_trim(payload$limitations), NA_character_),
    status = status,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

pa_build_interpret_agent_prompt <- function(enrichment_packet,
                                            context_str = "",
                                            gene_fc = NULL) {
  paste(
    "You are a computational biologist summarizing pathway enrichment results from a single-cell analysis.",
    "Return strict JSON with keys: overview, key_mechanisms, hypothesis, narrative, key_drivers, evidence, limitations.",
    "Write concise Simplified Chinese.",
    "Do not invent pathways or genes that are not present in the evidence.",
    "",
    sprintf("Context: %s", pa_null_coalesce(context_str, "")),
    "",
    "Top enrichment terms:",
    pa_top_enrichment_terms_text(enrichment_packet),
    "",
    "Top genes / fold changes:",
    pa_top_gene_fc_text(gene_fc),
    sep = "\n"
  )
}

pa_source_deepseek_helper <- function(helper_path = PA_TISSUE_COMPARISON_ADVANCED_HELPER_PATH_20260408) {
  helper_path <- pa_scalar_chr(helper_path, "helper_path")
  if (!file.exists(helper_path)) stop(sprintf("DeepSeek helper file does not exist: %s", helper_path), call. = FALSE)
  source(helper_path, local = .GlobalEnv)
  if (exists("tc_load_env_file", mode = "function", inherits = TRUE)) {
    tc_load_env_file("/home/h2048/.env")
  }
  invisible(helper_path)
}

pa_source_interpret_helper <- function(helper_path = PA_INTERPRET_HELPER_PATH_20260408) {
  helper_path <- pa_scalar_chr(helper_path, "helper_path")
  if (!file.exists(helper_path)) stop(sprintf("Interpret helper file does not exist: %s", helper_path), call. = FALSE)
  source(helper_path, local = .GlobalEnv)
  invisible(helper_path)
}

pa_split_marker_tokens <- function(x) {
  x <- pa_safe_trim(x)
  x <- x[nzchar(x)]
  if (length(x) == 0L) return(character())
  toks <- unlist(strsplit(x, "[,;|]", perl = TRUE), use.names = FALSE)
  toks <- pa_safe_trim(toks)
  unique(toks[nzchar(toks)])
}

pa_lineage_celltype_pattern <- function(lineage_context) {
  lineage_key <- tolower(pa_safe_trim(pa_null_coalesce(lineage_context, ""))[1])
  if (!nzchar(lineage_key)) return(NULL)
  if (grepl("\bb\b|plasma|plasmablast|germinal|memory_b|naive_b", lineage_key, perl = TRUE)) {
    return("B cell|Plasma cell|Plasmablast|Germinal center|Memory B|Naive B|Follicular")
  }
  if (grepl("epithel|basal|goblet|club|secretory|ciliated|ionocyte|tuft|airway|alveol|respir", lineage_key, perl = TRUE)) {
    return("Epithelial|Basal|Goblet|Club|Secretory|Ciliated|Ionocyte|Tuft|Alveolar|Airway|Respiratory")
  }
  if (grepl("myeloid|mono|macro|dc|dendritic|neutro|mast", lineage_key, perl = TRUE)) {
    return("Myeloid|Monocyte|Macrophage|Dendritic|Neutrophil|Mast")
  }
  if (grepl("tnk|\bt\b|nk|cd4|cd8|treg|nkt", lineage_key, perl = TRUE)) {
    return("T cell|NK|NKT|CD4|CD8|Treg")
  }
  if (grepl("stromal|fibro|endo|pericyte|mesench|smooth", lineage_key, perl = TRUE)) {
    return("Fibroblast|Stromal|Endothelial|Pericyte|Mesenchymal|Smooth muscle")
  }
  NULL
}

pa_build_lineage_custom_term2gene <- function(lineage_context) {
  lineage_key <- tolower(pa_safe_trim(pa_null_coalesce(lineage_context, ""))[1])
  marker_sets <- NULL
  if (grepl("\bb\b|plasma|plasmablast|germinal|memory_b|naive_b", lineage_key, perl = TRUE)) {
    marker_sets <- list(
      lineage_b_core = c("MS4A1", "CD79A", "CD79B", "CD74", "HLA-DRA", "BANK1", "CD37"),
      lineage_plasma = c("JCHAIN", "MZB1", "XBP1", "SDC1", "TNFRSF17", "PRDM1")
    )
  } else if (grepl("epithel|basal|goblet|club|secretory|ciliated|ionocyte|tuft|airway|alveol|respir", lineage_key, perl = TRUE)) {
    marker_sets <- list(
      lineage_epithelial_secretory = c("SCGB1A1", "SCGB3A1", "SCGB3A2", "MUC1", "MUC20", "PIGR", "SLPI"),
      lineage_epithelial_ciliated = c("FOXJ1", "TPPP3", "PIFO", "CAPS", "CFAP44", "DNAH5")
    )
  } else if (grepl("myeloid|mono|macro|dc|dendritic|neutro|mast", lineage_key, perl = TRUE)) {
    marker_sets <- list(
      lineage_myeloid_core = c("LST1", "TYROBP", "FCER1G", "CTSS", "SAT1", "LGALS3"),
      lineage_monocyte_macrophage = c("S100A8", "S100A9", "LYZ", "FCN1", "CTSB", "CSTA")
    )
  } else if (grepl("tnk|\bt\b|nk|cd4|cd8|treg|nkt", lineage_key, perl = TRUE)) {
    marker_sets <- list(
      lineage_t_cell_core = c("CD3D", "CD3E", "TRBC1", "IL7R", "LTB", "MALAT1"),
      lineage_nk_core = c("NKG7", "GNLY", "PRF1", "KLRD1", "CTSW", "GZMB")
    )
  } else if (grepl("stromal|fibro|endo|pericyte|mesench|smooth", lineage_key, perl = TRUE)) {
    marker_sets <- list(
      lineage_fibroblast_core = c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "COL6A1"),
      lineage_endothelial_core = c("PECAM1", "VWF", "KDR", "EMCN", "RAMP2", "ESAM")
    )
  }
  if (is.null(marker_sets) || length(marker_sets) == 0L) return(NULL)
  do.call(rbind, lapply(names(marker_sets), function(term_name) {
    data.frame(term = term_name, gene = marker_sets[[term_name]], stringsAsFactors = FALSE, check.names = FALSE)
  }))
}

pa_build_msig_term2gene <- function(source_name,
                                    msigdbr_species) {
  if (!requireNamespace("msigdbr", quietly = TRUE)) return(NULL)
  source_name <- pa_scalar_chr(source_name, "source_name")
  msig_df <- switch(
    source_name,
    Hallmark = msigdbr::msigdbr(species = msigdbr_species, category = "H"),
    KEGG = msigdbr::msigdbr(species = msigdbr_species, category = "C2"),
    NULL
  )
  if (is.null(msig_df) || !is.data.frame(msig_df) || nrow(msig_df) == 0L) return(NULL)
  if (identical(source_name, "KEGG") && "gs_subcat" %in% colnames(msig_df)) {
    keep_idx <- grepl("KEGG", msig_df$gs_subcat, ignore.case = TRUE)
    msig_df <- msig_df[keep_idx, , drop = FALSE]
  }
  if (nrow(msig_df) == 0L) return(NULL)
  term2gene <- unique(msig_df[, c("gs_name", "gene_symbol")])
  colnames(term2gene) <- c("term", "gene")
  term2name <- unique(msig_df[, c("gs_name", "gs_name")])
  colnames(term2name) <- c("term", "name")
  list(term2gene = term2gene, term2name = term2name)
}

pa_build_cellmarker_term2gene <- function(lineage_context,
                                          path = "/home/h2048/data/source/reference/CellMarker/Cell_marker_Human.csv") {
  if (!file.exists(path)) return(NULL)
  df <- tryCatch(utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE), error = function(e) NULL)
  if (is.null(df) || nrow(df) == 0L) return(NULL)
  species_col <- c("speciesType", "species", "Species", "organismType")[c("speciesType", "species", "Species", "organismType") %in% colnames(df)][1]
  cell_col <- c("cell_name", "cellName", "cell type", "cell_type")[c("cell_name", "cellName", "cell type", "cell_type") %in% colnames(df)][1]
  gene_col <- c("geneSymbol", "gene_symbol", "Symbol", "marker", "markers")[c("geneSymbol", "gene_symbol", "Symbol", "marker", "markers") %in% colnames(df)][1]
  if (!is.na(species_col)) {
    df <- df[grepl("human", df[[species_col]], ignore.case = TRUE), , drop = FALSE]
  }
  if (is.na(cell_col) || is.na(gene_col) || nrow(df) == 0L) return(NULL)
  pattern <- pa_lineage_celltype_pattern(lineage_context)
  if (!is.null(pattern)) {
    df <- df[grepl(pattern, df[[cell_col]], ignore.case = TRUE), , drop = FALSE]
  }
  if (nrow(df) == 0L) return(NULL)
  rows <- lapply(seq_len(nrow(df)), function(i) {
    genes <- pa_split_marker_tokens(df[[gene_col]][i])
    if (length(genes) == 0L) return(NULL)
    data.frame(term = sprintf("CellMarker__%s", pa_safe_trim(df[[cell_col]][i])), gene = genes, stringsAsFactors = FALSE, check.names = FALSE)
  })
  rows <- Filter(Negate(is.null), rows)
  if (length(rows) == 0L) return(NULL)
  unique(do.call(rbind, rows))
}

pa_build_panglaodb_term2gene <- function(lineage_context,
                                         path = "/home/h2048/data/source/reference/CellMarker/PanglaoDB_markers_27_Mar_2020.tsv.csv") {
  if (!file.exists(path)) return(NULL)
  df <- tryCatch(utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE), error = function(e) NULL)
  if (is.null(df) || nrow(df) == 0L) return(NULL)
  species_col <- c("species", "speciesType", "organism")[c("species", "speciesType", "organism") %in% colnames(df)][1]
  cell_col <- c("cell_type", "cell type", "celltype")[c("cell_type", "cell type", "celltype") %in% colnames(df)][1]
  gene_col <- c("official.gene.symbol", "official gene symbol", "gene", "gene_symbol", "symbol")[c("official.gene.symbol", "official gene symbol", "gene", "gene_symbol", "symbol") %in% colnames(df)][1]
  if (!is.na(species_col)) {
    df <- df[grepl("human|hs", df[[species_col]], ignore.case = TRUE), , drop = FALSE]
  }
  if (is.na(cell_col) || is.na(gene_col) || nrow(df) == 0L) return(NULL)
  pattern <- pa_lineage_celltype_pattern(lineage_context)
  if (!is.null(pattern)) {
    df <- df[grepl(pattern, df[[cell_col]], ignore.case = TRUE), , drop = FALSE]
  }
  if (nrow(df) == 0L) return(NULL)
  rows <- lapply(seq_len(nrow(df)), function(i) {
    genes <- pa_split_marker_tokens(df[[gene_col]][i])
    if (length(genes) == 0L) return(NULL)
    data.frame(term = sprintf("PanglaoDB__%s", pa_safe_trim(df[[cell_col]][i])), gene = genes, stringsAsFactors = FALSE, check.names = FALSE)
  })
  rows <- Filter(Negate(is.null), rows)
  if (length(rows) == 0L) return(NULL)
  unique(do.call(rbind, rows))
}

pa_run_term2gene_enrichment <- function(genes,
                                        stats_vec,
                                        term2gene,
                                        source_name,
                                        universe = NULL,
                                        term2name = NULL,
                                        max_terms = 50L) {
  if (is.null(term2gene) || !is.data.frame(term2gene) || nrow(term2gene) == 0L) {
    return(list(ora_object = NULL, ora_table = NULL, gsea_object = NULL, gsea_table = NULL))
  }
  colnames(term2gene)[1:2] <- c("term", "gene")
  if (!is.null(term2name) && is.data.frame(term2name) && nrow(term2name) > 0L) colnames(term2name)[1:2] <- c("term", "name")

  ora_object <- tryCatch(
    clusterProfiler::enricher(gene = genes, universe = universe, TERM2GENE = term2gene, TERM2NAME = term2name),
    error = function(e) NULL
  )
  ora_table <- if (!is.null(ora_object)) as.data.frame(ora_object) else NULL
  if (is.data.frame(ora_table) && nrow(ora_table) > 0L) {
    ora_table$db <- source_name
    ora_table <- head(ora_table, max(1L, as.integer(max_terms)))
  }

  gsea_object <- NULL
  gsea_table <- NULL
  if (!is.null(stats_vec) && length(stats_vec) >= 10L) {
    gsea_object <- tryCatch(
      clusterProfiler::GSEA(geneList = stats_vec, TERM2GENE = term2gene, TERM2NAME = term2name, verbose = FALSE),
      error = function(e) NULL
    )
    gsea_table <- if (!is.null(gsea_object)) as.data.frame(gsea_object) else NULL
    if (is.data.frame(gsea_table) && nrow(gsea_table) > 0L) {
      gsea_table$db <- source_name
      gsea_table <- head(gsea_table, max(1L, as.integer(max_terms)))
    }
  }

  list(
    ora_object = ora_object,
    ora_table = ora_table,
    gsea_object = gsea_object,
    gsea_table = gsea_table
  )
}

pa_build_enrichment_packet <- function(
  ora_table = NULL,
  gsea_table = NULL,
  ora_objects = NULL,
  gsea_objects = NULL,
  interpret_input = NULL,
  source_dbs = NULL,
  source_paths = NULL,
  summary_note = NULL,
  raw_object_rds = NA_character_
) {
  list(
    packet_type = "enrichment",
    ora_table = ora_table,
    gsea_table = gsea_table,
    ora_objects = ora_objects,
    gsea_objects = gsea_objects,
    interpret_input = interpret_input,
    source_dbs = pa_null_coalesce(pa_unique_chr(source_dbs), character()),
    source_paths = pa_null_coalesce(pa_unique_chr(source_paths), character()),
    summary_note = pa_null_coalesce(summary_note, NA_character_),
    raw_object_rds = pa_null_coalesce(raw_object_rds, NA_character_),
    support_status = if (!is.null(ora_table) || !is.null(gsea_table)) "available" else "empty",
    helper_version = PA_HELPER_VERSION_20260428_V1
  )
}

pa_build_interpret_agent_packet <- function(
  structured_table = NULL,
  raw_payload = NULL,
  model = NA_character_,
  source_paths = NULL,
  status = NULL
) {
  list(
    packet_type = "interpret_agent",
    structured_table = structured_table,
    raw_payload = raw_payload,
    model = pa_null_coalesce(model, NA_character_),
    source_paths = pa_null_coalesce(pa_unique_chr(source_paths), character()),
    support_status = pa_null_coalesce(status, if (is.data.frame(structured_table) && nrow(structured_table) > 0L) "available" else "empty"),
    helper_version = PA_HELPER_VERSION_20260428_V1
  )
}

pa_build_report_packet <- function(
  report_md_path = NA_character_,
  figure_paths = NULL,
  table_paths = NULL,
  sections = NULL,
  report_title = NA_character_
) {
  report_exists <- !is.na(report_md_path) && nzchar(report_md_path) && file.exists(report_md_path)
  list(
    packet_type = "report",
    report_md_path = pa_null_coalesce(report_md_path, NA_character_),
    figure_paths = pa_null_coalesce(pa_unique_chr(figure_paths), character()),
    table_paths = pa_null_coalesce(pa_unique_chr(table_paths), character()),
    sections = pa_null_coalesce(pa_unique_chr(sections), character()),
    report_title = pa_null_coalesce(report_title, NA_character_),
    support_status = if (report_exists) "available" else "missing",
    helper_version = PA_HELPER_VERSION_20260428_V1
  )
}

pa_build_synthesis_packet <- function(
  enrichment_packet = NULL,
  interpret_agent_packet = NULL,
  report_packet = NULL
) {
  support_status <- if (!is.null(enrichment_packet) || !is.null(interpret_agent_packet) || !is.null(report_packet)) "available" else "empty"
  list(
    enrichment_packet = enrichment_packet,
    interpret_agent_packet = interpret_agent_packet,
    report_packet = report_packet,
    support_status = support_status,
    helper_version = PA_HELPER_VERSION_20260428_V1
  )
}

pa_synthesis_packet_summary_lines <- function(synthesis_packet) {
  if (is.null(synthesis_packet) || !is.list(synthesis_packet)) return("- 未提供 synthesis packet。")
  enrich_status <- if (is.list(synthesis_packet$enrichment_packet)) synthesis_packet$enrichment_packet$support_status else "无"
  interpret_status <- if (is.list(synthesis_packet$interpret_agent_packet)) synthesis_packet$interpret_agent_packet$support_status else "无"
  report_status <- if (is.list(synthesis_packet$report_packet)) synthesis_packet$report_packet$support_status else "无"
  c(
    sprintf("- enrichment：%s", pa_null_coalesce(enrich_status, "无")),
    sprintf("- interpret_agent：%s", pa_null_coalesce(interpret_status, "无")),
    sprintf("- REPORT：%s", pa_null_coalesce(report_status, "无")),
    sprintf("- synthesis status：%s", pa_null_coalesce(synthesis_packet$support_status, "无"))
  )
}

pa_run_enrichment_runner <- function(gene_vector,
                                     output_dir,
                                     species = "human",
                                     sources = c("GO_BP", "GO_MF", "GO_CC", "KEGG", "Hallmark", "CellMarker", "PanglaoDB", "LineageCustom"),
                                     universe = NULL,
                                     gene_stats = NULL,
                                     max_terms = 50L,
                                     lineage_context = NULL) {
  if (!requireNamespace("clusterProfiler", quietly = TRUE)) stop("Package 'clusterProfiler' is required for enrichment runner.", call. = FALSE)
  if (!requireNamespace("msigdbr", quietly = TRUE)) stop("Package 'msigdbr' is required for enrichment runner.", call. = FALSE)

  output_dir <- pa_prepare_output_dir(output_dir)
  genes <- unique(pa_safe_trim(gene_vector))
  genes <- genes[nzchar(genes)]
  if (length(genes) == 0L) stop("gene_vector must contain at least one gene symbol", call. = FALSE)

  org_info <- pa_resolve_orgdb(species)
  sources <- unique(pa_safe_trim(sources))
  stats_vec <- pa_prepare_gene_stats(gene_stats)
  ora_rows <- list()
  gsea_rows <- list()
  ora_objects <- list()
  gsea_objects <- list()
  idx <- 1L

  for (src in sources) {
    if (src %in% c("GO_BP", "GO_MF", "GO_CC")) {
      ont <- sub("GO_", "", src)
      res <- tryCatch(
        clusterProfiler::enrichGO(
          gene = genes,
          OrgDb = org_info$object,
          keyType = "SYMBOL",
          universe = universe,
          ont = ont,
          pAdjustMethod = "BH",
          readable = TRUE
        ),
        error = function(e) NULL
      )
      if (!is.null(res)) {
        df <- as.data.frame(res)
        if (nrow(df) > 0L) {
          ora_objects[[src]] <- res
          df$db <- src
          ora_rows[[idx]] <- head(df, max(1L, as.integer(max_terms)))
          idx <- idx + 1L
        }
      }
      if (!is.null(stats_vec) && length(stats_vec) >= 10L) {
        gsea_res <- tryCatch(
          clusterProfiler::gseGO(
            geneList = stats_vec,
            OrgDb = org_info$object,
            keyType = "SYMBOL",
            ont = ont,
            verbose = FALSE
          ),
          error = function(e) NULL
        )
        if (!is.null(gsea_res)) {
          df <- as.data.frame(gsea_res)
          if (nrow(df) > 0L) {
            gsea_objects[[src]] <- gsea_res
            df$db <- src
            gsea_rows[[length(gsea_rows) + 1L]] <- head(df, max(1L, as.integer(max_terms)))
          }
        }
      }
      next
    }

    bundle <- switch(
      src,
      Hallmark = pa_build_msig_term2gene("Hallmark", org_info$msigdbr_species),
      KEGG = pa_build_msig_term2gene("KEGG", org_info$msigdbr_species),
      CellMarker = list(term2gene = pa_build_cellmarker_term2gene(lineage_context), term2name = NULL),
      PanglaoDB = list(term2gene = pa_build_panglaodb_term2gene(lineage_context), term2name = NULL),
      LineageCustom = list(term2gene = pa_build_lineage_custom_term2gene(lineage_context), term2name = NULL),
      NULL
    )
    if (is.null(bundle)) next
    res <- pa_run_term2gene_enrichment(
      genes = genes,
      stats_vec = stats_vec,
      term2gene = bundle$term2gene,
      term2name = bundle$term2name,
      source_name = src,
      universe = universe,
      max_terms = max_terms
    )
    if (!is.null(res$ora_table) && nrow(res$ora_table) > 0L) {
      ora_objects[[src]] <- res$ora_object
      ora_rows[[idx]] <- res$ora_table
      idx <- idx + 1L
    }
    if (!is.null(res$gsea_table) && nrow(res$gsea_table) > 0L) {
      gsea_objects[[src]] <- res$gsea_object
      gsea_rows[[length(gsea_rows) + 1L]] <- res$gsea_table
    }
  }

  ora_table <- if (length(ora_rows) > 0L) do.call(rbind, ora_rows) else data.frame()
  gsea_table <- if (length(gsea_rows) > 0L) do.call(rbind, gsea_rows) else data.frame()
  rownames(ora_table) <- NULL
  rownames(gsea_table) <- NULL

  ora_path <- file.path(output_dir, "enrichment_ora.tsv")
  gsea_path <- file.path(output_dir, "enrichment_gsea.tsv")
  raw_rds_path <- file.path(output_dir, "enrichment_objects.rds")
  if (nrow(ora_table) > 0L) pa_write_tsv(ora_table, ora_path)
  if (nrow(gsea_table) > 0L) pa_write_tsv(gsea_table, gsea_path)
  interpret_input <- c(ora_objects, gsea_objects)
  if (length(interpret_input) > 0L) saveRDS(list(ora_objects = ora_objects, gsea_objects = gsea_objects, interpret_input = interpret_input), raw_rds_path)

  enrichment_packet <- pa_build_enrichment_packet(
    ora_table = if (nrow(ora_table) > 0L) ora_table else NULL,
    gsea_table = if (nrow(gsea_table) > 0L) gsea_table else NULL,
    ora_objects = if (length(ora_objects) > 0L) ora_objects else NULL,
    gsea_objects = if (length(gsea_objects) > 0L) gsea_objects else NULL,
    interpret_input = if (length(interpret_input) > 0L) interpret_input else NULL,
    source_dbs = sources,
    source_paths = c(if (nrow(ora_table) > 0L) ora_path else NULL, if (nrow(gsea_table) > 0L) gsea_path else NULL, if (length(interpret_input) > 0L) raw_rds_path else NULL),
    summary_note = sprintf("genes=%d | sources=%s | lineage=%s", length(genes), paste(sources, collapse = ", "), pa_null_coalesce(lineage_context, "NA")),
    raw_object_rds = if (length(interpret_input) > 0L) raw_rds_path else NA_character_
  )

  list(
    status = "ok",
    enrichment_packet = enrichment_packet,
    manifest = list(
      output_dir = output_dir,
      ora_path = if (nrow(ora_table) > 0L) ora_path else NA_character_,
      gsea_path = if (nrow(gsea_table) > 0L) gsea_path else NA_character_,
      raw_object_rds = if (length(interpret_input) > 0L) raw_rds_path else NA_character_
    )
  )
}

pa_run_interpret_agent_runner <- function(enrichment_packet,
                                          output_dir,
                                          context_str = "",
                                          gene_fc = NULL,
                                          model = NULL,
                                          api_key = NULL,
                                          dry_run = FALSE,
                                          add_ppi = TRUE,
                                          n_pathways = 50L) {
  output_dir <- pa_prepare_output_dir(output_dir)
  prompt <- pa_build_interpret_agent_prompt(enrichment_packet = enrichment_packet, context_str = context_str, gene_fc = gene_fc)
  prompt_path <- file.path(output_dir, "interpret_agent_prompt.txt")
  pa_write_markdown(prompt, prompt_path)

  live_interpret_input <- if (is.list(enrichment_packet)) enrichment_packet$interpret_input else NULL

  if (isTRUE(dry_run)) {
    packet <- pa_build_interpret_agent_packet(
      structured_table = data.frame(
        overview = "Dry-run only; no LLM request executed.",
        key_mechanisms = NA_character_,
        hypothesis = NA_character_,
        narrative = "Prompt generated successfully.",
        key_drivers = NA_character_,
        evidence = NA_character_,
        limitations = "Dry-run mode.",
        status = "dry_run",
        stringsAsFactors = FALSE,
        check.names = FALSE
      ),
      raw_payload = list(prompt = prompt),
      model = pa_null_coalesce(model, "deepseek-v4-flash"),
      source_paths = prompt_path,
      status = "dry_run"
    )
    return(list(status = "dry_run", prompt_path = prompt_path, interpret_packet = packet))
  }

  if (!is.null(live_interpret_input) && length(live_interpret_input) > 0L) {
    pa_source_interpret_helper()
    resolved_model <- pa_null_coalesce(model, "deepseek-chat")
    live_result <- tryCatch(
      interpret_agent(
        x = live_interpret_input,
        context = context_str,
        n_pathways = max(1L, as.integer(n_pathways)),
        model = resolved_model,
        api_key = api_key,
        add_ppi = isTRUE(add_ppi),
        gene_fold_change = pa_prepare_gene_stats(gene_fc)
      ),
      error = function(e) e
    )
    if (inherits(live_result, "error") && isTRUE(add_ppi)) {
      err_msg <- conditionMessage(live_result)
      if (grepl("string|ppi|timeout|network", err_msg, ignore.case = TRUE)) {
        live_result <- tryCatch(
          interpret_agent(
            x = live_interpret_input,
            context = context_str,
            n_pathways = max(1L, as.integer(n_pathways)),
            model = resolved_model,
            api_key = api_key,
            add_ppi = FALSE,
            gene_fold_change = pa_prepare_gene_stats(gene_fc)
          ),
          error = function(e) e
        )
      }
    }

    raw_rds_path <- file.path(output_dir, "interpret_agent_result.rds")
    raw_txt_path <- file.path(output_dir, "interpret_agent_raw.txt")
    if (!inherits(live_result, "error")) {
      saveRDS(live_result, raw_rds_path)
      pa_write_markdown(capture.output(str(live_result, max.level = 2)), raw_txt_path)
      structured_table <- pa_interpret_payload_to_table(live_result, raw_text = NA_character_, status = "available")
      structured_path <- file.path(output_dir, "interpret_agent_structured.tsv")
      pa_write_tsv(structured_table, structured_path)
      packet <- pa_build_interpret_agent_packet(
        structured_table = structured_table,
        raw_payload = live_result,
        model = resolved_model,
        source_paths = c(prompt_path, raw_rds_path, raw_txt_path, structured_path),
        status = "available"
      )
      return(list(
        status = "available",
        prompt_path = prompt_path,
        raw_path = raw_txt_path,
        raw_rds_path = raw_rds_path,
        structured_path = structured_path,
        interpret_packet = packet
      ))
    }
  }

  pa_source_deepseek_helper()
  resolved_model <- if (!is.null(model) && nzchar(pa_safe_trim(model))) pa_safe_trim(model) else tc_deepseek_default_chat_model()
  raw_text <- tryCatch(
    tc_deepseek_chat_request(prompt, model = resolved_model, api_key = api_key),
    error = function(e) structure(conditionMessage(e), class = "pa_interpret_error")
  )

  raw_path <- file.path(output_dir, "interpret_agent_raw.txt")
  pa_write_markdown(as.character(raw_text), raw_path)

  parsed <- if (!inherits(raw_text, "pa_interpret_error")) pa_parse_interpret_json(raw_text) else NULL
  status <- if (inherits(raw_text, "pa_interpret_error")) "error" else if (!is.null(parsed)) "available" else "raw_text"
  structured_table <- pa_interpret_payload_to_table(parsed, raw_text = as.character(raw_text), status = status)
  structured_path <- file.path(output_dir, "interpret_agent_structured.tsv")
  pa_write_tsv(structured_table, structured_path)

  packet <- pa_build_interpret_agent_packet(
    structured_table = structured_table,
    raw_payload = list(prompt = prompt, response = as.character(raw_text)),
    model = resolved_model,
    source_paths = c(prompt_path, raw_path, structured_path),
    status = status
  )

  list(
    status = status,
    prompt_path = prompt_path,
    raw_path = raw_path,
    structured_path = structured_path,
    interpret_packet = packet
  )
}

pa_run_report_runner <- function(unit,
                                 output_dir,
                                 program_registry = NULL,
                                 trajectory_branch_packet = NULL,
                                 synthesis_packet = NULL,
                                 report_title = NULL) {
  output_dir <- pa_prepare_output_dir(output_dir)
  if (!is.data.frame(unit) || nrow(unit) == 0L) stop("unit must be a non-empty analysis unit data.frame", call. = FALSE)

  if (is.null(report_title) || !nzchar(pa_safe_trim(report_title))) {
    report_title <- sprintf("Program Architecture Report — %s", unit$unit_id[[1]])
  }

  lines <- c(
    sprintf("# %s", report_title),
    "",
    sprintf("- **unit_id**: `%s`", unit$unit_id[[1]]),
    sprintf("- **lineage**: `%s`", unit$lineage[[1]]),
    sprintf("- **state_level**: `%s`", unit$state_level[[1]]),
    sprintf("- **contrast**: `%s` (`%s` vs `%s`)", unit$contrast_id[[1]], unit$condition_a[[1]], unit$condition_b[[1]]),
    "",
    "## Program sources",
    ""
  )

  if (is.data.frame(program_registry) && nrow(program_registry) > 0L && "source_type" %in% colnames(program_registry)) {
    src_counts <- sort(table(program_registry$source_type), decreasing = TRUE)
    lines <- c(lines, sprintf("- %s: %d", names(src_counts), as.integer(src_counts)), "")
  } else {
    lines <- c(lines, "- No program registry provided.", "")
  }

  lines <- c(lines, "## Trajectory", "", pa_trajectory_packet_summary_lines(trajectory_branch_packet), "")
  lines <- c(lines, "## Synthesis", "", pa_synthesis_packet_summary_lines(synthesis_packet), "")

  ora_tbl <- NULL
  interpret_tbl <- NULL
  if (is.list(synthesis_packet) && is.list(synthesis_packet$enrichment_packet)) ora_tbl <- synthesis_packet$enrichment_packet$ora_table
  if (is.list(synthesis_packet) && is.list(synthesis_packet$interpret_agent_packet)) interpret_tbl <- synthesis_packet$interpret_agent_packet$structured_table

  lines <- c(lines, "## Top enrichment terms", "")
  if (is.data.frame(ora_tbl) && nrow(ora_tbl) > 0L) {
    desc_col <- c("Description", "term", "ID")[c("Description", "term", "ID") %in% colnames(ora_tbl)][1]
    db_col <- if ("db" %in% colnames(ora_tbl)) "db" else NA_character_
    top_tbl <- head(ora_tbl, 10)
    lines <- c(lines, vapply(seq_len(nrow(top_tbl)), function(i) {
      prefix <- if (!is.na(db_col)) sprintf("[%s] ", pa_safe_trim(top_tbl[[db_col]][i])) else ""
      sprintf("- %s%s", prefix, pa_safe_trim(top_tbl[[desc_col]][i]))
    }, character(1)), "")
  } else {
    lines <- c(lines, "- No enrichment rows available.", "")
  }

  lines <- c(lines, "## Interpret agent", "")
  if (is.data.frame(interpret_tbl) && nrow(interpret_tbl) > 0L) {
    rec <- interpret_tbl[1, , drop = FALSE]
    for (field in c("overview", "key_mechanisms", "hypothesis", "narrative", "key_drivers", "evidence", "limitations")) {
      if (field %in% colnames(rec)) {
        lines <- c(lines, sprintf("### %s", gsub("_", " ", field)), "", pa_null_coalesce(pa_safe_trim(rec[[field]][1]), "NA"), "")
      }
    }
  } else {
    lines <- c(lines, "- No interpret_agent output available.", "")
  }

  report_path <- file.path(output_dir, "REPORT.md")
  pa_write_markdown(lines, report_path)
  report_packet <- pa_build_report_packet(
    report_md_path = report_path,
    sections = c("program_sources", "trajectory", "synthesis", "top_enrichment_terms", "interpret_agent"),
    report_title = report_title
  )

  list(
    status = "ok",
    report_packet = report_packet,
    report_md_path = report_path
  )
}

pa_run_synthesis_runner <- function(unit,
                                    gene_vector,
                                    output_dir,
                                    context_str = "",
                                    gene_fc = NULL,
                                    enrichment_sources = c("GO_BP", "GO_MF", "GO_CC", "KEGG", "Hallmark", "CellMarker", "PanglaoDB", "LineageCustom"),
                                    interpret_dry_run = TRUE,
                                    species = "human",
                                    lineage_context = NULL,
                                    interpret_model = NULL,
                                    interpret_api_key = NULL,
                                    add_ppi = TRUE) {
  output_dir <- pa_prepare_output_dir(output_dir)
  lineage_context <- pa_null_coalesce(lineage_context, if (is.data.frame(unit) && "lineage" %in% colnames(unit)) unit$lineage[[1]] else NA_character_)
  enrich_res <- pa_run_enrichment_runner(
    gene_vector = gene_vector,
    output_dir = file.path(output_dir, "enrichment"),
    species = species,
    sources = enrichment_sources,
    gene_stats = gene_fc,
    lineage_context = lineage_context
  )
  interpret_res <- pa_run_interpret_agent_runner(
    enrichment_packet = enrich_res$enrichment_packet,
    output_dir = file.path(output_dir, "interpret_agent"),
    context_str = context_str,
    gene_fc = gene_fc,
    model = interpret_model,
    api_key = interpret_api_key,
    dry_run = interpret_dry_run,
    add_ppi = add_ppi
  )
  synthesis_packet <- pa_build_synthesis_packet(
    enrichment_packet = enrich_res$enrichment_packet,
    interpret_agent_packet = interpret_res$interpret_packet
  )
  report_res <- pa_run_report_runner(
    unit = unit,
    output_dir = file.path(output_dir, "report"),
    synthesis_packet = synthesis_packet
  )
  synthesis_packet$report_packet <- report_res$report_packet
  list(
    status = "ok",
    enrichment = enrich_res,
    interpret = interpret_res,
    report = report_res,
    synthesis_packet = synthesis_packet
  )
}

if (sys.nframe() == 0) {
  cat("Synthesis Bridge Helper (2026-04-28 v1) loaded.\n")
}
