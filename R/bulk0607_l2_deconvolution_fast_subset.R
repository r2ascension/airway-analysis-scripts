#!/usr/bin/env Rscript
# ==============================================================================
# Bulk RNA-seq L2 Deconvolution — FAST SUBSAMPLED VERSION
# Subsamples 2-3 samples per dataset for a quick end-to-end run (~50 samples)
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

Sys.setenv(OMP_NUM_THREADS="4", MKL_NUM_THREADS="4", OPENBLAS_NUM_THREADS="4")
set.seed(42)

OUTPUT_DIR <- "/home/h2048/data/R/bulk0607"
BULK_ROOT <- "/home/h2048/data/bulk0607/nasal_bulk_datasets_2026-06-07"
GEP_CSV <- file.path(OUTPUT_DIR, "reference/combined_l2_gep.csv.gz")

N_CORES <- 8
MAX_SAMPLES_PER_DATASET <- 3  # stratified subsampling
KEY_MALIGNANT <- NULL
OUTLIER_CUT <- 0.01
OUTLIER_FRAC <- 0.1

dir.create(file.path(OUTPUT_DIR, "fast_results"), showWarnings=FALSE, recursive=TRUE)
dir.create(file.path(OUTPUT_DIR, "fast_results/figures"), showWarnings=FALSE)

cat("=== Fast Subsampled L2 Deconvolution ===\n")
cat(sprintf("Max %d samples per dataset\n", MAX_SAMPLES_PER_DATASET))

# ---- Helpers ----
normalize_gene_symbols <- function(g) toupper(sub("\\.\\d+$", "", g))

map_genes_to_symbols <- function(gene_vec) {
  ids <- sub("\\.\\d+$", "", gene_vec)
  is_ensembl <- grepl("^ENSG\\d+$", ids)
  is_refseq <- grepl("^N[MR]_\\d+", ids)
  is_symbol <- !is_ensembl & !is_refseq
  result <- rep(NA_character_, length(ids))
  result[is_symbol] <- toupper(ids[is_symbol])
  if (any(is_ensembl)) {
    mapped <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys=ids[is_ensembl], columns="SYMBOL", keytype="ENSEMBL", multiVals="first"))
    result[is_ensembl] <- setNames(mapped$SYMBOL, mapped$ENSEMBL)[ids[is_ensembl]]
  }
  if (any(is_refseq)) {
    mapped <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys=ids[is_refseq], columns="SYMBOL", keytype="REFSEQ", multiVals="first"))
    result[is_refseq] <- setNames(mapped$SYMBOL, mapped$REFSEQ)[ids[is_refseq]]
  }
  na_idx <- is.na(result); result[na_idx] <- toupper(ids[na_idx])
  result
}

load_mtx_dir <- function(mtx_dir) {
  mat <- Matrix::readMM(file.path(mtx_dir, "matrix.mtx"))
  barcodes <- fread(file.path(mtx_dir, "barcodes.tsv"), header=FALSE)[[1]]
  features <- fread(file.path(mtx_dir, "features.tsv"), header=FALSE)
  raw_genes <- if (ncol(features) >= 2) features[[2]] else features[[1]]
  # Validate
  gc <- sub("\\.\\d+$", "", raw_genes)
  bad_types <- gc %in% c("protein_coding","miRNA","lincRNA","lncRNA","snRNA","snoRNA","rRNA","misc_RNA","processed_pseudogene","unprocessed_pseudogene","transcribed_unprocessed_pseudogene","TEC")
  if (sum(bad_types) > length(gc)*0.3) stop("Corrupted features: gene types, not symbols")
  genes <- map_genes_to_symbols(raw_genes)
  rownames(mat) <- genes; colnames(mat) <- barcodes
  mat[!duplicated(genes), , drop=FALSE]
}

filter_technical <- function(g) {
  bad <- grepl("^MT-",g)|grepl("^RPS",g)|grepl("^RPL",g)|grepl("^MRPS",g)|grepl("^MRPL",g)|grepl("^HBA",g)|grepl("^HBB",g)|grepl("^HBG",g)|grepl("^HBD",g)|grepl("^HBE",g)|grepl("^HSPA",g)|grepl("^HSPB",g)|grepl("^DNAJ",g)|g%in%c("MALAT1","NEAT1","XIST")
  !bad
}

# ---- Load GEP ----
cat("\n[1/4] Loading GEP reference...\n")
gep_raw <- fread(GEP_CSV, header=TRUE)
gep_genes <- colnames(gep_raw)[-1]
gep_mat <- as.matrix(gep_raw[,-1,with=FALSE])
rownames(gep_mat) <- gep_raw[[1]]; colnames(gep_mat) <- gep_genes
cat(sprintf("  %d L2 types x %d genes\n", nrow(gep_mat), ncol(gep_mat)))

# ---- Load bulk with subsampling ----
cat("\n[2/4] Loading bulk data (subsampled)...\n")

mtx_dirs <- c(
  list.dirs(file.path(BULK_ROOT, "GEO"), recursive=TRUE, full.names=TRUE),
  list.dirs(file.path(BULK_ROOT, "ArrayExpress"), recursive=TRUE, full.names=TRUE)
)
mtx_dirs <- mtx_dirs[grepl("/mtx/", mtx_dirs) & basename(mtx_dirs) != "mtx"]

bulk_list <- list()
sample_to_dataset <- character(0)
all_genes <- character(0)

for (d in mtx_dirs) {
  ds <- basename(d)
  tryCatch({
    mat <- load_mtx_dir(d)
    n_total <- ncol(mat)
    # Stratified random subsample
    n_keep <- min(MAX_SAMPLES_PER_DATASET, n_total)
    keep_idx <- sample(n_total, n_keep)
    mat <- mat[, keep_idx, drop=FALSE]
    cat(sprintf("  %s: %d genes, %d/%d samples kept\n", ds, nrow(mat), n_keep, n_total))
    bulk_list[[ds]] <- mat
    all_genes <- union(all_genes, rownames(mat))
  }, error=function(e) cat(sprintf("  [SKIP] %s: %s\n", ds, e$message)))
}

cat(sprintf("Loaded %d datasets, %d union genes\n", length(bulk_list), length(all_genes)))

# ---- Integrate ----
cat("\n[3/4] Integrating...\n")
ref_genes_upper <- toupper(gep_genes)
keep_genes <- intersect(toupper(all_genes), ref_genes_upper)
keep_genes <- keep_genes[filter_technical(keep_genes)]
cat(sprintf("  Genes: %d (ref ∩ bulk, tech-filtered)\n", length(keep_genes)))

bulk_filtered <- list()
for (ds in names(bulk_list)) {
  mat <- bulk_list[[ds]]
  genes_u <- toupper(rownames(mat))
  row_map <- setNames(rownames(mat), genes_u)
  row_map <- row_map[!duplicated(names(row_map))]
  mat_sub <- mat[row_map, , drop=FALSE]
  rownames(mat_sub) <- toupper(rownames(mat_sub))
  colnames(mat_sub) <- paste0(ds, "|", colnames(mat_sub))
  sample_to_dataset[colnames(mat_sub)] <- ds
  bulk_filtered[[ds]] <- mat_sub
}

# Intersection of genes across all datasets
common <- Reduce(intersect, lapply(bulk_filtered, rownames))
common <- intersect(common, keep_genes)
cat(sprintf("  Common genes: %d\n", length(common)))

for (ds in names(bulk_filtered)) {
  bulk_filtered[[ds]] <- bulk_filtered[[ds]][common, , drop=FALSE]
}

unified <- do.call(cbind, unname(bulk_filtered))
cat(sprintf("  Unified: %d genes x %d samples\n", nrow(unified), ncol(unified)))

# ---- BayesPrism ----
cat("\n[4/4] BayesPrism...\n")

# Align GEP and bulk
gep_u <- toupper(colnames(gep_mat))
bulk_u <- toupper(rownames(unified))
common <- intersect(gep_u, bulk_u)

gep_map <- setNames(colnames(gep_mat), gep_u)
bulk_map <- setNames(rownames(unified), bulk_u)

gep_use <- gep_mat[, gep_map[common], drop=FALSE]
colnames(gep_use) <- common
bulk_use <- as.matrix(unified[bulk_map[common], , drop=FALSE])
rownames(bulk_use) <- common
bulk_use_t <- t(bulk_use)

l2_names <- rownames(gep_use)
l2_safe <- make.names(l2_names)
rownames(gep_use) <- l2_safe

cat(sprintf("  GEP: %d types x %d genes, Bulk: %d samples x %d genes\n",
            nrow(gep_use), ncol(gep_use), nrow(bulk_use_t), ncol(bulk_use_t)))

t0 <- Sys.time()
bp_prism <- new.prism(reference=gep_use, input.type="GEP",
  cell.type.labels=l2_safe, cell.state.labels=l2_safe,
  key=KEY_MALIGNANT, mixture=bulk_use_t,
  outlier.cut=OUTLIER_CUT, outlier.fraction=OUTLIER_FRAC)

bp_res <- run.prism(prism=bp_prism, n.cores=N_CORES)
elapsed <- as.numeric(difftime(Sys.time(), t0, units="mins"))
cat(sprintf("  Done in %.1f min\n", elapsed))

# Save
saveRDS(bp_res, file.path(OUTPUT_DIR, "fast_results/bayesprism_full.rds"))

theta <- get.fraction(bp_res, which.theta="final", state.or.type="type")
colnames(theta) <- l2_safe
fwrite(as.data.table(theta, keep.rownames="sample"),
       file.path(OUTPUT_DIR, "fast_results/theta_final.csv"))

Z_3d <- get.exp(bp_res, state.or.type="type")
# get.exp() returns 3D array: samples × genes × types
cat(sprintf("  Z matrix (3D): %d samples x %d genes x %d types\n",
            dim(Z_3d)[1], dim(Z_3d)[2], dim(Z_3d)[3]))
saveRDS(Z_3d, file.path(OUTPUT_DIR, "fast_results/Z_3d_array.rds"))

# Save 2D summary: mean expression per gene per cell type
Z_2d <- apply(Z_3d, c(2, 3), mean)  # genes × types
colnames(Z_2d) <- l2_safe
saveRDS(Z_2d, file.path(OUTPUT_DIR, "fast_results/Z_matrix.rds"))

# ---- Quick viz ----
cat("Generating quick figures...\n")
n_ct <- ncol(theta); n_s <- nrow(theta)
ct_colors <- colorRampPalette(brewer.pal(12,"Paired"))(n_ct)
names(ct_colors) <- colnames(theta)

# Stacked bar
theta_long <- melt(as.data.table(theta, keep.rownames="sample"),
                   id.vars="sample", variable.name="cell_type", value.name="fraction")
order_dt <- theta_long[, .SD[which.max(fraction)], by=sample]
theta_long[, sample := factor(sample, levels=order_dt[order(cell_type,-fraction), sample])]

p1 <- ggplot(theta_long, aes(x=sample, y=fraction, fill=cell_type)) +
  geom_col(width=0.72, color="white", linewidth=0.2) +
  scale_fill_manual(values=ct_colors) +
  scale_y_continuous(expand=c(0,0), labels=percent_format()) +
  labs(title=sprintf("BayesPrism L2 Deconvolution (n=%d samples)", n_s),
       x="Sample", y="Estimated Fraction") +
  theme_bw(10) + theme(axis.text.x=element_text(angle=90, hjust=1, size=6))
ggsave(file.path(OUTPUT_DIR, "fast_results/figures/stacked_bar.pdf"), p1, width=14, height=8)

# Mean fractions
mean_dt <- theta_long[, .(mean=mean(fraction), sd=sd(fraction)), by=cell_type]
mean_dt[, cell_type := factor(cell_type, levels=mean_dt[order(-mean), cell_type])]
p2 <- ggplot(mean_dt, aes(x=cell_type, y=mean, fill=cell_type)) +
  geom_col() + geom_errorbar(aes(ymin=pmax(0,mean-sd), ymax=mean+sd), width=0.2) +
  scale_fill_manual(values=ct_colors) +
  scale_y_continuous(labels=percent_format()) +
  labs(title="Mean L2 Fractions", x="L2 Cell Type", y="Mean Fraction") +
  theme_bw(10) + theme(axis.text.x=element_text(angle=45, hjust=1), legend.position="none")
ggsave(file.path(OUTPUT_DIR, "fast_results/figures/mean_fractions.pdf"), p2, width=12, height=7)

# Theta heatmap
pdf(file.path(OUTPUT_DIR, "fast_results/figures/theta_heatmap.pdf"), width=12, height=max(6, n_s*0.6+2))
pheatmap(theta, cluster_rows=n_s>2, cluster_cols=TRUE,
         color=colorRampPalette(c("white","#4393c3","#08306b"))(100),
         main="L2 Cell Type Fractions", display_numbers=TRUE,
         number_format="%.3f", fontsize_number=8, fontsize_col=9, angle_col=45)
dev.off()

cat(sprintf("\n=== DONE in %.1f min ===\n", elapsed))
cat(sprintf("Results: %s/fast_results/\n", OUTPUT_DIR))
cat(sprintf("  theta_final.csv: %d samples x %d L2 types\n", n_s, n_ct))
