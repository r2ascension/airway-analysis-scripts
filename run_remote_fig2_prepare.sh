#!/usr/bin/env bash
set -euo pipefail

OUT=/home/h2048/data/py/20260604/fig2_bcell_assets
FOCUS=$OUT/focus_raw
ANN=$OUT/annotated
RAW=$OUT/raw

mkdir -p "$FOCUS" "$ANN" "$RAW/umap" "$RAW/proportion" "$RAW/ml" "$RAW/pathway"

cp /home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/pseudobulk_de/Memory_B/sinus_vs_respiratory_airway/DESeq2_results.csv "$FOCUS/memory_b_sinus_vs_respiratory_airway_DESeq2_results.csv"
cp /home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/pseudobulk_de/Naive_B/nose_vs_lung_parenchyma/DESeq2_results.csv "$FOCUS/naive_b_nose_vs_lung_parenchyma_DESeq2_results.csv"
cp /home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/pseudobulk_de/Plasma/sinus_vs_lung_parenchyma/DESeq2_results.csv "$FOCUS/plasma_sinus_vs_lung_parenchyma_DESeq2_results.csv"

cp /home/h2048/data/py/20260602/bcell_nested_ring_umap_softened_heatmap_20260602/bcell_nested_ring_umap_softened_heatmap_20260602.png "$RAW/umap/"
cp /home/h2048/data/py/20260602/bcell_nested_ring_umap_softened_heatmap_20260602/bcell_nested_ring_umap_softened_heatmap_20260602.pdf "$RAW/umap/"
cp /home/h2048/data/py/20260602/bcell_nested_ring_umap_softened_heatmap_20260602/bcell_nested_ring_umap_softened_heatmap_20260602_summary.json "$RAW/umap/"
cp /home/h2048/data/py/20260602/bcell_nested_ring_umap_softened_heatmap_20260602/bcell_nested_ring_umap_softened_heatmap_20260602_l2_tissue.tsv "$RAW/umap/"
cp /home/h2048/data/py/20260602/bcell_nested_ring_umap_softened_heatmap_20260602/bcell_nested_ring_umap_softened_heatmap_20260602_l3_tissue.tsv "$RAW/umap/"
cp /home/h2048/data/py/20260602/bcell_nested_ring_umap_softened_heatmap_20260602/bcell_nested_ring_umap_softened_heatmap_20260602_heatmap_matrix.tsv "$RAW/umap/"
cp /home/h2048/data/py/20260602/bcell_nested_ring_umap_softened_heatmap_20260602/bcell_nested_ring_umap_softened_heatmap_20260602_sampled_cells.tsv "$RAW/umap/"

cp /home/h2048/data/py/20260531/normal_airway_ml_bcell_full_run_20260531/feature_export/features/composition_fractions.tsv "$RAW/proportion/"
cp /home/h2048/data/py/20260531/normal_airway_ml_bcell_full_run_20260531/feature_export/features/composition_counts.tsv "$RAW/proportion/"
cp /home/h2048/data/py/20260531/normal_airway_ml_bcell_full_run_20260531/audit/site_by_celltype.tsv "$RAW/proportion/"
cp /home/h2048/data/py/20260531/normal_airway_ml_bcell_full_run_20260531/audit/site_by_sample.tsv "$RAW/proportion/"

cp /home/h2048/data/py/20260531/normal_airway_ml_bcell_full_run_20260531/core_discovery/figures/bcell_core_discovery_contrast_overview.png "$RAW/ml/"
cp /home/h2048/data/py/20260531/normal_airway_ml_bcell_full_run_20260531/core_discovery/figures/bcell_core_discovery_contrast_overview.pdf "$RAW/ml/"
cp /home/h2048/data/py/20260531/normal_airway_ml_bcell_full_run_20260531/core_discovery/figures/bcell_core_discovery_site_specific_dotplot.png "$RAW/ml/"
cp /home/h2048/data/py/20260531/normal_airway_ml_bcell_full_run_20260531/core_discovery/figures/bcell_core_discovery_site_specific_dotplot.pdf "$RAW/ml/"
cp /home/h2048/data/py/20260531/normal_airway_ml_bcell_full_run_20260531/core_discovery/summaries/site_core_summary.tsv "$RAW/ml/"
cp /home/h2048/data/py/20260531/normal_airway_ml_bcell_full_run_20260531/core_discovery/summaries/contrast_summary.tsv "$RAW/ml/"

for path in \
  /home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/reports/l3_ofa/same_l3_other_tissues/Memory_B/sinus_vs_other_tissues/enrichment_bubble.png \
  /home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/reports/l3_ofa/same_l3_other_tissues/Memory_B/sinus_vs_other_tissues/enrichment_bubble_data.csv \
  /home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/reports/l3_ofa/same_l3_other_tissues/Naive_B/nose_vs_other_tissues/enrichment_bubble.png \
  /home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/reports/l3_ofa/same_l3_other_tissues/Naive_B/nose_vs_other_tissues/enrichment_bubble_data.csv \
  /home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/reports/l3_ofa/same_l3_other_tissues/Naive_B/nose_vs_other_tissues/enrichment_down/Hallmark.csv \
  /home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/reports/l3_ofa/same_l3_other_tissues/Naive_B/nose_vs_other_tissues/enrichment_down/Hallmark_dotplot.pdf \
  /home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/reports/l3_ofa/same_l3_other_tissues/Plasma_IgA/sinus_vs_other_tissues/enrichment_bubble.png \
  /home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/reports/l3_ofa/same_l3_other_tissues/Plasma_IgA/sinus_vs_other_tissues/enrichment_bubble_data.csv \
  /home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/reports/l3_ofa/same_l3_other_tissues/Plasma_IgA/sinus_vs_other_tissues/enrichment_down/Hallmark.csv \
  /home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/reports/l3_ofa/same_l3_other_tissues/Plasma_IgA/sinus_vs_other_tissues/enrichment_down/Hallmark_dotplot.pdf \
  /home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/reports/l3_ofa/same_l3_other_tissues/Plasma_IgG/sinus_vs_other_tissues/enrichment_bubble.png \
  /home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/reports/l3_ofa/same_l3_other_tissues/Plasma_IgG/sinus_vs_other_tissues/enrichment_bubble_data.csv \
  /home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/reports/l3_ofa/same_l3_other_tissues/Plasma_IgG/sinus_vs_other_tissues/enrichment_down/Hallmark.csv \
  /home/h2048/data/R/0508/bcell_tissue_comparison_v2_6_8_c22_c13_c25_c14drop_20260508/reports/l3_ofa/same_l3_other_tissues/Plasma_IgG/sinus_vs_other_tissues/enrichment_down/Hallmark_dotplot.pdf
do
  cp "$path" "$RAW/pathway/"
done

BCELL_FOCUS_INPUT_DIR="$FOCUS" /home/h2048/miniconda3/envs/pyscenic/bin/python /home/h2048/script/compute_bcell_focus_gene_proportions_20260604.py
VOLCANO_INPUT_DIR="$FOCUS" VOLCANO_OUTPUT_DIR="$ANN" Rscript /home/h2048/script/annotate_bcell_focus_volcanoes_20260604.R

find "$OUT" -maxdepth 2 -type f | sort
