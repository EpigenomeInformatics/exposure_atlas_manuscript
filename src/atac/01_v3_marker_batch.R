#!/usr/bin/env Rscript

#####################################################################
# 01_v3_marker_batch.R
# Canonical marker activity per sample and cell type, across batches and exposure groups (R2)
#####################################################################
suppressPackageStartupMessages({
  library(ArchR)
  library(dplyr)
  library(ggplot2)
})
set.seed(12)
addArchRThreads(threads = 30)

repo_dir <- "/scratch/icbb/igunduz/irem_github/exposure_atlas_manuscript"
outputDir <- "/icbb/projects/igunduz/archr_projects/icbb/projects/igunduz/archr_project_011023/"
source(file.path(repo_dir, "utils/archr_utils.R"))
source(file.path(repo_dir, "utils/helpers.R"))
project <- loadArchRProjectForce(outputDir)
project <- fix_hiv_labels_project(project)

cc <- as.data.frame(project@cellColData) %>%
  dplyr::filter(!sample_exposure_group %in% c("BA_na", "BA_vac")) %>%
  dplyr::mutate(cohort = dplyr::recode(as.character(sample_exposure_type), C19 = "COVID-19"))

# batch: supplier (aliases cohort), split by processing date where recorded (COVID-19)
s1 <- readxl::read_excel(file.path(repo_dir, "sample_annots/All_Supplementary_Tables.xlsx"), sheet = "Table S1")
amc <- read.csv(file.path(repo_dir, "sample_annots/ATAC_metadata_covid.csv"), stringsAsFactors = FALSE)
s1$processing_date <- amc$processing_date[match(sub("_fragments\\.tsv\\.gz$", "", s1$arrow_name), amc$arrow_name)]
s1$batch <- ifelse(is.na(s1$processing_date), s1$supplier, paste(s1$supplier, s1$processing_date))

canon_genes <- c("CD3D", "CD4", "CD8A", "CD8B", "CCR7", "SELL", "IL7R", "GZMB", "NKG7", "KLRD1", "NCAM1",
                 "FCGR3A", "CD14", "LYZ", "CSF1R", "MS4A1", "CD79A", "TCL1A", "IGHD", "CD27", "JCHAIN",
                 "MZB1", "FCER1A", "CD1C", "ZBTB16", "SLC4A10", "TRDC", "FOXP3", "IL2RA",
                 "LEF1", "TCF7", "GZMK", "CCL5", "PRDM1", "FCER2", "IL4R", "AIM2", "TNFRSF13B", "SSPN",
                 "VCAN", "S100A8", "FCN1", "CCR2", "MS4A7", "CDKN1C", "CX3CR1")

# COVID-19 arrows hold gene scores for CD8+ memory T cells only: recompute them for all cells
covid_arrows <- getArrowFiles(project)[names(getArrowFiles(project)) %in% unique(cc$Sample[cc$cohort == "COVID-19"])]
covid_gs_cells <- lapply(covid_arrows, function(a) tryCatch(ArchR:::.availableCells(a, subGroup = "GeneScoreMatrix"),
                                                            error = function(e) character(0)))
redo <- names(covid_arrows)[mapply(function(s, x) !all(rownames(cc)[cc$Sample == s] %in% x), names(covid_arrows), covid_gs_cells)]
if (length(redo) > 0) {
  addGeneScoreMatrix(input = covid_arrows[redo], genes = getGenes(project), blacklist = getBlacklist(project),
                     threads = 30, force = TRUE)
}

# mean non-imputed gene score per sample and cell type (cells present in the arrow files)
arrow_cells <- unlist(lapply(getArrowFiles(project), ArchR:::.availableCells, subGroup = "GeneScoreMatrix"))
use_cells <- intersect(rownames(cc), arrow_cells)
project <- addCellColData(project, data = paste(project$ClusterCellTypes, project$Sample, sep = "__"),
                          name = "ct_sample", cells = getCellNames(project), force = TRUE)
gs_grp <- getGroupSE(project[use_cells, ], useMatrix = "GeneScoreMatrix", groupBy = "ct_sample", divideN = TRUE)
mk_genes <- canon_genes[canon_genes %in% rowData(gs_grp)$name]

grp_info <- cc[use_cells, ] %>%
  dplyr::count(ct_sample = paste(ClusterCellTypes, Sample, sep = "__"), cell_type = ClusterCellTypes, Sample,
               cohort, exposure_group = sample_exposure_group, name = "n_cells") %>%
  dplyr::filter(n_cells >= 20)
grp_info$batch <- s1$batch[match(grp_info$Sample, s1$arrow_name)]

mk_log <- log2(assay(gs_grp)[match(mk_genes, rowData(gs_grp)$name), grp_info$ct_sample, drop = FALSE] + 1)
rownames(mk_log) <- mk_genes
mk_c <- mk_log - rowMeans(mk_log)

# each sample's marker profile vs every cell type's profile (sample left out of its own)
ct_sum <- sapply(split(grp_info$ct_sample, grp_info$cell_type), function(g) rowSums(mk_c[, g, drop = FALSE]))
ct_n <- as.numeric(table(grp_info$cell_type)[colnames(ct_sum)])
prof_cor <- t(sapply(seq_len(nrow(grp_info)), function(i) {
  x <- mk_c[, i]
  prof <- sweep(ct_sum, 2, ct_n, "/")
  own <- match(grp_info$cell_type[i], colnames(ct_sum))
  prof[, own] <- (ct_sum[, own] - x) / (ct_n[own] - 1)
  cor(x, prof)
}))
colnames(prof_cor) <- colnames(ct_sum)
grp_info$cor_own_type <- prof_cor[cbind(seq_len(nrow(grp_info)), match(grp_info$cell_type, colnames(prof_cor)))]
grp_info$best_match <- colnames(prof_cor)[max.col(replace(prof_cor, is.na(prof_cor), -Inf), ties.method = "first")]
grp_info$matches_own_type <- grp_info$best_match == grp_info$cell_type
write.csv(cbind(grp_info[, -1], t(mk_log)), file.path(repo_dir, "figures/marker_activity_per_sample.csv"), row.names = FALSE)

# top-3 markers per cell type x batch x exposure group vs the top 3 over all samples
top3 <- function(cols) head(rownames(mk_c)[order(-rowMeans(mk_c[, cols, drop = FALSE]))], 3)
ct_top3 <- lapply(split(grp_info$ct_sample, grp_info$cell_type), top3)
mk_summary <- grp_info %>%
  dplyr::group_by(cell_type, batch, cohort, exposure_group) %>%
  dplyr::summarise(n_samples = dplyr::n(), median_cor_own_type = median(cor_own_type, na.rm = TRUE),
                   frac_matches_own_type = mean(matches_own_type),
                   top3_markers = paste(top3(ct_sample), collapse = ","),
                   shared_with_overall_top3 = length(intersect(top3(ct_sample), ct_top3[[cell_type[1]]])),
                   .groups = "drop")
write.csv(mk_summary, file.path(repo_dir, "figures/marker_activity_exposure_summary.csv"), row.names = FALSE)

# ---- response figure (paper style: Figure 1 and Supplementary Figure 1H colours) ----
suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
})
cell_type_colors <- c("B_mem" = "#AE017E", "B_naive" = "#F768A1", "DC" = "#67000D", "Mono_CD14" = "#FE9929",
                      "Mono_CD16" = "#CC4C02", "NK_CD16" = "#A65628", "Plasma" = "#A106BD", "T_mait" = "#41B6C4",
                      "T_mem_CD4" = "#4292c6", "T_mem_CD8" = "#0074cc", "T_mix" = "#888FB5", "T_naive" = "#C7E9B4")
exposure_colors <- c("C19_ctrl" = "grey50", "C19_mild" = "#8FBC8F", "C19_mod" = "#2C948F", "C19_sev" = "#006400",
                     "HIV_ctrl" = "#4F619D", "HIV_acu" = "#893368", "HIV_chr" = "#825CA3",
                     "Influenza_ctrl" = "#4F619D", "Influenza_d3" = "#FFD34E", "Influenza_d6" = "#EBB332",
                     "Influenza_d30" = "#E1861A", "OP_low" = "#BADBF4", "OP_med" = "#94A9D3", "OP_high" = "#16528A")
ct_levels <- sort(unique(grp_info$cell_type))
grp_levels <- union(names(exposure_colors), unique(grp_info$exposure_group))
gs_pal <- ArchR::paletteContinuous(set = "solarExtra")

# A: mean marker activity per cell type and exposure group, z-scored per gene
mk_lineage <- c(CD3D = "T", CD4 = "T", CD8A = "T", CD8B = "T", IL7R = "T", FOXP3 = "T", IL2RA = "T",
                ZBTB16 = "T", SLC4A10 = "T", TRDC = "T",
                CCR7 = "T naive", SELL = "T naive", LEF1 = "T naive", TCF7 = "T naive",
                GZMK = "T memory", CCL5 = "T memory", PRDM1 = "T memory",
                GZMB = "NK", NKG7 = "NK", KLRD1 = "NK", NCAM1 = "NK", FCGR3A = "NK",
                MS4A1 = "B", CD79A = "B",
                TCL1A = "B naive", IGHD = "B naive", FCER2 = "B naive", IL4R = "B naive",
                CD27 = "B memory", AIM2 = "B memory", TNFRSF13B = "B memory", SSPN = "B memory",
                JCHAIN = "Plasma", MZB1 = "Plasma", CSF1R = "Mono",
                CD14 = "Mono CD14", LYZ = "Mono CD14", VCAN = "Mono CD14", S100A8 = "Mono CD14", FCN1 = "Mono CD14", CCR2 = "Mono CD14",
                MS4A7 = "Mono CD16", CDKN1C = "Mono CD16", CX3CR1 = "Mono CD16", FCER1A = "DC", CD1C = "DC")
mk_lineage <- mk_lineage[names(mk_lineage) %in% rownames(mk_log)]
col_info <- grp_info %>%
  dplyr::distinct(cell_type, exposure_group, batch) %>%
  dplyr::arrange(factor(cell_type, levels = ct_levels), factor(exposure_group, levels = grp_levels), batch)
col_key <- paste(col_info$cell_type, col_info$exposure_group, col_info$batch, sep = "__")
grp_key <- paste(grp_info$cell_type, grp_info$exposure_group, grp_info$batch, sep = "__")
batch_colors <- setNames(c("grey20", "grey50", "grey75", "grey90")[seq_along(unique(grp_info$batch))], sort(unique(grp_info$batch)))
mk_mat <- sapply(col_key, function(k) rowMeans(mk_log[names(mk_lineage), grp_info$ct_sample[grp_key == k], drop = FALSE]))
mk_z <- t(scale(t(mk_mat)))
ht <- Heatmap(mk_z, name = "z-score", col = colorRamp2(seq(-2, 2, length.out = length(gs_pal)), gs_pal),
              cluster_rows = FALSE, cluster_columns = FALSE, show_column_names = FALSE,
              row_split = factor(mk_lineage, levels = unique(mk_lineage)), row_title_rot = 0,
              row_names_side = "left", row_names_gp = gpar(fontsize = 8),
              column_split = factor(col_info$cell_type, levels = ct_levels), column_title = NULL, column_gap = unit(1, "mm"),
              top_annotation = HeatmapAnnotation(Cell_Type = col_info$cell_type, Condition = col_info$exposure_group,
                                                 Batch = col_info$batch,
                                                 col = list(Cell_Type = cell_type_colors, Condition = exposure_colors,
                                                            Batch = batch_colors),
                                                 annotation_name_side = "left"))
pA <- patchwork::wrap_elements(full = grid::grid.grabExpr(draw(ht, merge_legend = TRUE)))

# B: correlograms within each compartment, on its subset markers only (centred within the compartment)
compartments <- list(B = list(types = c("B_naive", "B_mem"), genes = c("B naive", "B memory")),
                     Mono = list(types = c("Mono_CD14", "Mono_CD16"), genes = c("Mono CD14", "Mono CD16")),
                     T = list(types = c("T_naive", "T_mix", "T_mem_CD4", "T_mem_CD8"), genes = c("T naive", "T memory")))
comp_cor <- function(cp, legend) {
  idx <- which(grp_info$cell_type %in% cp$types)
  idx <- idx[order(factor(grp_info$cell_type[idx], levels = cp$types),
                   factor(grp_info$exposure_group[idx], levels = grp_levels), grp_info$batch[idx])]
  info <- grp_info[idx, ]
  x <- mk_log[names(mk_lineage)[mk_lineage %in% cp$genes], idx, drop = FALSE]
  anno <- function(which) HeatmapAnnotation(Cell_Type = info$cell_type, Condition = info$exposure_group,
                                            Batch = info$batch, which = which, show_legend = FALSE,
                                            show_annotation_name = which == "column",
                                            annotation_name_side = ifelse(which == "column", "left", "bottom"),
                                            col = list(Cell_Type = cell_type_colors, Condition = exposure_colors,
                                                       Batch = batch_colors))
  split <- factor(info$cell_type, levels = cp$types)
  ht <- Heatmap(cor(x - rowMeans(x)), name = "Pearson r", col = colorRamp2(c(-1, 0, 1), c("#2166AC", "white", "#B2182B")),
                cluster_rows = FALSE, cluster_columns = FALSE, show_row_names = FALSE, show_column_names = FALSE,
                row_split = split, column_split = split, row_title_rot = 0,
                row_gap = unit(0.5, "mm"), column_gap = unit(0.5, "mm"), show_heatmap_legend = legend,
                top_annotation = anno("column"), left_annotation = anno("row"), use_raster = TRUE)
  patchwork::wrap_elements(full = grid::grid.grabExpr(draw(ht)))
}
pB_all <- patchwork::wrap_plots(patchwork::wrap_plots(comp_cor(compartments$B, FALSE), comp_cor(compartments$Mono, FALSE), ncol = 2),
                                comp_cor(compartments$T, TRUE), ncol = 1, heights = c(1, 1.6))
pB <- patchwork::wrap_elements(full = patchwork::patchworkGrob(pB_all))
fig_mk <- patchwork::wrap_plots(pA, pB, ncol = 1, heights = c(1, 1.4)) +
  patchwork::plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 16))
ggsave(file.path(repo_dir, "figures/response_figure_7_marker_exposure.pdf"), fig_mk, width = 14, height = 30, useDingbats = FALSE)
ggsave(file.path(repo_dir, "figures/response_figure_7_marker_exposure.png"), fig_mk, width = 14, height = 30, dpi = 300, bg = "white")
