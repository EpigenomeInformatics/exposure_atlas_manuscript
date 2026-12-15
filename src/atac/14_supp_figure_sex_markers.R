#!/usr/bin/env Rscript

#####################################################################
# 14_supp_figure_sex_markers.R
# Supplementary Figure 2: molecular sex inference and canonical marker profiles per batch and exposure group
#
# in:  figures/sex_prediction_metrics.csv       (01_v2_quality_control.R)
#      figures/marker_activity_per_sample.csv   (01_v3_marker_batch.R)
# out: figures/supplementary_figure_2_sex_markers.pdf / .png
#####################################################################
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(ComplexHeatmap)
  library(circlize)
})

repo_dir <- "/scratch/icbb/igunduz/irem_github/exposure_atlas_manuscript"
fig_dir  <- file.path(repo_dir, "figures")

cohort_labels <- c(C19 = "COVID-19", HIV = "HIV", Influenza = "Influenza", OP = "OP")
cell_type_colors <- c("B_mem" = "#AE017E", "B_naive" = "#F768A1", "DC" = "#67000D", "Mono_CD14" = "#FE9929",
                      "Mono_CD16" = "#CC4C02", "NK_CD16" = "#A65628", "Plasma" = "#A106BD", "T_mait" = "#41B6C4",
                      "T_mem_CD4" = "#4292c6", "T_mem_CD8" = "#0074cc", "T_mix" = "#888FB5", "T_naive" = "#C7E9B4")
exposure_colors <- c("C19_ctrl" = "#4F619D", "C19_mild" = "#8FBC8F", "C19_mod" = "#2C948F", "C19_sev" = "#006400",
                     "HIV_ctrl" = "#4F619D", "HIV_acu" = "#893368", "HIV_chr" = "#825CA3",
                     "Influenza_ctrl" = "#4F619D", "Influenza_d3" = "#FFD34E", "Influenza_d6" = "#EBB332",
                     "Influenza_d30" = "#E1861A", "OP_low" = "#BADBF4", "OP_med" = "#94A9D3", "OP_high" = "#16528A")
theme_paper <- theme_classic(base_size = 14) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
        axis.text = element_text(colour = "black"), panel.border = element_rect(colour = "black", fill = NA))

# A: molecular sex; LDA refit as in 01_v2 (trained where recorded sex agrees with the XIST call)
sex <- read.csv(file.path(fig_dir, "sex_prediction_metrics.csv"), stringsAsFactors = FALSE)
half_min_nonzero <- function(x) min(x[x > 0], na.rm = TRUE) / 2
sex$log_chrY <- log10(sex$chrY_frac + half_min_nonzero(sex$chrY_frac))
sex$log_xist <- log10(sex$xist_frac + half_min_nonzero(sex$xist_frac))
train <- subset(sex, !is.na(Sex) & Sex == Sex_by_xist)
train$Sex <- factor(train$Sex, levels = c("Female", "Male"))
lda_fit <- MASS::lda(Sex ~ log_chrY + log_xist, data = train, prior = c(Female = 0.5, Male = 0.5))
sex_grid <- expand.grid(log_chrY = seq(min(sex$log_chrY), max(sex$log_chrY), length.out = 200),
                        log_xist = seq(min(sex$log_xist), max(sex$log_xist), length.out = 200))
sex_grid$p_male <- predict(lda_fit, newdata = sex_grid)$posterior[, "Male"]
sex$Recorded <- ifelse(is.na(sex$Sex), "not recorded", sex$Sex)
sex$cohort <- factor(cohort_labels[sex$exposure_type], levels = cohort_labels)

pA <- ggplot(sex, aes(x = log_chrY, y = log_xist)) +
  geom_contour(data = sex_grid, aes(z = p_male), breaks = 0.5, colour = "grey35", linetype = "dashed", linewidth = 0.5) +
  geom_point(aes(colour = Sex_predicted, shape = Recorded), size = 2.8, alpha = 0.9) +
  facet_wrap(~ cohort, nrow = 1) +
  scale_colour_manual(values = c(Female = "#E64B35", Male = "#3C5488"), name = "Inferred sex") +
  scale_shape_manual(values = c(Female = 17, Male = 15, `not recorded` = 1), name = "Recorded sex") +
  labs(x = expression(log[10] ~ "chrY fragment fraction"), y = expression(log[10] ~ "XIST accessibility fraction")) +
  theme_paper

# B: mean marker gene score per cell type, exposure group and batch, z-scored per gene
mk <- read.csv(file.path(fig_dir, "marker_activity_per_sample.csv"), stringsAsFactors = FALSE, check.names = FALSE)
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
mk_lineage <- mk_lineage[names(mk_lineage) %in% colnames(mk)]
ct_levels  <- sort(unique(mk$cell_type))
grp_levels <- union(names(exposure_colors), unique(mk$exposure_group))

col_info <- mk %>%
  dplyr::distinct(cell_type, exposure_group, batch) %>%
  dplyr::arrange(factor(cell_type, levels = ct_levels), factor(exposure_group, levels = grp_levels), batch)
col_key <- paste(col_info$cell_type, col_info$exposure_group, col_info$batch, sep = "__")
row_key <- paste(mk$cell_type, mk$exposure_group, mk$batch, sep = "__")
mk_mat <- sapply(col_key, function(k) colMeans(mk[row_key == k, names(mk_lineage), drop = FALSE]))
mk_z <- t(scale(t(mk_mat)))
batches <- sort(unique(col_info$batch))
batch_colors <- setNames(grey.colors(length(batches), start = 0.15, end = 0.9), batches)
gs_pal <- ArchR::paletteContinuous(set = "solarExtra")

ht <- Heatmap(mk_z, name = "z-score", col = colorRamp2(seq(-2, 2, length.out = length(gs_pal)), gs_pal),
              cluster_rows = FALSE, cluster_columns = FALSE, show_column_names = FALSE,
              row_split = factor(mk_lineage, levels = unique(mk_lineage)), row_title_rot = 0,
              row_title_gp = gpar(fontsize = 12), row_names_side = "left", row_names_gp = gpar(fontsize = 10),
              column_split = factor(col_info$cell_type, levels = ct_levels), column_title = NULL,
              column_gap = unit(1, "mm"),
              top_annotation = HeatmapAnnotation(`Cell type` = col_info$cell_type,
                                                 `Exposure group` = col_info$exposure_group,
                                                 Batch = col_info$batch,
                                                 col = list(`Cell type` = cell_type_colors,
                                                            `Exposure group` = exposure_colors,
                                                            Batch = batch_colors),
                                                 annotation_legend_param = list(`Exposure group` = list(
                                                   at = intersect(grp_levels, col_info$exposure_group))),
                                                 annotation_name_side = "left",
                                                 annotation_name_gp = gpar(fontsize = 11)))
pB <- patchwork::wrap_elements(full = grid::grid.grabExpr(draw(ht, merge_legend = TRUE)))

# C: correlograms within each compartment, on its subset markers only (centred within the compartment)
compartments <- list(B = list(types = c("B_naive", "B_mem"), genes = c("B naive", "B memory")),
                     Mono = list(types = c("Mono_CD14", "Mono_CD16"), genes = c("Mono CD14", "Mono CD16")),
                     T = list(types = c("T_naive", "T_mix", "T_mem_CD4", "T_mem_CD8"), genes = c("T naive", "T memory")))
comp_cor <- function(cp, legend) {
  info <- mk[mk$cell_type %in% cp$types, ]
  info <- info[order(factor(info$cell_type, levels = cp$types), factor(info$exposure_group, levels = grp_levels), info$batch), ]
  x <- t(as.matrix(info[, names(mk_lineage)[mk_lineage %in% cp$genes]]))
  anno <- function(which) HeatmapAnnotation(`Cell type` = info$cell_type, `Exposure group` = info$exposure_group,
                                            Batch = info$batch, which = which, show_legend = FALSE,
                                            show_annotation_name = which == "column",
                                            annotation_name_side = ifelse(which == "column", "left", "bottom"),
                                            annotation_name_gp = gpar(fontsize = 11),
                                            col = list(`Cell type` = cell_type_colors, `Exposure group` = exposure_colors,
                                                       Batch = batch_colors))
  split <- factor(info$cell_type, levels = cp$types)
  ht <- Heatmap(cor(x - rowMeans(x)), name = "Pearson r", col = colorRamp2(c(-1, 0, 1), c("#2166AC", "white", "#B2182B")),
                cluster_rows = FALSE, cluster_columns = FALSE, show_row_names = FALSE, show_column_names = FALSE,
                row_split = split, column_split = split, row_title_rot = 0,
                row_title_gp = gpar(fontsize = 11), column_title_gp = gpar(fontsize = 11),
                row_gap = unit(0.5, "mm"), column_gap = unit(0.5, "mm"), show_heatmap_legend = legend,
                top_annotation = anno("column"), left_annotation = anno("row"), use_raster = TRUE)
  patchwork::wrap_elements(full = grid::grid.grabExpr(draw(ht)))
}
pC_all <- patchwork::wrap_plots(patchwork::wrap_plots(comp_cor(compartments$B, FALSE), comp_cor(compartments$Mono, FALSE), ncol = 2),
                                comp_cor(compartments$T, TRUE), ncol = 1, heights = c(1, 1.6))
pC <- patchwork::wrap_elements(full = patchwork::patchworkGrob(pC_all))

fig <- patchwork::wrap_plots(pA, pB, pC, ncol = 1, heights = c(0.55, 1, 1.4)) +
  patchwork::plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 18))
ggsave(file.path(fig_dir, "supplementary_figure_2_sex_markers.pdf"), fig, width = 14, height = 32, useDingbats = FALSE)
ggsave(file.path(fig_dir, "supplementary_figure_2_sex_markers.png"), fig, width = 14, height = 32, dpi = 300, bg = "white")
