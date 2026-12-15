#!/usr/bin/env Rscript

#####################################################################
# 10_zdiff.R
# created on 07-05-2025 by Irem Gunduz
# Z-score difference between T-cell subsets using mTFR and cVAR
#####################################################################

get_groupname <- function(x) {
  return(unlist(strsplit(x, split = "_"))[1])
}
source("/icbb/projects/igunduz/exposure_atlas_manuscript/src/utils/mtfr_plots_helpers.R")

cell_type_colors <- c(
  # "Other-cell" = "#CCCCCC",
  "Monocyte" = "#CC4C02",
  "Th-Naive" = "#C7E9B4",
  "Tc-Naive" = "#888FB5",
  "Th-Mem" = "#41B6C4",
  "Tc-Mem" = "#4292C6",
  "NK-cell" = "#A65628",
  "B-cell" = "#AE017E"
)

## Load Libraries
set.seed(42)
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(methylTFR)
  library(muLogR)
  library(gplots)
  library(muRtools)
  library(ComplexHeatmap)
  library(factoextra)
  library(ggfortify)
  library(ArchR)
  library(chromVAR)
})
addArchRThreads(threads = 30)

# Set the paths
plot_dir <- "/scratch/icbb/igunduz/irem_github/exposure_atlas_manuscript/figures/"
# plot_dir <- "/icbb/projects/igunduz/Figure_4_040425"
if (!dir.exists(plot_dir)) dir.create(plot_dir)
motifset <- "jaspar2020_distal"
sannot_dir <- "/scratch/icbb/igunduz/irem_github/exposure_atlas_manuscript/sample_annots/"

#####################################################################################
# Differential analysis for T-cell subsets using full-pseudobulks
#####################################################################################
# mTFR differential tests are saved; rerun only when missing
if (!file.exists(file.path(sannot_dir, "diff_res_TC_two.sided.rds"))) {
mtfr_dir <- "/icbb/projects/igunduz/mTFR_bias_fix_v3/all_pseudobulks_310824/jaspar2020_distal/"
result <- list.files(mtfr_dir, pattern = "deviations.RDS", full.names = TRUE)

# Loop through combinations and read the data
mtfr_devs <- list()
for (x in seq_along(result)) {
  path <- result[x]
  cur_dev <- readRDS(path)
  cur_dev <- methylTFR::deviations(cur_dev)
  mtfr_devs[[x]] <- as.matrix(cur_dev)
}
mtfr_devs <- do.call(base::cbind, mtfr_devs)
# tdf <- as.data.frame(t(mtfr_devs))
full_groups <- sub(".bedGraph", "", unlist(lapply(FUN = get_groupname, X = colnames(mtfr_devs))))
# tdf$cell_type <- groups

# Subset the data for Th-naive and Th-mem groups
deviations_matrix <- mtfr_devs[, full_groups %in% c("Th-Naive", "Th-Mem")]
groups <- sub(".bedGraph", "", unlist(lapply(FUN = get_groupname, X = colnames(deviations_matrix))))

# Run the differential deviation test
th_result <- differential_deviation_test(
  deviations = deviations_matrix,
  groups = groups,
  alternative = "two.sided",
  parametric = TRUE,
  padjMethod = "BH"
)
saveRDS(th_result, file.path(sannot_dir, "diff_res_TH_two.sided.rds"))

# Do the same for Tc-Naive and Tc-Mem groups
deviations_matrix <- mtfr_devs[, full_groups %in% c("Tc-Naive", "Tc-Mem")]
groups <- sub(".bedGraph", "", unlist(lapply(FUN = get_groupname, X = colnames(deviations_matrix))))

# Run the differential deviation test
tc_result <- differential_deviation_test(
  deviations = deviations_matrix,
  groups = groups,
  alternative = "two.sided",
  parametric = TRUE,
  padjMethod = "BH"
)
saveRDS(tc_result, file.path(sannot_dir, "diff_res_TC_two.sided.rds"))
}

######################################################################################
# Compute z-diff for Th-Naive and Th-Mem, and Tc-Naive and Tc-Mem
######################################################################################

mtfr_dir <- "/icbb/projects/igunduz/mTFR_bias_fix_v3/mTFR_310824/jaspar2020_distal/"
result <- list.files(mtfr_dir, pattern = "deviations.RDS", full.names = TRUE)
# Loop through combinations and read the data
mtfr_devs <- list()
for (x in seq_along(result)) {
  path <- result[x]
  cur_dev <- readRDS(path)
  cur_dev <- methylTFR::deviations(cur_dev)
  mtfr_devs[[x]] <- as.matrix(cur_dev)
}
mtfr_devs <- do.call(base::cbind, mtfr_devs)
mtfr_devs <- methylTFR:::computeRowZScore(mtfr_devs)
tdf <- as.data.frame(t(mtfr_devs))

# Get the group names
groups <- unlist(lapply(FUN = get_groupname, X = colnames(mtfr_devs)))
groups <- sub(".bedGraph", "", groups)
tdf$cell_type <- groups

# Select Th-Naive and Th-Mem cells
tdf <- tdf %>% filter(cell_type %in% c("Th-Naive", "Th-Mem"))

# Convert tdf to row as motifs, columns as samples
tdf_transposed <- t(as.matrix(tdf[, -ncol(tdf)]))
tdf_transposed <- as.data.frame(tdf_transposed)

# Get the cell type groups
groups <- ifelse(grepl("Th-Naive", colnames(tdf_transposed)), "Th-Naive",
  ifelse(grepl("Th-Mem", colnames(tdf_transposed)), "Th-Mem", NA)
)


diff_res <- readRDS(file.path(sannot_dir, "diff_res_TH_two.sided.rds"))
diff_res$isDiff <- ifelse(diff_res$p_value_adjusted < 0.05, "Diff", "NotDiff")
# saveRDS(diff_res, file.path(plot_dir, "diff_res_TH_two.sided.rds"))

group_diff <- tdf_transposed[, groups == "Th-Naive"] - tdf_transposed[, groups == "Th-Mem"]
diff_df <- data.frame(diff = group_diff)
rownames(diff_df) <- rownames(tdf_transposed)
saveRDS(diff_df, file.path(sannot_dir, "group_diff_thmem_mtfr.rds"))

# Do the same for Tc-Naive and Tc-Mem cells
tdf <- as.data.frame(t(mtfr_devs))
groups <- sub(".bedGraph", "", unlist(lapply(FUN = get_groupname, X = colnames(mtfr_devs))))
tdf$cell_type <- groups
tdf <- tdf %>% filter(cell_type %in% c("Tc-Naive", "Tc-Mem"))

# Convert tdf to row as motifs, columns as samples
tdf_transposed <- t(as.matrix(tdf[, -ncol(tdf)]))
tdf_transposed <- as.data.frame(tdf_transposed)

# Get the cell type groups
groups <- ifelse(grepl("Tc-Naive", colnames(tdf_transposed)), "Tc-Naive",
  ifelse(grepl("Tc-Mem", colnames(tdf_transposed)), "Tc-Mem", NA)
)

diff_res <- readRDS(file.path(sannot_dir, "diff_res_TC_two.sided.rds"))
diff_res$isDiff <- ifelse(diff_res$p_value_adjusted < 0.05, "Diff", "NotDiff")
group_diff <- tdf_transposed[, groups == "Tc-Naive"] - tdf_transposed[, groups == "Tc-Mem"]
diff_df <- data.frame(diff = group_diff)
rownames(diff_df) <- rownames(tdf_transposed)
saveRDS(diff_df, file.path(sannot_dir, "group_diff_tcmem_mtfr.rds"))

#####################################################################
# Compute chromVAR Z-scores
#####################################################################

# Load archr project
outputDir <- "/icbb/projects/igunduz/archr_300824/icbb/projects/igunduz/archr_project_011023"
source("/scratch/icbb/igunduz/irem_github/exposure_atlas_manuscript/utils/archr_utils.R")
project <- loadArchRProjectForce(outputDir)
# annot_acc <- readRDS("/icbb/projects/igunduz/DARPA_analysis/artemis_031023/cell_matching/annot_acc_cellType.rds")
annot_acc <- readRDS("/icbb/projects/igunduz/DARPA_analysis/artemis_031023/cell_matching/annot_acc_nearest_meth_for_acc.rds")
cohort_of <- setNames(as.character(project$sample_exposure_type), project$cellNames)

# Subset the cells
idxSample <- BiocGenerics::which(project$cellNames %in% rownames(annot_acc))
cellsSample <- project$cellNames[idxSample]
project <- project[cellsSample, ]

# Subset T-cells
idxSample <- BiocGenerics::which(project$ClusterCellTypes %in% c("T_mem_CD4", "T_mem_CD8", "T_naive"))
cellsSample <- project$cellNames[idxSample]
project <- project[cellsSample, ]

# Get the chromVAR matrix
pseudo_chrom <- getMatrixFromProject(project, "jaspar2020Matrix")
z_scores <- assays(pseudo_chrom)$z
cell_types <- colData(pseudo_chrom)$cell_types
unique_cell_types <- unique(cell_types)
group_summary <- sapply(unique_cell_types, function(ct) {
  mean_z_scores <- rowMeans(z_scores[, cell_types == ct], na.rm = TRUE)
  return(mean_z_scores)
})
group_summary_df <- as.data.frame(group_summary)


# Compute the rowMean Z-score per group difference for T_mem_CD4 and T_naive
naive_means <- group_summary_df[rownames(diff_df), "T_naive"]
mem_means <- group_summary_df[rownames(diff_df), "T_mem_CD4"]
mem8_means <- group_summary_df[rownames(diff_df), "T_mem_CD8"]

# Group difference for T_mem_CD4 and T_naive
group_diff <- naive_means - mem_means
group_diff <- as.data.frame(group_diff)
rownames(group_diff) <- rownames(diff_df)
saveRDS(group_diff, file.path(sannot_dir, "group_diff_cd4tmem_cvar.rds"))

# Group difference for T_mem_CD8 and T_naive
group_diff <- naive_means - mem8_means
group_diff <- as.data.frame(group_diff)
rownames(group_diff) <- rownames(diff_df)
saveRDS(group_diff, file.path(sannot_dir, "group_diff_cd8tmem_cvar.rds"))

# Convert the pseudo_chrom summarized experiment object into chromvar object
dev <- assays(pseudo_chrom)$deviations
rownames(pseudo_chrom) <- rownames(z_scores) <- rownames(dev) <- NULL

# Convert the zmat to a SummarizedExperiment
se <- SummarizedExperiment(
  assays = list(z = z_scores, deviations = dev),
  colData = colData(pseudo_chrom), rowData = rowData(pseudo_chrom)
)

chromvar_devs <- as(se, "chromVARDeviations")
rownames(chromvar_devs) <- rowData(pseudo_chrom)$name

# Subset CD4 and naive cells
idxSample <- BiocGenerics::which(colData(chromvar_devs)$cell_types %in% c("T_mem_CD4", "T_naive"))
cellsSample <- chromvar_devs[, idxSample]

# Run differential analysis
diff_acc <- differentialDeviations(cellsSample, "cell_types", "two.sided")
diff_acc$isDiff <- ifelse(diff_acc$p_value_adjusted < 0.05, "Diff", "NotDiff")
saveRDS(diff_acc, file.path(sannot_dir, "diff_res_cd4tmem_cvar.rds"))

# Subset CD8 and naive cells
idxSample <- BiocGenerics::which(colData(chromvar_devs)$cell_types %in% c("T_mem_CD8", "T_naive"))
cellsSample <- chromvar_devs[, idxSample]

# Run differential analysis
diff_acc <- differentialDeviations(cellsSample, "cell_types", "two.sided")
diff_acc$isDiff <- ifelse(diff_acc$p_value_adjusted < 0.05, "Diff", "NotDiff")
saveRDS(diff_acc, file.path(sannot_dir, "diff_res_cd8tmem_cvar.rds"))

#####################################################################
# Plot z-difference combined with differential analysis for CD4+ cells
#####################################################################

# Load the data
group_diff_cd4 <- readRDS(file.path(sannot_dir, "group_diff_cd4tmem_cvar.rds"))
group_diff_thmem <- readRDS(file.path(sannot_dir, "group_diff_thmem_mtfr.rds"))
diff_res_cd4 <- readRDS(file.path(sannot_dir, "diff_res_cd4tmem_cvar.rds"))
diff_res_thmem <- readRDS(file.path(sannot_dir, "diff_res_TH_two.sided.rds"))
rownames(diff_res_thmem) <- diff_res_thmem$motifs

# Combine the data for CD4+ cells
combined_cd4 <- data.frame(
  cVAR_diff = group_diff_cd4$group_diff,
  mTFR_diff = group_diff_thmem$diff,
  chromVAR_padj = diff_res_cd4[rownames(group_diff_cd4), ]$p_value_adjusted,
  mTFR_padj = diff_res_thmem[rownames(group_diff_thmem), ]$p_value_adjusted,
  motifs = rownames(group_diff_cd4)
)


combined_cd4 <- combined_cd4 %>%
  mutate(color = case_when(
    abs(mTFR_diff) > 0.5 & mTFR_padj < 0.05 & abs(cVAR_diff) > 0.5 & chromVAR_padj < 0.05 ~ "BothDiff",
    abs(mTFR_diff) > 0.5 & mTFR_padj < 0.05 ~ "mTFRDiff",
    abs(cVAR_diff) > 0.5 & chromVAR_padj < 0.05 ~ "cVARDiff",
    TRUE ~ "NotDiff"
  ))

# Calculate the correlation between cVAR_diff and mTFR_diff
correlation_score <- cor(combined_cd4$cVAR_diff, combined_cd4$mTFR_diff, method = "pearson")
# -0.2813568

# Add a new column that contains the names of motifs to be annotated based on significance
combined_cd4 <- combined_cd4 %>%
  mutate(motif_label = if_else(
    (abs(mTFR_diff) > 0.5 & mTFR_padj < 0.01) |
      (abs(cVAR_diff) > 0.5 & chromVAR_padj < 0.01),
    true = motifs,
    false = NA_character_
  ))

# Plot CD4+ cells with dashed lines at x=0 and y=0, and add correlation score
p_cd4 <- ggplot(combined_cd4, aes(x = cVAR_diff, y = mTFR_diff, color = color)) +
  geom_point(size = 2, alpha = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
  scale_color_manual(values = c(
    "BothDiff" = "red", "mTFRDiff" = "blue",
    "cVARDiff" = "purple", "NotDiff" = "skyblue"
  )) +
  labs(
    x = "cVAR Z-score difference", y = "mTFR Z-score difference",
    title = "CD4 T Memory Cells (T_mem_CD4 vs Th-Mem)"
  ) +
  theme_classic(base_size = 16) + # Increase base text size
  annotate("text",
    x = 1.8, y = 1.8, # Adjusted to the top-right corner
    label = paste("Correlation: ", round(correlation_score, 2)),
    size = 6, hjust = 1
  ) + # Increase annotation text size
  xlim(-2, 2) + # Set x-axis limits
  ylim(-2, 2) + # Set y-axis limits
  geom_text(aes(label = motif_label),
    size = 5, vjust = 1.5, hjust = 0.5, check_overlap = TRUE
  ) # Increase motif label text size

# Save the plot as PDF
pdf_file <- file.path(plot_dir, "scatter_plot_cd4tmem_vs_thmem_diffs_with_motifs.pdf")
ggsave(pdf_file, plot = p_cd4, width = 8, height = 6)

#####################################################################
# Do the same for CD8+ cells
#####################################################################

# Load the data
group_diff_cd8 <- readRDS(file.path(sannot_dir, "group_diff_cd8tmem_cvar.rds"))
group_diff_tc <- readRDS(file.path(sannot_dir, "group_diff_tcmem_mtfr.rds"))
diff_res_cd8 <- readRDS(file.path(sannot_dir, "diff_res_cd8tmem_cvar.rds"))
diff_res_tc <- readRDS(file.path(sannot_dir, "diff_res_TC_two.sided.rds"))
rownames(diff_res_tc) <- diff_res_tc$motifs

# Combine the data for CD8+ cells
combined_cd8 <- data.frame(
  cVAR_diff = group_diff_cd8$group_diff,
  mTFR_diff = group_diff_tc$diff,
  chromVAR_padj = diff_res_cd8[rownames(group_diff_cd8), ]$p_value_adjusted,
  mTFR_padj = diff_res_tc[rownames(group_diff_tc), ]$p_value_adjusted,
  motifs = rownames(group_diff_cd8)
)

combined_cd8 <- combined_cd8 %>%
  mutate(color = case_when(
    abs(mTFR_diff) > 0.5 & mTFR_padj < 0.05 & abs(cVAR_diff) > 0.5 & chromVAR_padj < 0.05 ~ "BothDiff",
    abs(mTFR_diff) > 0.5 & mTFR_padj < 0.05 ~ "mTFRDiff",
    abs(cVAR_diff) > 0.5 & chromVAR_padj < 0.05 ~ "cVARDiff",
    TRUE ~ "NotDiff"
  ))

# Calculate the correlation between cVAR_diff and mTFR_diff
correlation_score <- cor(combined_cd8$cVAR_diff, combined_cd8$mTFR_diff, method = "pearson")
#-0.242243

# Add a new column that contains the names of motifs to be annotated based on significance
combined_cd8 <- combined_cd8 %>%
  mutate(motif_label = if_else(
    (abs(mTFR_diff) > 0.5 & mTFR_padj < 0.05) |
      (abs(cVAR_diff) > 0.5 & chromVAR_padj < 0.05),
    true = motifs,
    false = NA_character_
  ))

# Plot CD8+ cells with dashed lines at x=0 and y=0, and add correlation score
p_cd8 <- ggplot(combined_cd8, aes(x = cVAR_diff, y = mTFR_diff, color = color)) +
  geom_point(size = 2, alpha = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
  scale_color_manual(values = c(
    "BothDiff" = "red", "mTFRDiff" = "blue",
    "cVARDiff" = "purple", "NotDiff" = "skyblue"
  )) +
  labs(
    x = "cVAR Z-score difference", y = "mTFR Z-score difference",
    title = "CD8 T Memory Cells (T_mem_CD8 vs Tc-Mem)"
  ) +
  theme_classic(base_size = 16) + # Increase base text size
  annotate("text",
    x = 1.8, y = 1.8, # Adjusted to the top-right corner
    label = paste("Correlation: ", round(correlation_score, 2)),
    size = 6, hjust = 1
  ) + # Increase annotation text size
  xlim(-2, 2) + # Set x-axis limits
  ylim(-2, 2) + # Set y-axis limits
  geom_text(aes(label = motif_label),
    size = 5, vjust = 1.5, hjust = 0.5, check_overlap = TRUE
  ) # Increase motif label text sizee

# Save the plot as PDF
pdf_file <- file.path(plot_dir, "scatter_plot_cd8tmem_vs_tcmem_diffs_with_motifs.pdf")
ggsave(pdf_file, plot = p_cd8, width = 8, height = 6)

#####################################################################
# Paired Wilcoxon across motifs: memory vs naive mTFR (Figure 4D)
#####################################################################
# stored diff is naive - memory, so memory - naive = -diff
mem_vs_naive <- dplyr::bind_rows(lapply(c(CD4 = "thmem", CD8 = "tcmem"), function(s) {
  f <- file.path(sannot_dir, paste0("group_diff_", s, "_mtfr.rds"))
  d <- readRDS(f)
  mem_minus_naive <- -d$diff[is.finite(d$diff)]
  wt <- wilcox.test(mem_minus_naive, mu = 0, exact = FALSE)
  data.frame(n_motifs = length(mem_minus_naive),
             median_mem_minus_naive = median(mem_minus_naive),
             n_mem_lower = sum(mem_minus_naive < 0),
             V = unname(wt$statistic), p_value = wt$p.value)
}), .id = "lineage")

write.csv(mem_vs_naive, file.path(plot_dir, "mtfr_memory_vs_naive_paired_wilcox.csv"), row.names = FALSE)

#####################################################################
# Cross-modality concordance and high-concordance sensitivity (R3)
#####################################################################
# methylation label expected for each accessibility T-cell type, and the reverse
meth_match <- list(T_naive = c("Th-Naive", "Tc-Naive"), T_mem_CD4 = "Th-Mem", T_mem_CD8 = "Tc-Mem")
acc_match <- c("Th-Naive" = "T_naive", "Tc-Naive" = "T_naive", "Th-Mem" = "T_mem_CD4", "Tc-Mem" = "T_mem_CD8")
annot_meth <- readRDS("/icbb/projects/igunduz/DARPA_analysis/artemis_031023/cell_matching/annot_meth_nearest_acc_for_meth.rds")

acc_t <- annot_acc[annot_acc$class %in% names(meth_match), ]
acc_t$concordant <- mapply(function(a, m) m %in% meth_match[[a]], as.character(acc_t$class), as.character(acc_t$mapped_cell_class))
acc_t$cohort <- cohort_of[rownames(acc_t)]
meth_t <- annot_meth[annot_meth$class %in% names(acc_match), ]
meth_t$concordant <- as.character(meth_t$mapped_cell_class) == acc_match[as.character(meth_t$class)]
meth_t$cohort <- cohort_of[meth_t$mapped_cell]

summ_conc <- function(d, direction) {
  d$population <- as.character(d$class)
  by_cohort <- d %>%
    dplyr::group_by(population, cohort) %>%
    dplyr::summarise(n_cells = dplyr::n(), frac_concordant = mean(concordant), .groups = "drop")
  all_cohorts <- d %>%
    dplyr::group_by(population) %>%
    dplyr::summarise(cohort = "All", n_cells = dplyr::n(), frac_concordant = mean(concordant), .groups = "drop")
  dplyr::bind_rows(by_cohort, all_cohorts) %>% dplyr::mutate(direction = direction)
}
conc <- dplyr::bind_rows(summ_conc(acc_t, "accessibility cell -> nearest methylation cell"),
                         summ_conc(meth_t, "methylation cell -> nearest accessibility cell"))
write.csv(conc, file.path(plot_dir, "crossmodal_tcell_concordance.csv"), row.names = FALSE)

# Figure 4D chromVAR differences recomputed on concordant accessibility cells only
motif_names <- rowData(pseudo_chrom)$name
hc <- colnames(pseudo_chrom) %in% rownames(acc_t)[acc_t$concordant]
hc_means <- sapply(c("T_naive", "T_mem_CD4", "T_mem_CD8"), function(ct) {
  rowMeans(z_scores[, cell_types == ct & hc, drop = FALSE], na.rm = TRUE)
})
rownames(hc_means) <- motif_names
hc_diffs <- dplyr::bind_rows(lapply(c(CD4 = "T_mem_CD4", CD8 = "T_mem_CD8"), function(mem) {
  full <- readRDS(file.path(sannot_dir, paste0("group_diff_", tolower(sub("T_mem_", "", mem)), "tmem_cvar.rds")))
  data.frame(motif = rownames(full), diff_all = full$group_diff,
             diff_concordant = hc_means[rownames(full), "T_naive"] - hc_means[rownames(full), mem],
             n_naive = sum(cell_types == "T_naive" & hc), n_memory = sum(cell_types == mem & hc))
}), .id = "lineage")
write.csv(hc_diffs, file.path(plot_dir, "crossmodal_highconcordance_motif_diffs.csv"), row.names = FALSE)
hc_summary <- hc_diffs %>%
  dplyr::group_by(lineage) %>%
  dplyr::summarise(n_motifs = dplyr::n(), n_naive = dplyr::first(n_naive), n_memory = dplyr::first(n_memory),
                   pearson_r = cor(diff_all, diff_concordant, use = "complete.obs"),
                   sign_agreement = mean(sign(diff_all) == sign(diff_concordant), na.rm = TRUE), .groups = "drop")
write.csv(hc_summary, file.path(plot_dir, "crossmodal_highconcordance_summary.csv"), row.names = FALSE)

# T-cell confusion matrices: label of each cell vs label of its nearest cell in the other modality
conf_tab <- function(d, direction) {
  as.data.frame(table(from = as.character(d$class), to = as.character(d$mapped_cell_class))) %>%
    dplyr::group_by(from) %>%
    dplyr::mutate(frac = Freq / sum(Freq)) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(direction = direction)
}
conf <- dplyr::bind_rows(conf_tab(acc_t, "accessibility cell -> nearest methylation cell"),
                         conf_tab(meth_t, "methylation cell -> nearest accessibility cell"))
write.csv(dplyr::rename(conf, n_cells = Freq), file.path(plot_dir, "crossmodal_tcell_confusion.csv"), row.names = FALSE)

# Figure 4A style: Reds contingency heatmaps with cell-type colour bars
cell_type_colors_atac <- c("B_mem" = "#AE017E", "B_naive" = "#F768A1", "DC" = "#67000D", "Mono_CD14" = "#FE9929",
                           "Mono_CD16" = "#CC4C02", "NK_CD16" = "#A65628", "Plasma" = "#A106BD", "T_mait" = "#41B6C4",
                           "T_mem_CD4" = "#4292c6", "T_mem_CD8" = "#0074cc", "T_mix" = "#888FB5", "T_naive" = "#C7E9B4")
cell_type_colors_meth <- c(cell_type_colors, "Other-cell" = "#CCCCCC")
cs_reds <- circlize::colorRamp2(seq(0, 1, length.out = 9), colpal.cont(9, "cb.Reds"))
conf_heatmap <- function(d, row_cols, col_cols, row_ttl, col_ttl) {
  m <- xtabs(frac ~ from + to, data = d)
  m <- unclass(m)[intersect(names(row_cols), rownames(m)), intersect(names(col_cols), colnames(m)), drop = FALSE]
  ht <- Heatmap(m, name = "Cells", col = cs_reds, cluster_rows = FALSE, cluster_columns = FALSE,
                row_title = row_ttl, column_title = col_ttl, column_title_side = "bottom",
                row_names_side = "left", column_names_rot = 45, rect_gp = gpar(col = "white"),
                heatmap_legend_param = list(at = c(0, 0.5, 1), labels = c("0%", "50%", "100%")),
                cell_fun = function(j, i, x, y, w, h, fill) {
                  if (m[i, j] >= 0.01) grid.text(paste0(round(100 * m[i, j]), "%"), x, y, gp = gpar(fontsize = 9))
                },
                left_annotation = rowAnnotation(class = rownames(m), col = list(class = row_cols[rownames(m)]),
                                                show_annotation_name = FALSE, show_legend = FALSE),
                top_annotation = HeatmapAnnotation(class = colnames(m), col = list(class = col_cols[colnames(m)]),
                                                   show_annotation_name = FALSE, show_legend = FALSE))
  patchwork::wrap_elements(full = grid::grid.grabExpr(draw(ht)))
}
pA_conc <- conf_heatmap(dplyr::filter(conf, grepl("^accessibility", direction)),
                        cell_type_colors_atac, cell_type_colors_meth,
                        "Accessibility cell type", "Label of nearest methylation cell (FACS-sorted)")
pB_conc <- conf_heatmap(dplyr::filter(conf, grepl("^methylation", direction)),
                        cell_type_colors_meth, cell_type_colors_atac,
                        "Methylation cell type (FACS-sorted)", "Label of nearest accessibility cell")

# Figure 4D style: one point per motif, coloured by chromVAR naive vs memory test
cvar_padj <- dplyr::bind_rows(lapply(c(CD4 = "cd4", CD8 = "cd8"), function(s) {
  d <- readRDS(file.path(sannot_dir, paste0("diff_res_", s, "tmem_cvar.rds")))
  data.frame(motif = rownames(d), chromVAR_padj = d$p_value_adjusted)
}), .id = "lineage")
hc_plot <- dplyr::left_join(hc_diffs, cvar_padj, by = c("lineage", "motif")) %>%
  dplyr::mutate(color = ifelse(abs(diff_all) > 0.5 & chromVAR_padj < 0.05, "cVARDiff", "NotDiff"),
                lineage = paste0(lineage, "+ T cells"))
hc_r <- hc_summary %>% dplyr::mutate(lineage = paste0(lineage, "+ T cells"),
                                     label = paste("Correlation: ", round(pearson_r, 3)))
pC_conc <- ggplot(hc_plot, aes(x = diff_all, y = diff_concordant, color = color)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  geom_point(size = 2, alpha = 0.8) +
  geom_text(data = hc_r, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE, hjust = -0.1, vjust = 1.5, size = 5) +
  facet_wrap(~lineage) +
  scale_color_manual(values = c("cVARDiff" = "purple", "NotDiff" = "skyblue"), name = NULL) +
  labs(x = "cVAR Z-score difference, naive - memory (all cells)",
       y = "cVAR Z-score difference,\nnaive - memory (concordant cells)") +
  theme_classic(base_size = 16) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))
fig_conc <- patchwork::wrap_plots(patchwork::wrap_plots(pA_conc, pB_conc, ncol = 2), pC_conc, ncol = 1, heights = c(1, 0.9)) +
  patchwork::plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 16))
ggsave(file.path(plot_dir, "response_figure_6_crossmodal.pdf"), fig_conc, width = 13, height = 11, useDingbats = FALSE)
ggsave(file.path(plot_dir, "response_figure_6_crossmodal.png"), fig_conc, width = 13, height = 11, dpi = 300, bg = "white")
#####################################################################

