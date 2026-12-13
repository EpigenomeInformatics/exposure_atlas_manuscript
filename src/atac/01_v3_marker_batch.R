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
                 "MZB1", "FCER1A", "CD1C", "ZBTB16", "SLC4A10", "TRDC", "FOXP3", "IL2RA")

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

# ---- response figure ----
theme_resp <- theme_classic(base_size = 11) +
  theme(panel.grid.major = element_line(colour = "grey85", linewidth = 0.3),
        plot.title = element_text(face = "bold", hjust = 0, size = 13),
        strip.background = element_blank(), strip.text = element_text(face = "bold"),
        strip.text.y = element_text(angle = 0))
cohort_cols <- c("COVID-19" = "#3b6ea5", "HIV" = "#c1741f", "Influenza" = "#4f8a5b", "OP" = "#7a5c9e")
ct_levels <- sort(unique(grp_info$cell_type))

pMA <- ggplot(grp_info, aes(x = factor(cell_type, levels = ct_levels), y = cor_own_type)) +
  geom_boxplot(outlier.shape = NA, fill = "grey95") +
  geom_jitter(aes(colour = cohort), width = 0.2, height = 0, size = 1.2, alpha = 0.8) +
  scale_colour_manual(values = cohort_cols, name = NULL) +
  labs(title = "A", x = NULL, y = "Marker profile correlation\nwith own cell type (per sample)") +
  theme_resp +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
pMB <- ggplot(mk_summary, aes(x = factor(cell_type, levels = ct_levels), y = exposure_group, fill = median_cor_own_type)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = n_samples), size = 2.5) +
  scale_fill_gradient2(low = "#b2182b", mid = "white", high = "#2166ac", midpoint = 0, limits = c(-1, 1),
                       name = "Median\ncorrelation") +
  facet_grid(batch ~ ., scales = "free_y", space = "free_y") +
  labs(title = "B", x = NULL, y = NULL) +
  theme_resp +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
pMC <- ggplot(mk_summary, aes(x = factor(cell_type, levels = ct_levels), y = exposure_group,
                              fill = factor(shared_with_overall_top3, levels = 0:3))) +
  geom_tile(colour = "white") +
  scale_fill_manual(values = c("0" = "#f4a582", "1" = "#fddbc7", "2" = "#92c5de", "3" = "#2166ac"), drop = FALSE,
                    name = "Top-3 markers\nshared with\nall samples") +
  facet_grid(batch ~ ., scales = "free_y", space = "free_y") +
  labs(title = "C", x = NULL, y = NULL) +
  theme_resp +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
fig_mk <- patchwork::wrap_plots(pMA, patchwork::wrap_plots(pMB, pMC, ncol = 2), ncol = 1, heights = c(1, 2))
ggsave(file.path(repo_dir, "figures/response_figure_7_marker_exposure.pdf"), fig_mk, width = 16, height = 16, useDingbats = FALSE)
ggsave(file.path(repo_dir, "figures/response_figure_7_marker_exposure.png"), fig_mk, width = 16, height = 16, dpi = 300, bg = "white")
