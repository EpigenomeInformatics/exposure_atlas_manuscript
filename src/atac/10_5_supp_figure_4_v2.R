#!/usr/bin/env Rscript

#####################################################################
# 10_5_supp_figure_4_v2.R
# Supplementary analyses and Supplementary Figure 4 with Tex = C2, C3:
# chromVAR Tex vs other volcano, leave-one-donor-out check, CD8+ lineage identity,
# donor composition and TF activity
#
# in:  hiv_tcell_project.rds and the full ArchR project               (10_tcells.R)
#      figures/hiv_cluster_donor_composition.csv                      (10_tcells.R)
# out: figures/tex_v2_chromvar_volcano_{Motif,altius}.csv
#      figures/tex_v2_leave_one_donor_out_{summary,dar_recovery,motifs}.csv, tex_v2_leave_one_donor_out_panel.pdf
#      figures/supplementary_figure_4_tex_v2.pdf / .png
#####################################################################
set.seed(12)
suppressPackageStartupMessages({
  library(ArchR)
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})
source("/scratch/icbb/igunduz/irem_github/exposure_atlas_manuscript/utils/archr_utils.R")
addArchRThreads(threads = 30)

repo_dir  <- "/scratch/icbb/igunduz/irem_github/exposure_atlas_manuscript"
fig_dir   <- file.path(repo_dir, "figures")
outputDir <- "/icbb/projects/igunduz/archr_projects/icbb/projects/igunduz/archr_project_011023/"

tex_clusters   <- c("C2", "C3")
cluster_levels <- paste0("C", 1:6)
tcell_types    <- c("T_naive", "T_mem_CD4", "T_mem_CD8", "T_mait")
lineage_genes  <- c("CD8A", "CD8B", "CD4", "CTLA4", "HAVCR2")

sample_to_subject <- c(
  "hiv6_fragments.tsv.gz" = "sub1", "hiv12_fragments.tsv.gz" = "sub1", "hiv9_fragments.tsv.gz" = "sub1",
  "hiv8_fragments.tsv.gz" = "sub2", "hiv4_fragments.tsv.gz" = "sub2", "hiv1_fragments.tsv.gz" = "sub2",
  "hiv2_fragments.tsv.gz" = "sub3", "hiv7_fragments.tsv.gz" = "sub3", "hiv3_fragments.tsv.gz" = "sub3",
  "hiv11_fragments.tsv.gz" = "sub4", "hiv10_fragments.tsv.gz" = "sub4", "hiv5_fragments.tsv.gz" = "sub4"
)
cluster_palette <- c("C1" = "#B22222", "C2" = "#2C3E50", "C3" = "#27AE60",
                     "C4" = "#8E44AD", "C5" = "#E67E22", "C6" = "#F1C40F")
tcell_palette   <- c("T_naive" = "#C7E9B4", "T_mem_CD4" = "#4292c6", "T_mem_CD8" = "#0074cc", "T_mait" = "#41B6C4")
subject_palette <- c("sub1" = "#6A1B9A", "sub2" = "#EA80FC", "sub3" = "#EF7E23", "sub4" = "#ffbb00")
subject_label   <- c(sub1 = "Subject 1", sub2 = "Subject 2", sub3 = "Subject 3", sub4 = "Subject 4")
tex_col <- "#B22222"

# one page (8.5 x 11 in) with the font sizes of Supplementary Figure 2
theme_paper <- theme_classic(base_size = 8) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
        axis.text = element_text(colour = "black"), panel.border = element_rect(colour = "black", fill = NA),
        legend.key.size = unit(3, "mm"))
theme_umap <- theme_void(base_size = 7) +
  theme(aspect.ratio = 1, plot.title = element_text(hjust = 0.5, face = "bold", size = 7),
        legend.position = "bottom", legend.title = element_blank(), legend.text = element_text(size = 5),
        legend.key.height = unit(1.5, "mm"), legend.key.width = unit(5, "mm"))

project <- readRDS(file.path(outputDir, "hiv_tcell_project.rds"))
project$Status  <- ifelse(project$ClustersHIV %in% tex_clusters, "Tex", "Other")
project$Subject <- unname(sample_to_subject[as.character(getCellColData(project, select = "Sample", drop = TRUE))])
donors <- sort(unique(project$Subject))

#####################################################################
# chromVAR TF activity, Tex vs other CD8+ memory clusters
#####################################################################
zdiff_cut <- 0.25
padj_cut  <- 0.01
padj_cap  <- 50

# chromVAR z-scores sit in a "z" assay or in "z:" rows depending on ArchR version
get_z <- function(mat_name) {
  mm <- getMatrixFromProject(project, useMatrix = mat_name)
  rd <- SummarizedExperiment::rowData(mm)
  an <- SummarizedExperiment::assayNames(mm)
  nm <- if ("name" %in% colnames(rd)) as.character(rd$name) else rownames(mm)
  if (!is.null(an) && "z" %in% an) {
    z <- SummarizedExperiment::assay(mm, "z")
    rownames(z) <- sub("^[^:]*:", "", nm)
  } else {
    kind <- if ("seqnames" %in% colnames(rd)) as.character(rd$seqnames) else NULL
    if ((is.null(kind) || !any(kind == "z")) && any(grepl("^z:", rownames(mm)))) {
      kind <- ifelse(grepl("^z:", rownames(mm)), "z", "deviations")
      nm <- sub("^[^:]*:", "", rownames(mm))
    }
    z <- SummarizedExperiment::assay(mm)[kind == "z", , drop = FALSE]
    rownames(z) <- nm[kind == "z"]
  }
  list(z = z, cells = colnames(mm))
}

test_matrix <- function(zmat, status, subj) {
  is_tex <- status == "Tex"
  res <- do.call(rbind, lapply(seq_len(nrow(zmat)), function(i) {
    z <- zmat[i, ]
    d <- mean(z[is_tex], na.rm = TRUE) - mean(z[!is_tex], na.rm = TRUE)
    p <- tryCatch(stats::wilcox.test(z[is_tex], z[!is_tex])$p.value, error = function(e) NA_real_)
    same <- vapply(donors, function(dd) {
      k <- subj == dd
      isTRUE(sign(mean(z[k & is_tex], na.rm = TRUE) - mean(z[k & !is_tex], na.rm = TRUE)) == sign(d))
    }, logical(1))
    c(zdiff = d, p = p, donors_consistent = sum(same))
  }))
  data.frame(motif = rownames(zmat), zdiff = res[, "zdiff"], p = res[, "p"],
             donors_consistent = as.integer(res[, "donors_consistent"]), stringsAsFactors = FALSE) %>%
    dplyr::mutate(
      padj = stats::p.adjust(p, method = "BH"),
      mlog10padj = pmin(-log10(pmax(padj, .Machine$double.xmin)), padj_cap),
      group = dplyr::case_when(
        donors_consistent == length(donors) & padj < padj_cut & zdiff > zdiff_cut ~ "Tex",
        donors_consistent == length(donors) & padj < padj_cut & zdiff < -zdiff_cut ~ "Other",
        TRUE ~ "NO"
      )
    ) %>%
    dplyr::arrange(dplyr::desc(abs(zdiff)))
}

ccd <- getCellColData(project)
volcano <- list()
for (mat_name in intersect(c("MotifMatrix", "altiusMatrix"), getAvailableMatrices(project))) {
  got <- get_z(mat_name)
  idx <- match(got$cells, rownames(ccd))
  v <- test_matrix(got$z, ifelse(ccd$ClustersHIV[idx] %in% tex_clusters, "Tex", "Other"),
                   unname(sample_to_subject[as.character(ccd$Sample[idx])]))
  volcano[[mat_name]] <- v
  write.csv(v %>% dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 4))),
            file.path(fig_dir, paste0("tex_v2_chromvar_volcano_", sub("Matrix$", "", mat_name), ".csv")),
            row.names = FALSE)
  rm(got); gc()
}

#####################################################################
# Leave-one-donor-out check on the Tex vs other peak test
#####################################################################
fdr_cut <- 0.1
l2fc_cut <- 1

tex_contrast <- function(proj) {
  getMarkerFeatures(ArchRProj = proj, useMatrix = "PeakMatrix", groupBy = "Status", testMethod = "wilcoxon",
                    bias = c("TSSEnrichment", "log10(nFrags)"), useGroups = "Tex", bgdGroups = "Other")
}
marker_df <- function(se) {
  rd <- SummarizedExperiment::rowData(se)
  data.frame(peak = paste0(rd$seqnames, ":", rd$start, "-", rd$end),
             Log2FC = SummarizedExperiment::assays(se)[["Log2FC"]][, 1],
             FDR = SummarizedExperiment::assays(se)[["FDR"]][, 1], stringsAsFactors = FALSE)
}
motif_up <- function(se, proj) {
  enr <- peakAnnoEnrichment(seMarker = se, ArchRProj = proj, peakAnnotation = "Motif",
                            cutOff = "FDR <= 0.1 & Log2FC >= 0.5")
  data.frame(TF = rownames(enr), mlog10Padj = SummarizedExperiment::assay(enr)[, 1], stringsAsFactors = FALSE)
}

se_full <- tex_contrast(project)
full <- marker_df(se_full)
full$isDAR <- full$FDR <= fdr_cut & abs(full$Log2FC) >= l2fc_cut
motifs_lodo <- motif_up(se_full, project) %>% dplyr::mutate(held_out = "All four donors")

folds <- list()
for (d in donors) {
  proj_d <- ArchR::subsetCells(project, cellNames = project$cellNames[project$Subject != d])
  se_d <- tex_contrast(proj_d)
  folds[[d]] <- marker_df(se_d) %>% dplyr::mutate(held_out = d)
  motifs_lodo <- dplyr::bind_rows(motifs_lodo, motif_up(se_d, proj_d) %>%
                                    dplyr::mutate(held_out = paste0("without ", subject_label[[d]])))
  rm(proj_d, se_d); gc()
}
folds <- dplyr::bind_rows(folds) %>%
  dplyr::inner_join(full %>% dplyr::select(peak, Log2FC_full = Log2FC, isDAR_full = isDAR), by = "peak") %>%
  dplyr::mutate(isDAR_fold = FDR <= fdr_cut & abs(Log2FC) >= l2fc_cut)

lodo_summary <- folds %>%
  dplyr::group_split(held_out) %>%
  lapply(function(x) {
    dar <- x$isDAR_full
    data.frame(held_out = subject_label[[x$held_out[1]]], DARs_full = sum(dar), DARs_fold = sum(x$isDAR_fold),
               recovered_pct = round(100 * sum(dar & x$isDAR_fold) / sum(dar), 1),
               sign_concordance_pct = round(100 * mean(sign(x$Log2FC[dar]) == sign(x$Log2FC_full[dar])), 1),
               r_full_DARs = round(stats::cor(x$Log2FC[dar], x$Log2FC_full[dar], use = "complete.obs"), 3))
  }) %>%
  dplyr::bind_rows()
write.csv(lodo_summary, file.path(fig_dir, "tex_v2_leave_one_donor_out_summary.csv"), row.names = FALSE)
write.csv(folds %>% dplyr::filter(isDAR_full) %>% dplyr::group_by(peak) %>%
            dplyr::summarise(n_folds_recovered = sum(isDAR_fold), .groups = "drop"),
          file.path(fig_dir, "tex_v2_leave_one_donor_out_dar_recovery.csv"), row.names = FALSE)
write.csv(motifs_lodo, file.path(fig_dir, "tex_v2_leave_one_donor_out_motifs.csv"), row.names = FALSE)

# Figure 2G motifs, one bar per analysis
panel_motifs <- c("IRF8", "IRF1", "STAT2", "RUNX1", "EOMES", "PRDM1", "FOXP2", "FOXP3")
analysis_levels <- c("All four donors", paste0("without ", unname(subject_label[donors])))
lodo_bars <- motifs_lodo %>%
  dplyr::mutate(symbol = sub("_[0-9]+$", "", TF)) %>%
  dplyr::filter(symbol %in% panel_motifs) %>%
  dplyr::group_by(symbol, held_out) %>%
  dplyr::summarise(mlog10Padj = max(mlog10Padj), .groups = "drop") %>%
  dplyr::mutate(symbol = factor(symbol, levels = rev(panel_motifs)), held_out = factor(held_out, levels = analysis_levels))
p_lodo <- ggplot(lodo_bars, aes(x = mlog10Padj, y = symbol, fill = held_out)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", colour = "grey30", linewidth = 0.4) +
  scale_fill_manual(values = setNames(c("grey35", unname(subject_palette[donors])), analysis_levels), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "-log10(adjusted p), motif enrichment", y = NULL) +
  theme_paper
ggsave(file.path(fig_dir, "tex_v2_leave_one_donor_out_panel.pdf"), p_lodo, width = 5.6, height = 3.4)

#####################################################################
# Supplementary Figure 4
#####################################################################
# gene activity of a gene panel in long format, one row per cell and gene
gene_long <- function(gsm, genes, group, levels) {
  m <- SummarizedExperiment::assay(gsm)[match(genes, SummarizedExperiment::rowData(gsm)$name), , drop = FALSE]
  do.call(rbind, lapply(seq_along(genes), function(i)
    data.frame(Gene = genes[i], Group = group, Activity = as.numeric(m[i, ])))) %>%
    dplyr::mutate(Gene = factor(Gene, levels = genes), Group = factor(Group, levels = levels))
}

# B: lineage and exhaustion genes across the HIV CD8+ memory subclusters, Tex clusters labelled in red
gsm <- getMatrixFromProject(project, useMatrix = "GeneScoreMatrix")
hiv_df <- gene_long(gsm, lineage_genes, as.character(project$ClustersHIV)[match(colnames(gsm), project$cellNames)],
                    cluster_levels)
rm(gsm); gc()

pB <- ggplot(hiv_df, aes(x = Group, y = Activity, fill = Group)) +
  geom_violin(scale = "width", trim = TRUE, linewidth = 0.2) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", linewidth = 0.2) +
  facet_wrap(~ Gene, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = cluster_palette, guide = "none") +
  labs(x = NULL, y = "Gene activity") +
  theme_paper +
  theme(axis.text.x = element_text(colour = ifelse(cluster_levels %in% tex_clusters, tex_col, "black")))

# C, D: imputed gene activity and chromVAR TF activity on the HIV CD8+ memory UMAP
if (length(project@imputeWeights) == 0) project <- addImputeWeights(project)
umap_grid <- function(matrix_name, names, titles, quant_cut) {
  p <- plotEmbedding(ArchRProj = project, colorBy = matrix_name, name = names, embedding = "UMAP_HIV",
                     imputeWeights = getImputeWeights(project), quantCut = quant_cut, size = 0.15)
  if (inherits(p, "ggplot")) p <- list(p)
  p <- lapply(seq_along(p), function(i) p[[i]] + labs(title = titles[i], x = NULL, y = NULL) + theme_umap)
  patchwork::wrap_elements(full = patchwork::wrap_plots(p, ncol = 2))
}
pC <- umap_grid("GeneScoreMatrix", c("FOXP3", "CD4", "CD8A", "CD8B"), c("FOXP3", "CD4", "CD8A", "CD8B"), c(0.01, 0.95))

tf_show <- c("FOXP2", "FOXP3", "TBX21", "EOMES")
motif_z <- grep("^z:", getFeatures(project, useMatrix = "MotifMatrix"), value = TRUE)
tf_names <- vapply(tf_show, function(tf) grep(paste0("^z:", tf, "_"), motif_z, value = TRUE)[1], character(1))
pD <- umap_grid("MotifMatrix", unname(tf_names), tf_show, c(0.01, 0.99))

# E: donor composition of each subcluster
donor_comp <- read.csv(file.path(fig_dir, "hiv_cluster_donor_composition.csv"), stringsAsFactors = FALSE)
cluster_names <- ifelse(cluster_levels %in% tex_clusters, paste0(cluster_levels, " (Tex)"), cluster_levels)
pE <- ggplot(donor_comp, aes(x = pct, y = factor(ClustersHIV, levels = cluster_levels), fill = Subject)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.2) +
  scale_y_discrete(limits = rev(cluster_levels), labels = setNames(cluster_names, cluster_levels)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.02))) +
  scale_fill_manual(values = subject_palette, labels = subject_label, name = NULL) +
  labs(x = "Cells per cluster (%)", y = "HIV CD8+ memory T-cell cluster") +
  theme_paper +
  theme(axis.text.y = element_text(colour = rev(ifelse(cluster_levels %in% tex_clusters, tex_col, "black"))),
        legend.position = "right")

# F: chromVAR volcano on the Altius archetypes
vol <- volcano[["altiusMatrix"]]
altius_always <- c("fox_4", "fox_6", "tcf_lef", "lef1", "runx_1", "runx_2", "batf", "ap1_1", "ap1_2",
                   "nfat_1", "nfat_2", "tbx_1", "nr_11", "prdm1")
vol_lab <- dplyr::bind_rows(
  vol %>% dplyr::filter(group != "NO") %>% dplyr::group_by(group) %>%
    dplyr::slice_max(order_by = abs(zdiff), n = 10, with_ties = FALSE) %>% dplyr::ungroup(),
  vol %>% dplyr::filter(motif %in% altius_always)
) %>% dplyr::distinct()
pF <- ggplot(vol, aes(x = zdiff, y = mlog10padj, colour = group)) +
  geom_vline(xintercept = c(-zdiff_cut, zdiff_cut), colour = "grey40", linewidth = 0.3) +
  geom_hline(yintercept = -log10(padj_cut), colour = tex_col, linewidth = 0.3, linetype = "dashed") +
  annotate("text", x = 2, y = -log10(padj_cut), label = paste0("padj = ", padj_cut), colour = tex_col,
           size = 2, hjust = 1, vjust = -0.5) +
  geom_point(size = 0.8, alpha = 0.85) +
  ggrepel::geom_text_repel(data = vol_lab, aes(label = motif), size = 2, max.overlaps = Inf,
                           segment.size = 0.2, box.padding = 0.3, seed = 12, show.legend = FALSE) +
  annotate("segment", x = -1.9, xend = 1.9, y = 55, yend = 55, linewidth = 0.3,
           arrow = arrow(ends = "both", length = unit(1.5, "mm"))) +
  annotate("text", x = -1.9, y = 58, label = "Other CD8+", hjust = 0, size = 2.5, colour = "#3C6EB4") +
  annotate("text", x = 1.9, y = 58, label = "Tex (C2, C3)", hjust = 1, size = 2.5, colour = tex_col) +
  scale_colour_manual(values = c("Tex" = tex_col, "NO" = "grey75", "Other" = "#3C6EB4"), guide = "none") +
  scale_x_continuous(breaks = seq(-2, 2, by = 0.5)) +
  coord_cartesian(xlim = c(-2, 2), ylim = c(0, 60)) +
  labs(x = "chromVAR z-score difference\n(Tex - other CD8+ clusters)", y = expression(-log[10] * "(padj)")) +
  theme_paper

# A: the same genes across the atlas T-cell types (T_mix excluded); loaded last, the full project is large
echo_full <- loadArchRProjectForce(outputDir)
cd_all <- as.data.frame(getCellColData(echo_full, select = "ClusterCellTypes"))
tproj <- ArchR::subsetCells(echo_full, cellNames = rownames(cd_all)[cd_all$ClusterCellTypes %in% tcell_types])
gsm_t <- getMatrixFromProject(tproj, useMatrix = "GeneScoreMatrix")
tcell_df <- gene_long(gsm_t, lineage_genes, as.character(tproj$ClusterCellTypes)[match(colnames(gsm_t), tproj$cellNames)],
                      tcell_types)
rm(echo_full, tproj, gsm_t); gc()

# violin outlines drawn from cells up to each gene's 99.5th percentile; median and IQR use every cell
viol_df <- tcell_df %>%
  dplyr::group_by(Gene) %>%
  dplyr::filter(Activity <= stats::quantile(Activity, 0.995, na.rm = TRUE)) %>%
  dplyr::ungroup()
pA <- ggplot(mapping = aes(x = Group, y = Activity)) +
  geom_violin(data = viol_df, aes(fill = Group), scale = "width", trim = TRUE, linewidth = 0.2) +
  stat_summary(data = tcell_df, fun = median, geom = "crossbar", width = 0.45, linewidth = 0.25,
               colour = "grey15", fatten = 0) +
  stat_summary(data = tcell_df, fun = median, geom = "linerange", linewidth = 0.4, colour = "grey15",
               fun.min = function(z) stats::quantile(z, 0.25, na.rm = TRUE),
               fun.max = function(z) stats::quantile(z, 0.75, na.rm = TRUE)) +
  facet_wrap(~ Gene, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = tcell_palette, guide = "none") +
  labs(x = NULL, y = "Gene activity") +
  theme_paper +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

fig <- patchwork::wrap_plots(A = pA, B = pB, C = pC, D = pD, E = pE, F = pF,
                             design = "AA\nBB\nCD\nEF", heights = c(2, 2, 4.2, 2.8)) +
  patchwork::plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 14))
ggsave(file.path(fig_dir, "supplementary_figure_4_tex_v2.pdf"), fig, width = 8.5, height = 11, useDingbats = FALSE)
ggsave(file.path(fig_dir, "supplementary_figure_4_tex_v2.png"), fig, width = 8.5, height = 11, dpi = 300, bg = "white")
