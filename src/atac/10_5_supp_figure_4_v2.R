#!/usr/bin/env Rscript

#####################################################################
# 10_5_supp_figure_4_v2.R
# Supplementary analyses, Supplementary Figure 4 and Figure 2 with Tex = C1, C2, C3:
# chromVAR Tex vs other volcano, leave-one-donor-out check, CD8+ lineage identity,
# donor composition and TF activity
#
# in:  hiv_tcell_project.rds and the full ArchR project               (10_tcells.R)
#      figures/hiv_cluster_donor_composition.csv                      (10_tcells.R)
# out: figures/tex_v2_chromvar_volcano_{Motif,altius}.csv
#      figures/tex_v2_leave_one_donor_out_{summary,dar_recovery,motifs}.csv, tex_v2_leave_one_donor_out_panel.pdf
#      figures/supplementary_figure_4_tex_v2.pdf / .png, figure_2_tex_v2.pdf / .png
#      figures/figure_2_supp_4_tex_v2.pdf (Figure 2 and Supplementary Figure 4, one page each)
#####################################################################
set.seed(12)
suppressPackageStartupMessages({
  library(ArchR)
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(chromVARmotifs)
  library(BSgenome.Hsapiens.UCSC.hg38)
})
source("/scratch/icbb/igunduz/irem_github/exposure_atlas_manuscript/utils/archr_utils.R")
addArchRThreads(threads = 30)

repo_dir  <- "/scratch/icbb/igunduz/irem_github/exposure_atlas_manuscript"
fig_dir   <- file.path(repo_dir, "figures")
outputDir <- "/icbb/projects/igunduz/archr_projects/icbb/projects/igunduz/archr_project_011023/"

tex_clusters   <- c("C1", "C2", "C3")
cluster_levels <- paste0("C", 1:6)
tcell_types    <- c("T_naive", "T_mem_CD4", "T_mem_CD8", "T_mait")
lineage_genes  <- c("CD8A", "CD8B", "CD4", "CTLA4", "HAVCR2")

sample_to_subject <- c(
  "hiv6_fragments.tsv.gz" = "sub1", "hiv12_fragments.tsv.gz" = "sub1", "hiv9_fragments.tsv.gz" = "sub1",
  "hiv8_fragments.tsv.gz" = "sub2", "hiv4_fragments.tsv.gz" = "sub2", "hiv1_fragments.tsv.gz" = "sub2",
  "hiv2_fragments.tsv.gz" = "sub3", "hiv7_fragments.tsv.gz" = "sub3", "hiv3_fragments.tsv.gz" = "sub3",
  "hiv11_fragments.tsv.gz" = "sub4", "hiv10_fragments.tsv.gz" = "sub4", "hiv5_fragments.tsv.gz" = "sub4"
)
sample_to_timepoint <- setNames(rep(c("pre", "acute", "chronic"), 4), names(sample_to_subject))
stage_levels <- c("pre", "acute", "chronic")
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
# transparent backgrounds so the pages paste into Illustrator without white boxes
theme_clear <- theme(plot.background = element_rect(fill = "transparent", colour = NA),
                     panel.background = element_rect(fill = "transparent", colour = NA),
                     legend.background = element_rect(fill = "transparent", colour = NA),
                     legend.box.background = element_rect(fill = "transparent", colour = NA),
                     legend.key = element_rect(fill = "transparent", colour = NA))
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

# leave-one-donor-out results cached; delete the rds to recompute
lodo_rds <- file.path(fig_dir, "tex_v2_leave_one_donor_out_cache.rds")
if (file.exists(lodo_rds)) {
  lodo <- readRDS(lodo_rds)
  full <- lodo$full; folds <- lodo$folds; motifs_lodo <- lodo$motifs_lodo
} else {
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
  saveRDS(list(full = full, folds = folds, motifs_lodo = motifs_lodo), lodo_rds)
}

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

pB <- ggplot(hiv_df, aes(x = Group, y = Activity, fill = Group)) +
  geom_violin(scale = "width", trim = TRUE, linewidth = 0.2) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", linewidth = 0.2) +
  facet_wrap(~ Gene, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = cluster_palette, guide = "none") +
  labs(x = NULL, y = "Gene activity") +
  theme_paper +
  theme(axis.text.x = element_text(colour = ifelse(cluster_levels %in% tex_clusters, tex_col, "black")))

# C, D: imputed gene activity (lineage genes and Figure 2C heatmap markers) and chromVAR TF activity on the HIV CD8+ memory UMAP
if (length(project@imputeWeights) == 0) project <- addImputeWeights(project)
iw <- getImputeWeights(project)
exh_genes <- c("PDCD1", "HAVCR2", "TIGIT", "LAG3", "CTLA4", "TOX", "ENTPD1", "CXCL13")
rm(gsm); gc()

# one plotEmbedding call per matrix, so the imputation runs once for all features; the UMAPs are redrawn from its
# data so each shows its name beside a min-max colour bar
minmax_breaks <- function(lim) {
  b <- pretty(lim, 3)
  b <- b[b >= lim[1] & b <= lim[2]]
  if (length(b) < 2) lim else range(b)
}
umap_axis <- function(df) {
  x0 <- min(df$x); y0 <- min(df$y)
  dx <- 0.2 * diff(range(df$x)); dy <- 0.2 * diff(range(df$y))
  list(annotate("segment", x = x0, xend = x0 + dx, y = y0, yend = y0, linewidth = 0.3, arrow = arrow(length = unit(1, "mm"))),
       annotate("segment", x = x0, xend = x0, y = y0, yend = y0 + dy, linewidth = 0.3, arrow = arrow(length = unit(1, "mm"))),
       annotate("text", x = x0, y = y0, label = "UMAP 1", hjust = 0, vjust = 1.5, size = 1.8),
       annotate("text", x = x0, y = y0, label = "UMAP 2", angle = 90, hjust = 0, vjust = -0.7, size = 1.8))
}
# ArchR keeps the plotted values in the plot or in its first layer, depending on the ggplot2 version
plot_df <- function(g) {
  d <- tryCatch(g@data, error = function(e) NULL)
  if (!is.data.frame(d)) d <- tryCatch(g$data, error = function(e) NULL)
  if (!is.data.frame(d)) for (l in g$layers) if (is.data.frame(l$data)) { d <- l$data; break }
  d
}
umap_many <- function(colorBy, names, titles, quant_cut, pal, axis_at) {
  p <- plotEmbedding(ArchRProj = project, colorBy = colorBy, name = names, embedding = "UMAP_HIV",
                     imputeWeights = iw, quantCut = quant_cut, size = 0.15, rastr = TRUE)
  if (inherits(p, "ggplot")) p <- list(p)
  lapply(seq_along(p), function(i) {
    df <- plot_df(p[[i]])
    lim <- range(df$color, na.rm = TRUE)
    g <- ggplot(df, aes(x, y, colour = color)) +
      ggrastr::geom_point_rast(size = 0.15, raster.dpi = 300) +
      scale_colour_gradientn(colours = pal, limits = lim, breaks = minmax_breaks(lim), name = titles[i],
                             guide = guide_colourbar(ticks = FALSE)) +
      coord_cartesian(clip = "off") +
      theme_void(base_size = 7) +
      theme(aspect.ratio = 1, legend.position = "bottom", legend.title = element_text(size = 6.5), legend.title.position = "left",
            legend.key.width = unit(1.6, "mm"), legend.key.height = unit(1.6, "mm"),
            legend.text = element_text(size = 5), legend.margin = margin(0, 0, 0, 0), plot.margin = margin(1, 2, 1, 2)) +
      theme_clear
    if (i == axis_at) g <- g + umap_axis(df)
    g
  })
}
umap_key <- function(pal, title) {
  ggplot(data.frame(x = 0, y = 0, v = c(0, 1)), aes(x, y, colour = v)) +
    geom_point(alpha = 0) +
    scale_colour_gradientn(colours = pal, breaks = c(0, 1), labels = c("Min", "Max"), name = title,
                           guide = guide_colourbar(ticks = FALSE)) +
    theme_void(base_size = 7) +
    theme(legend.position = "inside", legend.position.inside = c(0.5, 0.5), legend.title = element_text(size = 7, hjust = 1),
          legend.title.position = "left", legend.key.width = unit(2.8, "mm"), legend.key.height = unit(2.5, "mm"),
          legend.text = element_text(size = 6)) +
    theme_clear
}
umap_grid <- function(matrix_name, names, titles, quant_cut) {
  p <- plotEmbedding(ArchRProj = project, colorBy = matrix_name, name = names, embedding = "UMAP_HIV",
                     imputeWeights = iw, quantCut = quant_cut, size = 0.15, rastr = TRUE)
  if (inherits(p, "ggplot")) p <- list(p)
  p <- lapply(seq_along(p), function(i) p[[i]] + labs(title = titles[i], x = NULL, y = NULL) + theme_umap)
  patchwork::wrap_elements(full = patchwork::wrap_plots(p, ncol = 2))
}
# lineage genes and the exhaustion signature genes; CTLA4 and HAVCR2 are in Figure 2B
umap_genes <- c("FOXP3", "CD4", "CD8A", "CD8B", "PDCD1", "TIGIT", "LAG3", "TOX", "ENTPD1", "CXCL13")
pC <- patchwork::wrap_elements(full = patchwork::wrap_plots(
  c(umap_many("GeneScoreMatrix", umap_genes, umap_genes, c(0.01, 0.95), paletteContinuous("horizonExtra"), axis_at = 6),
    list(umap_key(paletteContinuous("horizonExtra"), "Gene activity\n(normalized counts)"))),
  design = "ABCDE\nFGHIJ\nKKKKK", heights = c(1, 1, 0.3)) & theme_clear)

tf_show <- c("FOXP2", "FOXP3", "TBX21", "EOMES")
motif_z <- grep("^z:", getFeatures(project, useMatrix = "MotifMatrix"), value = TRUE)
tf_names <- vapply(tf_show, function(tf) grep(paste0("^z:", tf, "_"), motif_z, value = TRUE)[1], character(1))
pD <- patchwork::wrap_elements(full = patchwork::wrap_plots(
  c(umap_many("MotifMatrix", unname(tf_names), tf_show, c(0.01, 0.99), paletteContinuous("solarExtra"), axis_at = 3),
    list(umap_key(paletteContinuous("solarExtra"), "TF motif activity\n(chromVAR deviations)"))),
  design = "AB\nCD\nEE", heights = c(1, 1, 0.3)) & theme_clear)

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
  annotate("text", x = 1.9, y = 58, label = "Tex (C1-C3)", hjust = 1, size = 2.5, colour = tex_col) +
  scale_colour_manual(values = c("Tex" = tex_col, "NO" = "grey75", "Other" = "#3C6EB4"), guide = "none") +
  scale_x_continuous(breaks = seq(-2, 2, by = 0.5)) +
  coord_cartesian(xlim = c(-2, 2), ylim = c(0, 60)) +
  labs(x = "chromVAR z-score difference\n(Tex - other CD8+ clusters)", y = expression(-log[10] * "(padj)")) +
  theme_paper

# A: the same genes across the atlas T-cell types (T_mix excluded); loaded last, the full project is large
panelA_rds <- file.path(fig_dir, "supplementary_figure_4_panelA_cache.rds")
if (file.exists(panelA_rds)) {
  panelA <- readRDS(panelA_rds)
  cd4_share <- panelA$cd4_share; tcell_df <- panelA$tcell_df
} else {
  echo_full <- loadArchRProjectForce(outputDir)
  cd_all <- as.data.frame(getCellColData(echo_full, select = "ClusterCellTypes"))
  cd4_share <- data.frame(Sample = sub("#.*", "", rownames(cd_all)), CellType = cd_all$ClusterCellTypes) %>%
    dplyr::filter(Sample %in% names(sample_to_subject)) %>%
    dplyr::group_by(Sample) %>%
    dplyr::summarise(value = mean(CellType == "T_mem_CD4"), .groups = "drop") %>%
    dplyr::mutate(Subject = unname(sample_to_subject[Sample]),
                  TimePoint = factor(unname(sample_to_timepoint[Sample]), levels = stage_levels))
  tproj <- ArchR::subsetCells(echo_full, cellNames = rownames(cd_all)[cd_all$ClusterCellTypes %in% tcell_types])
  gsm_t <- getMatrixFromProject(tproj, useMatrix = "GeneScoreMatrix")
  tcell_df <- gene_long(gsm_t, lineage_genes, as.character(tproj$ClusterCellTypes)[match(colnames(gsm_t), tproj$cellNames)],
                        tcell_types)
  rm(echo_full, tproj, gsm_t); gc()
  saveRDS(list(cd4_share = cd4_share, tcell_df = tcell_df), panelA_rds)
}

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
                             design = "AAAAAAAAAAAAAA\nBBBBBBBBBBBBBB\nCCCCCCCCCCDDDD\nEEEEEEEFFFFFFF", heights = c(1.6, 1.6, 3.8, 2.6)) +
  patchwork::plot_annotation(tag_levels = "A", theme = theme_clear) &
  theme(plot.tag = element_text(face = "bold", size = 14)) & theme_clear
ggsave(file.path(fig_dir, "supplementary_figure_4_tex_v2.pdf"), fig, width = 8.5, height = 11, useDingbats = FALSE, bg = "transparent")
ggsave(file.path(fig_dir, "supplementary_figure_4_tex_v2.png"), fig, width = 8.5, height = 11, dpi = 300, bg = "transparent")

#####################################################################
# Figure 2
#####################################################################
stage_lab <- c(pre = "Pre", acute = "Acute", chronic = "Chronic")
time_palette <- c("acute" = "#E31A1C", "chronic" = "#33A02C", "pre" = "#1F78B4")

# A: HIV CD8+ memory T cells coloured by subject, cluster and time point, with arrows to the Tex clusters
umap_df <- getEmbedding(project, embedding = "UMAP_HIV", returnDF = TRUE)
colnames(umap_df) <- c("UMAP1", "UMAP2")
umap_df$Subject   <- unname(sample_to_subject[sub("#.*", "", rownames(umap_df))])
umap_df$Cluster   <- as.character(project$ClustersHIV)[match(rownames(umap_df), project$cellNames)]
umap_df$TimePoint <- factor(unname(sample_to_timepoint[sub("#.*", "", rownames(umap_df))]), levels = stage_levels)
umap_df <- umap_df[sample(nrow(umap_df)), ]

x_span <- diff(range(umap_df$UMAP1))
tex_arrows <- umap_df %>% dplyr::filter(Cluster %in% tex_clusters) %>% dplyr::group_by(Cluster) %>%
  dplyr::summarise(y = median(UMAP2), x1 = quantile(UMAP1, 0.1), .groups = "drop") %>%
  dplyr::mutate(x0 = x1 - 0.22 * x_span)

theme_fig2_umap <- theme_void(base_size = 8) +
  theme(aspect.ratio = 1, plot.title = element_text(hjust = 0.5, size = 9),
        legend.position = "bottom", legend.text = element_text(size = 7), legend.key.size = unit(2.5, "mm"))
umap_by <- function(col, pal, title, legend_title, labels = waiver()) {
  ggplot(umap_df, aes(UMAP1, UMAP2, colour = .data[[col]])) +
    ggrastr::rasterise(geom_point(size = 0.2, stroke = 0), dpi = 300) +
    scale_colour_manual(values = pal, labels = labels, name = legend_title) +
    guides(colour = guide_legend(title.position = "top", title.hjust = 0.5, nrow = 2, byrow = TRUE,
                                 override.aes = list(size = 2))) +
    labs(title = title) + theme_fig2_umap
}
pA2 <- patchwork::wrap_elements(full = patchwork::wrap_plots(
  umap_by("Subject", subject_palette, "Colored by Subjects", "Subjects", subject_label),
  umap_by("Cluster", cluster_palette, "Colored by Clusters", "Clusters") +
    geom_segment(data = tex_arrows, aes(x = x0, xend = x1, y = y, yend = y), inherit.aes = FALSE,
                 colour = cluster_palette[tex_arrows$Cluster], linewidth = 0.4, arrow = arrow(length = unit(1.2, "mm"))) +
    geom_text(data = tex_arrows, aes(x = x0, y = y), label = "Tex", inherit.aes = FALSE, hjust = 1.1,
              colour = cluster_palette[tex_arrows$Cluster], fontface = "bold", size = 3) +
    scale_x_continuous(expand = expansion(mult = c(0.3, 0.02))) + coord_cartesian(clip = "off"),
  umap_by("TimePoint", time_palette, "Colored by Exposure", "Time Point"), ncol = 3))

# B: imputed gene activity of CTLA4 and HAVCR2
pB2 <- umap_grid("GeneScoreMatrix", c("CTLA4", "HAVCR2"), c("CTLA4", "HAVCR2"), c(0.01, 0.95))

# C: cluster marker genes from gene activity, genes as rows and clusters as columns
markersGS <- getMarkerFeatures(ArchRProj = project, useMatrix = "GeneScoreMatrix", groupBy = "ClustersHIV",
                               bias = c("TSSEnrichment", "log10(nFrags)"), testMethod = "wilcoxon")
heat_genes <- c("TIGIT", "NCAM1", "CTLA4", "ROBO1", "HAVCR2", "ROBO2", "PDCD1", "TOX", "ENTPD1", "CXCL13", "LAG3")
heat_mat <- markerHeatmap(seMarker = markersGS, cutOff = "FDR <= 1 & Log2FC >= 0.25", labelMarkers = heat_genes,
                          transpose = FALSE, returnMatrix = TRUE)
if (!all(colnames(heat_mat) %in% cluster_levels)) heat_mat <- t(heat_mat)
heat_mat <- heat_mat[, cluster_levels]
heat_mat <- heat_mat[order(max.col(heat_mat, ties.method = "first"), -apply(heat_mat, 1, max)), ]
heat_rows <- match(heat_genes, sub("^.*:", "", rownames(heat_mat)))
heat_keep <- !is.na(heat_rows)
hm <- ComplexHeatmap::Heatmap(
  heat_mat, name = "z", use_raster = TRUE,
  col = circlize::colorRamp2(seq(-2, 2, length.out = 9), paletteContinuous(set = "blueYellow", n = 9)),
  cluster_rows = FALSE, cluster_columns = FALSE, show_row_names = FALSE,
  column_names_rot = 0, column_names_centered = TRUE, column_names_gp = grid::gpar(fontsize = 7),
  top_annotation = ComplexHeatmap::HeatmapAnnotation(
    Tex = ComplexHeatmap::anno_text(ifelse(cluster_levels %in% tex_clusters, "Tex", ""), rot = 0, just = "center",
                                    location = 0.5, gp = grid::gpar(col = tex_col, fontsize = 7, fontface = "bold")),
    Cluster = ComplexHeatmap::anno_simple(cluster_levels, col = cluster_palette, height = unit(2.5, "mm")),
    show_annotation_name = FALSE, show_legend = FALSE),
  right_annotation = ComplexHeatmap::rowAnnotation(genes = ComplexHeatmap::anno_mark(
    at = heat_rows[heat_keep], labels = heat_genes[heat_keep], link_width = unit(2, "mm"),
    labels_gp = grid::gpar(fontsize = 6, col = ifelse(heat_genes[heat_keep] %in% exh_genes, tex_col, "black")))),
  heatmap_legend_param = list(title = paste0("Column Z-Scores\n", nrow(heat_mat), " features\nGene Score Matrix"),
                              direction = "horizontal", title_position = "topcenter", at = c(-2, 2),
                              legend_width = unit(15, "mm"), title_gp = grid::gpar(fontsize = 7),
                              labels_gp = grid::gpar(fontsize = 6)))
pC2 <- patchwork::wrap_elements(full = grid::grid.grabExpr(ComplexHeatmap::draw(hm, heatmap_legend_side = "bottom")))

# D: CD4+ memory T-cell share of all cells and Tex share of HIV CD8+ memory T cells, relative to pre-infection
tex_share <- umap_df %>% dplyr::group_by(Subject, TimePoint) %>%
  dplyr::summarise(value = mean(Cluster %in% tex_clusters), .groups = "drop")
rel_to_pre <- function(d) d %>% dplyr::group_by(Subject) %>%
  dplyr::mutate(rel = value / value[TimePoint == "pre"]) %>% dplyr::ungroup()
theme_line <- theme_classic(base_size = 8) + theme(axis.text = element_text(colour = "black"), legend.position = "none")
line_plot <- function(d, y, ylab) {
  ggplot(d, aes(TimePoint, .data[[y]], colour = Subject, group = Subject)) +
    geom_line(linewidth = 0.7) +
    scale_x_discrete(labels = stage_lab, expand = expansion(add = 0.2)) +
    scale_colour_manual(values = subject_palette, labels = subject_label, name = NULL) +
    labs(x = NULL, y = ylab) + theme_line
}
pD2 <- patchwork::wrap_elements(full =
  line_plot(rel_to_pre(cd4_share), "rel", "CD4+ T cell proportions\n(time point / pre)") /
  line_plot(rel_to_pre(tex_share), "rel", "Exhausted CD8+ T cell\nproportions (time point / pre)"))

# E: viral load per subject
viral <- data.frame(Subject = rep(c("sub1", "sub2", "sub3", "sub4"), each = 3),
                    TimePoint = factor(rep(stage_levels, 4), levels = stage_levels),
                    load = c(0, 1866453, 794, 0, 852580, 110691, 40, 415480, 244551, 40, 27250, 12341))
pE2 <- line_plot(viral, "load", "Viral load\n(copies/mL)") +
  scale_y_continuous(breaks = c(0, 5e5, 10e5, 15e5),
                     labels = c(expression(0), expression(5 %*% 10^5), expression(10 %*% 10^5), expression(15 %*% 10^5))) +
  guides(colour = guide_legend(ncol = 2)) +
  theme(legend.position = "bottom", legend.key.width = unit(5, "mm"))

# F: differential peaks, Tex vs other CD8+ memory clusters
markerTest <- getMarkerFeatures(ArchRProj = project, useMatrix = "PeakMatrix", groupBy = "Status",
                                testMethod = "wilcoxon", bias = c("TSSEnrichment", "log10(nFrags)"),
                                useGroups = "Tex", bgdGroups = "Other")
vol_levels <- c("Not-Differential", "Hyper-accessible in Tex", "Hypo-accessible in Tex")
vdf <- data.frame(fc = SummarizedExperiment::assays(markerTest)$Log2FC[, 1],
                  fdr = SummarizedExperiment::assays(markerTest)$FDR[, 1]) %>%
  dplyr::filter(is.finite(fc), !is.na(fdr)) %>%
  dplyr::mutate(mlog = -log10(pmax(fdr, 1e-300)),
                cls = factor(dplyr::case_when(fdr <= 0.1 & fc >= 1 ~ vol_levels[2],
                                              fdr <= 0.1 & fc <= -1 ~ vol_levels[3],
                                              TRUE ~ vol_levels[1]), levels = vol_levels)) %>%
  dplyr::arrange(cls)
n_up <- sum(vdf$cls == vol_levels[2]); n_dn <- sum(vdf$cls == vol_levels[3])
pF2 <- ggplot(vdf, aes(fc, mlog, colour = cls)) +
  ggrastr::rasterise(geom_point(size = 0.3, stroke = 0), dpi = 300) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4) +
  scale_colour_manual(values = setNames(c("grey80", "#E31A1C", "#1F78B4"), vol_levels), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 2))) +
  labs(title = sprintf("Number of features = %d\nNumber Up-Regulated = %d (%.2f Percent)\nNumber Down-Regulated = %d (%.2f Percent)",
                       nrow(vdf), n_up, 100 * n_up / nrow(vdf), n_dn, 100 * n_dn / nrow(vdf)),
       x = expression(log[2] * "(Fold-Change)"), y = expression(-log[10] * "(P-adj)")) +
  theme_paper +
  theme(legend.position = c(0.75, 0.88), legend.background = element_blank(), legend.text = element_text(size = 5.5),
        plot.title = element_text(size = 7, face = "plain"))

# G: motif enrichment in peaks gained and lost in Tex, top TFs and the top FOXP motif labelled
motif_rank <- function(cut, key_lab, key_col) {
  me <- peakAnnoEnrichment(seMarker = markerTest, ArchRProj = project, peakAnnotation = "Motif", cutOff = cut)
  d <- data.frame(TF = sub("_[0-9]+$", "", rownames(me)), mlog10Padj = SummarizedExperiment::assay(me)[, 1]) %>%
    dplyr::arrange(dplyr::desc(mlog10Padj)) %>% dplyr::mutate(rank = dplyr::row_number())
  lab <- d[unique(c(1:6, which(grepl("^FOXP", d$TF))[1])), ]
  ggplot(d, aes(rank, mlog10Padj, colour = mlog10Padj)) +
    geom_point(size = 0.8) +
    ggrepel::geom_label_repel(data = lab, aes(label = TF), colour = ifelse(grepl("^FOXP", lab$TF), tex_col, "black"),
                              size = 2, label.padding = 0.1, min.segment.length = 0, nudge_x = 120, direction = "y",
                              hjust = 0, max.overlaps = Inf, segment.size = 0.2, seed = 12) +
    annotate("point", x = 0.62 * max(d$rank), y = 0.97 * max(d$mlog10Padj), colour = key_col, size = 2.5) +
    annotate("text", x = 0.65 * max(d$rank), y = 0.97 * max(d$mlog10Padj), label = key_lab, hjust = 0, size = 2) +
    scale_colour_gradientn(colours = paletteContinuous(set = "comet"), name = "mlog10Padj",
                           guide = guide_colourbar(title.position = "left", title.vjust = 0.8,
                                                   barheight = unit(2.5, "mm"), barwidth = unit(25, "mm"))) +
    labs(x = "Rank Sorted TFs Enriched", y = expression(-log[10] * "(P-adj) Motif Enrichment")) +
    theme_paper + theme(legend.position = "bottom")
}
pG2 <- patchwork::wrap_elements(full = patchwork::wrap_plots(
  motif_rank("FDR <= 0.1 & Log2FC >= 0.5", "Hyper-accessible in Tex", "#E31A1C"),
  motif_rank("FDR <= 0.1 & Log2FC <= -0.5", "Hypo-accessible in Tex", "#1F78B4"), ncol = 2))

# H: accessibility at CTLA4 and HAVCR2 with FOXP-family motif sites and differential peaks; Tex track first
tex_track <- "C1-C3 Tex"
foxp <- names(human_pwms_v2)[grepl("FOXP", names(human_pwms_v2), ignore.case = TRUE)]
foxp_hits <- motifmatchr::matchMotifs(pwms = human_pwms_v2[foxp], subject = getPeakSet(project), genome = "hg38", out = "matches")
project$TexClusters <- ifelse(project$ClustersHIV %in% tex_clusters, tex_track, as.character(project$ClustersHIV))
tracks <- plotBrowserTrack(
  ArchRProj = project, groupBy = "TexClusters", geneSymbol = c("CTLA4", "HAVCR2"),
  useGroups = c(tex_track, setdiff(cluster_levels, tex_clusters)),
  features = list(cCREs = getPeakSet(project),
                  `FOXP motifs` = getPeakSet(project)[Matrix::rowSums(SummarizedExperiment::assay(foxp_hits)) > 0],
                  DiffPeaks = getMarkers(markerTest, cutOff = "FDR <= 0.1 & abs(Log2FC) >= 1", returnGR = TRUE)$Tex),
  pal = c(setNames(tex_col, tex_track), cluster_palette[setdiff(cluster_levels, tex_clusters)]),
  sizes = c(10, 2.5, 3, 4), minCells = 50, tileSize = 500, ylim = c(0.001, 0.999), upstream = 75000, downstream = 75000)
pH2 <- patchwork::wrap_elements(full = patchwork::wrap_plots(
  patchwork::wrap_elements(full = tracks$CTLA4), patchwork::wrap_elements(full = tracks$HAVCR2), ncol = 2))

# original Figure 2 grid: A over B on the left, C in the middle, D over E on the right; F and G; H across the page
fig2_design <- c(patchwork::area(1, 1, 7, 7), patchwork::area(8, 1, 15, 7), patchwork::area(1, 8, 15, 10),
                 patchwork::area(1, 11, 9, 14), patchwork::area(10, 11, 15, 14),
                 patchwork::area(16, 1, 25, 5), patchwork::area(16, 6, 25, 14), patchwork::area(26, 1, 38, 14))
fig2 <- patchwork::wrap_plots(pA2, pB2, pC2, pD2, pE2, pF2, pG2, pH2, design = fig2_design) +
  patchwork::plot_annotation(tag_levels = "A", theme = theme_clear) &
  theme(plot.tag = element_text(face = "bold", size = 14)) & theme_clear
ggsave(file.path(fig_dir, "figure_2_tex_v2.pdf"), fig2, width = 8.5, height = 11, useDingbats = FALSE, bg = "transparent")
ggsave(file.path(fig_dir, "figure_2_tex_v2.png"), fig2, width = 8.5, height = 11, dpi = 300, bg = "transparent")

pdf(file.path(fig_dir, "figure_2_supp_4_tex_v2.pdf"), width = 8.5, height = 11, useDingbats = FALSE, bg = "transparent")
print(fig2)
print(fig)
dev.off()
