#!/usr/bin/env Rscript

#####################################################################
# 08_C19_figure5.R
# Figure 5 (COVID-19 CD14+ monocytes) with corrected sample labels
#####################################################################

set.seed(42)
suppressPackageStartupMessages({
  library(RnBeads)
  library(ArchR)
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(methylTFR)
  library(methylTFRAnnotationHg38)
  library(LOLA)
  library(ComplexHeatmap)
  library(circlize)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(data.table)
  library(dplyr)
  library(GenomicRanges)
})
threads <- 30
data.table::setDTthreads(threads)
repo_dir <- "/scratch/icbb/igunduz/irem_github/exposure_atlas_manuscript"
source(file.path(repo_dir, "utils/rnbeads_helpers.R"))
source(file.path(repo_dir, "utils/chraccr_plots.R"))

dmr_dir <- "/icbb/projects/igunduz/DARPA_analysis/rnbeads_C19_mono_relabelled_sitelevel/"
mtfr_dir <- "/icbb/projects/igunduz/methylTFR_081124/covid_mtfr_relabelled_221226/jaspar2020_distal/"
atac_dir <- "/icbb/projects/igunduz/DARPA_analysis/chracchr_run_011023/ChrAccRuns_covid_2023-10-02/"
ds_dir <- paste0(atac_dir, "Mono_CD14/data/dsATAC_filtered/")
archr_dir <- "/icbb/projects/igunduz/archr_projects/icbb/projects/igunduz/archr_project_011023"
ctrl_pb <- "/icbb/projects/igunduz/new_covid19_pseudobulks_180924/CommercialControl_healthy.bedGraph"
sev_pb <- "/icbb/projects/igunduz/new_covid19_pseudobulks_relabelled_221226/severe_mono1.bedGraph"
out_pdf <- file.path(repo_dir, "figures/Figure5_relabelled.pdf")

cols <- c(Control = "#0072B2", Severe = "#D55E00")
mono_1 <- c("CoV_S_S15_D1", "CoV_S_S15_D7", "CoV_S_S8_D1", "CoV_S_S17_D7", "CoV_S_S17_D14", "CoV_S_S6_D1")
outliers <- c("Ctrl_1_F_White_45yo", "Ctrl_12_F_White_32yo", "Ctrl_11_M_White_57yo")
foot_tfs <- c("SPIB", "FOS::JUN", "CEBPD", "RELA")
highlight <- c("SPIB", "FOS::JUN", "FOS::JUN(var.2)", "CEBPD", "RELA")

global_peaklist <- readRDS("/icbb/projects/igunduz/DARPA_analysis/artemis_031023/rawData/regionsGR.rds") %>%
  as.data.frame() %>%
  dplyr::select(Chromosome = seqnames, Start = start, End = end)
rnb.set.annotation(type = "archr_peaks", regions = global_peaklist, assembly = "hg38")

# region table of a corrected-label run; rows match all_peaks_<mode>.csv
dmr_table <- function(mode) {
  dm <- load.rnb.diffmeth(paste0(dmr_dir, mode, "_rnbDiffMeth"))
  tab <- get.table(dm, get.comparisons(dm)[1], "archr_peaks", return.data.frame = TRUE)
  reg <- fread(paste0(dmr_dir, "all_peaks_", mode, ".csv"))
  xy <- tstrsplit(reg$region, "_", fixed = TRUE)
  data.table(Chromosome = xy[[1]], Start = as.integer(xy[[2]]), End = as.integer(xy[[3]]),
             ctrl = tab$mean.mean.g1, covid = tab$mean.mean.g2, rank = tab$combinedRank,
             fdr = tab$comb.p.adj.fdr)
}
mild <- dmr_table("mild")
sev <- dmr_table("mono1")

##################################################################################
# A. Mean methylation, control vs COVID-19
##################################################################################
density_scatter <- function(dt, xlab) {
  df <- na.omit(as.data.frame(dt[, .(covid, ctrl, fdr)]))
  df$dir <- ifelse(df$fdr < 0.05, ifelse(df$ctrl > df$covid, "Control", "Severe"), NA)
  dr <- muRtools:::densRanks(df$covid, df$ctrl)
  rho <- cor(df$covid, df$ctrl)
  ggplot(df, aes(covid, ctrl)) +
    ggrastr::rasterise(stat_density2d(geom = "tile", aes(alpha = after_stat(density)^0.25), contour = FALSE, n = 100, fill = "lightblue"), dpi = 300) +
    scale_alpha(range = c(0, 1), guide = "none") +
    ggrastr::rasterise(geom_point(data = df[dr <= ceiling(nrow(df) * 1e-4) & is.na(df$dir), ], size = 0.3, color = "black"), dpi = 300) +
    ggrastr::rasterise(geom_point(data = df[!is.na(df$dir), ], aes(color = dir), size = 0.6), dpi = 300) +
    scale_color_manual(values = cols, guide = "none") +
    annotate("text", x = 0.02, y = 0.98, label = paste0("rho == ", round(rho, 4)), parse = TRUE, hjust = 0, size = 3) +
    coord_fixed(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(x = xlab, y = "Mean-Methylation (Control)") +
    theme_classic()
}
pA <- density_scatter(mild, "Mean-Methylation (Mild)") +
  (density_scatter(sev, "Mean-Methylation (Severe)") + labs(y = NULL))

##################################################################################
# B. Chromatin accessibility vs DNA methylation change
##################################################################################
atac <- prepareDARforPlot("Mono_CD14", atac_dir, 3, "archrPeaks")
meth <- sev[, .(Chromosome, Start, End, Strand = "*", log2FC = covid - ctrl, isDiff = !is.na(fdr) & fdr < 0.05)]
comb <- prepareScatterMethAtac(atac, na.omit(meth), threshold = 10)
pB <- plotScatterL2FC(comb, y_lab = "mean-difference (METH)", x_lab = "log2Fold-Change (ATAC)", comb = "",
                      group1 = "log2FC_1", group2 = "log2FC_2", point_size = 0.5) +
  annotate("text", x = -Inf, y = Inf, label = paste0("cor. coef. = ", round(cor(comb$log2FC_1, comb$log2FC_2), 2)),
           hjust = -0.1, vjust = 1.5, size = 3) +
  guides(alpha = "none", color = guide_legend(title = NULL, ncol = 1)) +
  theme(legend.position = c(0.75, 0.15), legend.text = element_text(size = 7), axis.title = element_text(size = 11))
pB <- ggrastr::rasterise(pB, layers = "Point", dpi = 300)

##################################################################################
# C. TF motif cluster enrichment of the top 1,000 DMRs per direction
##################################################################################
# LOLA result cached; delete the rds to recompute
lola_rds <- file.path(repo_dir, "figures/figure5C_lola_top1000_dmrs.rds")
if (file.exists(lola_rds)) {
  lola <- readRDS(lola_rds)
} else {
  lola_db <- RnBeads::loadLolaDbs("/icbb/projects/share/annotations/lolaDB/hg38/")
  keep <- which(lola_db$regionAnno$collection == "TF_motif_clusters")
  lola_db$regionGRL <- lola_db$regionGRL[keep]
  lola_db$regionAnno <- lola_db$regionAnno[keep]
  gr <- makeGRangesFromDataFrame(na.omit(sev))
  ranked <- na.omit(sev)[order(rank)]
  user_sets <- GRangesList(
    hyper = makeGRangesFromDataFrame(head(ranked[covid > ctrl], 1000)),
    hypo = makeGRangesFromDataFrame(head(ranked[covid < ctrl], 1000))
  )
  lola <- as.data.table(runLOLA(user_sets, gr, lola_db, cores = threads))
  saveRDS(lola, lola_rds)
}
lola[, name := ifelse(is.na(description) | description == "", sub("\\.bed$", "", filename), description)]
lola <- lola[is.finite(oddsRatio) & oddsRatio > 0]
lola[, `:=`(log2OR = ifelse(userSet == "hypo", -1, 1) * log2(oddsRatio), q = -log10(qValue))]
lola <- lola[sign(log2OR) == ifelse(userSet == "hypo", -1, 1)]
top <- lola[q > 2][order(-q), head(.SD, 10), by = userSet]
pC <- ggplot(lola, aes(log2OR, q)) +
  geom_point(size = 0.8) +
  geom_text_repel(data = top, aes(label = name, color = userSet), size = 3, min.segment.length = 0, max.overlaps = Inf, seed = 42) +
  scale_color_manual(values = c(hypo = cols[["Control"]], hyper = cols[["Severe"]]), guide = "none") +
  labs(x = "log2(Odds-Ratio)", y = "-log10(Q-Value)", subtitle = "Hypomethylated  <->  Hypermethylated") +
  theme_classic()

##################################################################################
# D. methylTFR and chromVAR TF deviations (control vs severe)
##################################################################################
devs <- do.call(cbind, lapply(c("C19_ctrl", "C19_sev"), function(x) {
  methylTFR::deviations(readRDS(list.files(mtfr_dir, pattern = paste0("Monocyte_", x, "_"), full.names = TRUE)))
}))
colnames(devs) <- gsub("Monocyte_|\\.bedGraph", "", colnames(devs))
devs <- devs[, (grepl("^Ctrl", colnames(devs)) & !colnames(devs) %in% outliers) | colnames(devs) %in% mono_1]
cz <- readRDS(paste0(ds_dir, "chromvar_jaspar2020_101224_corrected_zscores.rds"))
rownames(cz) <- sub(".*_", "", rownames(cz))
cz <- pmin(pmax(cz[, colnames(cz) != "C19_ctrl_EV08"], -5), 5)  # EV08: only control in processing batch 720

# top 50 differential motifs (FDR < 0.1 in methylTFR or chromVAR), ranked by summed -log10 p of both modalities;
# motifs shown in E are always kept
fdr <- 0.1
n_top <- 50
mstat <- read.csv(file.path(repo_dir, "figures/c19_mono_severe_vs_control_motif_stats.csv"), stringsAsFactors = FALSE)
dir_levels <- c("Accessibility down\nmethylation up", "Accessibility up\nmethylation down",
                "Accessibility down\nmethylation down", "Accessibility up\nmethylation up")
mstat <- mstat %>%
  dplyr::filter(Motif %in% intersect(rownames(cz), rownames(devs)), mTFR_padj < fdr | cVAR_padj < fdr) %>%
  dplyr::mutate(score = -log10(mTFR_pval) - log10(cVAR_pval), keep = Motif %in% highlight) %>%
  dplyr::arrange(dplyr::desc(keep), dplyr::desc(score), dplyr::desc(abs(cVAR_diff))) %>%
  dplyr::slice_head(n = n_top) %>%
  dplyr::mutate(sig = factor(ifelse(mTFR_padj < fdr & cVAR_padj < fdr, "Both",
                                    ifelse(mTFR_padj < fdr, "methylTFR", "chromVAR")),
                             levels = c("Both", "methylTFR", "chromVAR")),
                direction = paste0("Accessibility ", ifelse(cVAR_diff < 0, "down", "up"),
                                   "\nmethylation ", ifelse(mTFR_diff > 0, "up", "down")),
                direction = factor(direction, levels = intersect(dir_levels, direction))) %>%
  dplyr::arrange(direction, cVAR_diff)
motifs <- mstat$Motif
mz <- methylTFR:::computeRowZScore(as.matrix(devs))[motifs, ]
mgrp <- ifelse(grepl("^Ctrl", colnames(mz)), "Control", "Severe")
cz <- methylTFR:::computeRowZScore(cz[motifs, ])  # row Z-scores, as for methylTFR
cgrp <- ifelse(grepl("ctrl", colnames(cz)), "Control", "Severe")

ha <- function(g) HeatmapAnnotation(Exposure = g, col = list(Exposure = cols), show_annotation_name = FALSE,
                                    show_legend = FALSE, simple_anno_size = unit(3, "mm"))
mtfr_col <- colorRamp2(seq(-4, 4, length.out = 9), muRtools::colpal.cont(9, "cptcity.arendal_temperature"))
cvar_col <- colorRamp2(c(-2, 0, 2), c("#01665E", "white", "#8C510A"))
sig_col <- c(Both = "#4D4D4D", methylTFR = "#B2ABD2", chromVAR = "#FDB863")
sig_anno <- rowAnnotation(Significant = droplevels(mstat$sig), col = list(Significant = sig_col), show_annotation_name = FALSE,
                          simple_anno_size = unit(3, "mm"), annotation_legend_param = list(Significant = list(title = "FDR < 0.1 in")))
h1 <- Heatmap(mz, name = "methylTFR\nTF Deviation\n(Z-scores)", col = mtfr_col, top_annotation = ha(mgrp), left_annotation = sig_anno,
              column_split = factor(mgrp, levels = names(cols)), cluster_column_slices = FALSE, cluster_rows = TRUE, cluster_row_slices = FALSE,
              row_dend_side = "left", row_dend_width = unit(15, "mm"), row_split = mstat$direction, row_title_gp = gpar(fontsize = 9),
              show_row_names = FALSE, show_column_names = FALSE, column_title = NULL)
h2 <- Heatmap(cz, name = "chromVAR\nTF Deviation\n(Z-scores)", col = cvar_col, top_annotation = ha(cgrp),
              column_split = factor(cgrp, levels = names(cols)), cluster_column_slices = FALSE, show_column_names = FALSE, column_title = NULL,
              row_names_gp = gpar(fontsize = 8, col = ifelse(rownames(cz) %in% highlight, "red", "black")))
exp_lgd <- Legend(labels = names(cols), legend_gp = gpar(fill = cols), title = "Exposure")
pdf(file.path(repo_dir, "figures/Figure5D_heatmaps.pdf"), width = 9, height = 10)
draw(h1 + h2, ht_gap = unit(8, "mm"), annotation_legend_list = list(exp_lgd), merge_legend = TRUE)
dev.off()

##################################################################################
# E. Chromatin accessibility and DNA methylation footprints
##################################################################################
addArchRThreads(threads = threads)
# loadArchRProject without its stop on deleted group coverages
load_archr <- function(path) {
  proj <- recoverArchRProject(readRDS(file.path(path, "Save-ArchR-Project.rds")))
  old <- getOutputDirectory(proj)
  new <- normalizePath(path)
  proj@sampleColData$ArrowFiles <- file.path(new, "ArrowFiles", basename(proj@sampleColData$ArrowFiles))
  for (i in seq_along(proj@peakAnnotation)) for (k in c("Positions", "Matches")) {
    if (!is.null(proj@peakAnnotation[[i]][[k]])) proj@peakAnnotation[[i]][[k]] <- gsub(old, new, proj@peakAnnotation[[i]][[k]])
  }
  if (!is.null(proj@peakSet) && !is.null(S4Vectors::metadata(proj@peakSet)$bgdPeaks)) {
    S4Vectors::metadata(proj@peakSet)$bgdPeaks <- gsub(old, new, S4Vectors::metadata(proj@peakSet)$bgdPeaks)
  }
  cov <- lapply(proj@projectMetadata$GroupCoverages, function(z) {
    z$coverageMetadata$File <- gsub(old, new, z$coverageMetadata$File)
    z
  })
  proj@projectMetadata$GroupCoverages <- Filter(function(z) all(file.exists(z$coverageMetadata$File)), cov)
  proj@projectMetadata$outputDirectory <- new
  proj
}
proj <- load_archr(archr_dir)
proj <- proj[proj$cellNames[proj$ClusterCellTypes %in% c("Mono_CD14", "Mono_CD16") &
                              proj$sample_exposure_group %in% c("C19_sev", "C19_ctrl")], ]
pos <- getPositions(proj, name = "jaspar2020")
arch_name <- sapply(foot_tfs, function(tf) {
  if (tf %in% names(pos)) tf else grep(paste0("^", gsub("::", "..", tf, fixed = TRUE), "_[0-9]+$"), names(pos), value = TRUE)[1]
})
proj <- addGroupCoverages(ArchRProj = proj, groupBy = "sample_exposure_group", force = TRUE)
se_foot <- getFootprints(ArchRProj = proj, positions = pos[arch_name], groupBy = "sample_exposure_group")

atac_foot <- function(tf) {
  m <- assay(se_foot, arch_name[[tf]])
  rd <- rowData(se_foot)
  fp <- m[rd$type == "footprint", ]
  bias <- m[rd$type == "bias", ]
  x <- rd$x[rd$type == "footprint"]
  idx <- abs(x) >= max(abs(x)) - 50
  # as ArchR plotFootprints: flank-normalise each pseudo-replicate, divide by bias, average per group
  ratio <- t(t(fp) / colMeans(fp[idx, ])) / t(t(bias) / colMeans(bias[idx, ]))
  grp <- ifelse(colData(se_foot)$Group == "C19_ctrl", "Control", "Severe")
  df <- rbindlist(lapply(names(cols), function(g) data.table(x = x, y = rowMeans(ratio[, grp == g, drop = FALSE]), group = g)))
  ggplot(df[abs(x) <= 250], aes(x, y, color = group)) +
    geom_line(linewidth = 0.4) +
    scale_color_manual(values = cols, guide = "none") +
    labs(x = "Distance to motif center (bp)", y = "Tn5 Bias Divided\nNormalized Insertions",
         title = tf, subtitle = "Chromatin Accessibility Footprint") +
    theme_classic()
}

gcfreqs <- getGCfreq(motifSet = "jaspar2020_distal")
tf_bindsites <- getTFbindsites(motifSet = "jaspar2020")
gc_dist <- readRDS("/icbb/projects/igunduz/annotation/genome_wide_GC.RDS")
enhancer <- readRDS("/icbb/projects/share/annotations/distal_regions.RDS")
methylomes <- list(Control = readMethylome(ctrl_pb, type = "bismarkcytosine", 1),
                   Severe = readMethylome(sev_pb, type = "bismarkcytosine", 1))

meth_foot <- function(tf) {
  df <- rbindlist(lapply(names(methylomes), function(g) {
    pd <- plotExpectedFootprint(tf, tf_bindsites, methylomes[[g]], sample_name = g, gc_dist = gc_dist,
                                gcfreqs = gcfreqs, enhancer = enhancer, returnPlotData = TRUE)$plotDF
    d <- pd[, .(y = avg_methyl[type == "Observed"] / avg_methyl[type == "Expected"]), by = x]
    d[, y := y / mean(y[abs(x) >= max(abs(x)) - 50], na.rm = TRUE)]
    d[, group := g]
  }))
  ggplot(df[abs(x) <= 200], aes(x, y, color = group)) +
    geom_line(linewidth = 0.4) +
    scale_color_manual(values = cols, name = NULL) +
    labs(x = "Distance to motif center (bp)", y = "Methylation Level\n(Observed divided Expected)",
         title = " ", subtitle = "DNA Methylation Footprint") +
    theme_classic()
}
pE <- wrap_plots(lapply(foot_tfs, function(tf) atac_foot(tf) + meth_foot(tf)), ncol = 2) +
  plot_layout(guides = "collect") & theme(legend.position = "right")

##################################################################################
# Assemble
##################################################################################
top_row <- wrap_plots(
  A = wrap_elements(full = pA) + labs(tag = "A"),
  B = wrap_elements(full = pB) + labs(tag = "B"),
  C = wrap_elements(full = pC) + labs(tag = "C"),
  design = "AABC"
) & theme(plot.tag = element_text(size = 28, face = "bold"))
tag <- function(x) grid.text(x, x = unit(2, "mm"), y = unit(1, "npc") - unit(2, "mm"), just = c("left", "top"),
                             gp = gpar(fontsize = 28, fontface = "bold"))

pdf(out_pdf, width = 16, height = 21)
grid.newpage()
pushViewport(viewport(layout = grid.layout(3, 1, heights = unit(c(1, 2.3, 1.6), "null"))))
print(top_row, vp = viewport(layout.pos.row = 1), newpage = FALSE)
pushViewport(viewport(layout.pos.row = 2))
draw(h1 + h2, ht_gap = unit(8, "mm"), annotation_legend_list = list(exp_lgd), merge_legend = TRUE, newpage = FALSE,
     padding = unit(c(2, 12, 2, 2), "mm"))
tag("D")
upViewport()
pushViewport(viewport(layout.pos.row = 3))
print(pE, vp = viewport(x = 0.515, width = 0.97), newpage = FALSE)
tag("E")
upViewport()
dev.off()

#####################################################################
