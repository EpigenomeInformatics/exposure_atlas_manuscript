#!/usr/bin/env Rscript

#####################################################################
# 09_C19_supp_figure5.R
# Supplementary Figure 5 (COVID-19 CD14+ monocytes) with corrected sample labels
#####################################################################

set.seed(42)
suppressPackageStartupMessages({
  library(ArchR)
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(methylTFR)
  library(methylTFRAnnotationHg38)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(data.table)
  library(dplyr)
})
threads <- 30
data.table::setDTthreads(threads)
repo_dir <- "/scratch/icbb/igunduz/irem_github/exposure_atlas_manuscript"

mtfr_dir <- "/icbb/projects/igunduz/methylTFR_081124/covid_mtfr_relabelled_221226/jaspar2020_distal/"
ds_dir <- "/icbb/projects/igunduz/DARPA_analysis/chracchr_run_011023/ChrAccRuns_covid_2023-10-02/Mono_CD14/data/dsATAC_filtered/"
archr_dir <- "/icbb/projects/igunduz/archr_projects/icbb/projects/igunduz/archr_project_011023"
ctrl_pb <- "/icbb/projects/igunduz/new_covid19_pseudobulks_180924/CommercialControl_healthy.bedGraph"
sev_pb <- "/icbb/projects/igunduz/new_covid19_pseudobulks_relabelled_221226/severe_mono1.bedGraph"
out_pdf <- file.path(repo_dir, "figures/Supp_Figure5_relabelled.pdf")

cols <- c(Control = "#0072B2", Severe = "#D55E00")
mono_1 <- c("CoV_S_S15_D1", "CoV_S_S15_D7", "CoV_S_S8_D1", "CoV_S_S17_D7", "CoV_S_S17_D14", "CoV_S_S6_D1")
outliers <- c("Ctrl_1_F_White_45yo", "Ctrl_12_F_White_32yo", "Ctrl_11_M_White_57yo")
foot_tfs <- c("CEBPA", "FOSB::JUN", "CREB1", "JUN", "REL", "SPIC")
user_target_list <- c(
  "BHLHE23", "SPDEF", "SOX10", "EVX1", "MSGN1", "HOXC11", "HOXC12", "SOX12", "GLI3", "KLF3",
  "MEF2B", "HOXD8", "HOXA7", "HOXB8", "ZBTB7C", "TFAP2A", "RUNX2", "HOXD10", "HOXD12",
  "HOXD11", "HOXC9", "HOXB9", "HOXC10", "TFAP2A(var.3)", "ZNF263", "HOXD4", "HOXB4", "HOXB6",
  "ZFP57", "RELB", "PBX1", "REL", "RELA", "BACH2(var.2)", "CEBPD", "CEBPG(var.2)", "JUN",
  "FOS::JUN(var.2)", "ZNF528", "FOSL1::JUND(var.2)", "ETV1", "ELF1", "ELF5", "GABPA", "ELF3",
  "FOSL2::JUND(var.2)", "JUNB(var.2)", "CREM", "JUN::JUNB(var.2)", "JDP2(var.2)", "ATF7",
  "FOSL2::JUN(var.2)", "FOSL2::JUNB(var.2)", "FOSB::JUN", "FOSB::JUNB(var.2)", "FOSL1::JUN(var.2)",
  "JUND(var.2)", "ETV4", "EWSR1-FLI1", "ETV6", "E2F1", "E2F4", "GFI1", "CUX2", "CUX1",
  "NFIA", "TEAD1", "TEAD3", "TEAD2", "TEAD4", "MAZ", "E2F2", "PAX7", "ESX1", "ATF2",
  "HOXA9", "ZBTB32", "EBF3", "ZBED1", "IKZF1", "EHF", "NFKB1", "NFKB2", "POU1F1", "DMRTC2",
  "TP53", "DMRT3", "DMRTA2", "PLAGL2", "IRF1", "ZKSCAN5", "SPI1", "SPIB", "SPIC",
  "ZNF652", "GBX1", "OSR2", "NR1I3", "HNF4G", "HNF4A"
)

##################################################################################
# B. methylTFR vs chromVAR change (severe mono1 - control)
##################################################################################
devs <- do.call(cbind, lapply(c("C19_ctrl", "C19_sev"), function(x) {
  methylTFR::deviations(readRDS(list.files(mtfr_dir, pattern = paste0("Monocyte_", x, "_"), full.names = TRUE)))
}))
colnames(devs) <- gsub("Monocyte_|\\.bedGraph", "", colnames(devs))
devs <- devs[, (grepl("^Ctrl", colnames(devs)) & !colnames(devs) %in% outliers) | colnames(devs) %in% mono_1]
mz <- methylTFR:::computeRowZScore(as.matrix(devs))
mgrp <- ifelse(grepl("^Ctrl", colnames(mz)), "Control", "Severe")

cz <- readRDS(paste0(ds_dir, "chromvar_jaspar2020_101224_corrected_zscores.rds"))
rownames(cz) <- sub(".*_", "", rownames(cz))
cz <- pmin(pmax(cz, -5), 5)
cgrp <- ifelse(grepl("ctrl", colnames(cz)), "Control", "Severe")

motifs <- intersect(rownames(mz), rownames(cz))
wilcox_p <- function(mat, grp) apply(mat, 1, function(x) wilcox.test(x[grp == "Control"], x[grp == "Severe"], exact = FALSE)$p.value)
df <- data.frame(
  Motif = motifs,
  mTFR_diff = rowMeans(mz[motifs, mgrp == "Severe"]) - rowMeans(mz[motifs, mgrp == "Control"]),
  cVAR_diff = rowMeans(cz[motifs, cgrp == "Severe"]) - rowMeans(cz[motifs, cgrp == "Control"]),
  mTFR_p = wilcox_p(mz[motifs, ], mgrp),
  cVAR_p = wilcox_p(cz[motifs, ], cgrp)
)
sig_m <- df$mTFR_p < 0.05
sig_c <- df$cVAR_p < 0.05
df$Status <- factor(ifelse(sig_m & sig_c, "Differential in both", ifelse(sig_c, "Differential in cVAR",
                    ifelse(sig_m, "Differential in mTFR", "Not Differential"))),
                    levels = c("Differential in both", "Differential in cVAR", "Differential in mTFR", "Not Differential"))
df$Label <- ifelse(df$Status != "Not Differential" & df$Motif %in% user_target_list, df$Motif, "")
df$red <- grepl("^(CEBP|FOS|JUN|REL|SPI)", df$Motif)
r <- cor(df$mTFR_diff, df$cVAR_diff)

pB <- ggplot(df, aes(mTFR_diff, cVAR_diff)) +
  geom_point(aes(color = Status), size = 1.8, alpha = 0.9) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_text_repel(data = df[df$Label != "", ], aes(label = Label), color = ifelse(df$red[df$Label != ""], "red", "black"),
                  size = 2.3, max.overlaps = Inf, segment.color = NA, seed = 42) +
  annotate("text", x = Inf, y = Inf, label = sprintf("R: %.2f", r), hjust = 1.5, vjust = 2, size = 3.5) +
  scale_color_manual(values = c("Differential in both" = "#A95A52", "Differential in cVAR" = "#649A6C",
                                "Differential in mTFR" = "#4A588A", "Not Differential" = "#DCE0E5"), name = NULL) +
  labs(x = "mTFR z-score difference (Severe - Control)", y = "chromVAR z-score difference (Severe - Control)") +
  guides(color = guide_legend(nrow = 2)) +
  theme_classic() +
  theme(legend.position = "bottom")

##################################################################################
# C. Chromatin accessibility and DNA methylation footprints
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
  d <- rbindlist(lapply(names(cols), function(g) data.table(x = x, y = rowMeans(ratio[, grp == g, drop = FALSE]), group = g)))
  ggplot(d[abs(x) <= 250], aes(x, y, color = group)) +
    geom_line(linewidth = 0.4) +
    scale_color_manual(values = cols, name = NULL) +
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
  d <- rbindlist(lapply(names(methylomes), function(g) {
    pd <- plotExpectedFootprint(tf, tf_bindsites, methylomes[[g]], sample_name = g, gc_dist = gc_dist,
                                gcfreqs = gcfreqs, enhancer = enhancer, returnPlotData = TRUE)$plotDF
    o <- pd[, .(y = avg_methyl[type == "Observed"] / avg_methyl[type == "Expected"]), by = x]
    o[, y := y / mean(y[abs(x) >= max(abs(x)) - 50], na.rm = TRUE)]
    o[, group := g]
  }))
  ggplot(d[abs(x) <= 200], aes(x, y, color = group)) +
    geom_line(linewidth = 0.4) +
    scale_color_manual(values = cols, name = NULL) +
    labs(x = "Distance to motif center (bp)", y = "Methylation Level\n(Observed divided Expected)",
         title = " ", subtitle = "DNA Methylation Footprint") +
    theme_classic()
}
foot <- lapply(foot_tfs, function(tf) list(atac_foot(tf), meth_foot(tf)))
names(foot) <- foot_tfs

##################################################################################
# Assemble: B top left, CEBPA and FOSB::JUN below it, CREB1, JUN, REL, SPIC on the right
##################################################################################
layout <- "
BBCD
BBEF
GHIJ
KLMN
"
fig <- wrap_plots(
  B = pB + labs(tag = "B"),
  C = foot$CREB1[[1]] + labs(tag = "C"), D = foot$CREB1[[2]],
  E = foot$JUN[[1]], F = foot$JUN[[2]],
  G = foot$CEBPA[[1]], H = foot$CEBPA[[2]],
  I = foot$REL[[1]], J = foot$REL[[2]],
  K = foot[["FOSB::JUN"]][[1]], L = foot[["FOSB::JUN"]][[2]],
  M = foot$SPIC[[1]], N = foot$SPIC[[2]],
  design = layout
) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", plot.tag = element_text(size = 22, face = "bold"),
        plot.title = element_text(face = "bold", size = 10), plot.subtitle = element_text(size = 8),
        axis.title = element_text(size = 8))
ggsave(out_pdf, fig, width = 14, height = 15)

#####################################################################
