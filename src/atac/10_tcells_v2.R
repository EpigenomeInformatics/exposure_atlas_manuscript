#!/usr/bin/env Rscript

#####################################################################
# 10_tcells_v2.R
# Created on 18-12-2026 by Irem B. Gunduz
# Tex sections of 10_tcells.R with Tex = C2, C3 (clusters passing the exhaustion signature)
#####################################################################

## Load Libraries
set.seed(42)
suppressPackageStartupMessages({
  library(dplyr)
  library(ArchR)
  library(ggplot2)
  library(tidyr)
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(chromVARmotifs)
})

addArchRThreads(threads = 30)
fig_dir <- "/scratch/icbb/igunduz/irem_github/exposure_atlas_manuscript/figures/"
outputDir <- "/icbb/projects/igunduz/archr_projects/icbb/projects/igunduz/archr_project_011023/"
# cached project from 10_tcells.R (peak set, motif annotations); not rebuilt or saved here
project <- readRDS(file.path(outputDir, "hiv_tcell_project.rds"))

tex_clusters <- c("C2", "C3")

sample_files <- c(
  "hiv6_fragments.tsv.gz", "hiv12_fragments.tsv.gz", "hiv9_fragments.tsv.gz",
  "hiv8_fragments.tsv.gz", "hiv4_fragments.tsv.gz", "hiv1_fragments.tsv.gz",
  "hiv2_fragments.tsv.gz", "hiv7_fragments.tsv.gz", "hiv3_fragments.tsv.gz",
  "hiv11_fragments.tsv.gz", "hiv10_fragments.tsv.gz", "hiv5_fragments.tsv.gz"
)
subject_info <- rep(c("sub1", "sub2", "sub3", "sub4"), each = 3)
time_point <- rep(c("pre", "acute", "chronic"), times = 4)
sample_to_subject <- setNames(subject_info, sample_files)
sample_to_timepoint <- setNames(time_point, sample_files)

colorPalette <- c("sub1" = "#6A1B9A", "sub2" = "#EA80FC", "sub3" = "#EF7E23", "sub4" = "#ffbb00")

df <- getEmbedding(project, embedding = "UMAP_HIV", returnDF = TRUE)
df$Sample <- sapply(strsplit(rownames(df), "#"), `[`, 1)
df$Subject <- sample_to_subject[df$Sample]
df$TimePoint <- sample_to_timepoint[df$Sample]
df$Clusters <- project$ClustersHIV

#####################################################################
# HIV Stage/exhaustion associations
#####################################################################

df$Status <- ifelse(df$Clusters %in% tex_clusters, "Tex", "Other")

subj_prop <- df %>%
  dplyr::group_by(Subject, TimePoint) %>%
  dplyr::summarise(
    n_tex   = sum(Status == "Tex"),
    n_total = dplyr::n(),
    .groups = "drop"
  ) %>%
  dplyr::mutate(tex_prop = n_tex / n_total)

subj_prop_wide <- subj_prop %>%
  dplyr::select(Subject, TimePoint, tex_prop) %>%
  tidyr::pivot_wider(names_from = TimePoint, values_from = tex_prop)

write.csv(subj_prop_wide,
          file = paste0(fig_dir, "tex_v2_proportion_per_subject.csv"),
          row.names = FALSE)

# paired subject-level tests across stages (N = 4): Wilcoxon signed-rank and paired t-test
run_subject_level_paired <- function(wide, g1, g2) {
  x <- wide[[g1]]
  y <- wide[[g2]]
  keep <- is.finite(x) & is.finite(y)
  x <- x[keep]; y <- y[keep]
  wt <- suppressWarnings(wilcox.test(x, y, paired = TRUE))
  tt <- suppressWarnings(t.test(x, y, paired = TRUE))
  data.frame(
    Comparison   = paste(g1, "vs", g2),
    n_subjects   = length(x),
    mean_diff    = round(mean(y - x), 4),
    Wilcoxon_P   = signif(wt$p.value, 3),
    Paired_t_P   = signif(tt$p.value, 3)
  )
}

subject_level_results <- rbind(
  run_subject_level_paired(subj_prop_wide, "pre",   "acute"),
  run_subject_level_paired(subj_prop_wide, "acute", "chronic"),
  run_subject_level_paired(subj_prop_wide, "pre",   "chronic")
)

write.csv(subject_level_results,
          file = paste0(fig_dir, "tex_v2_subject_level_test.csv"),
          row.names = FALSE)

subj_prop_plot <- subj_prop %>%
  dplyr::mutate(Stage = factor(TimePoint, levels = c("pre", "acute", "chronic")))

tex_traj <- ggplot(subj_prop_plot,
                   aes(x = Stage, y = tex_prop, color = Subject, group = Subject)) +
  geom_line(size = 1) +
  geom_point(size = 3) +
  labs(x = "Stage", y = "Tex proportion (per subject)") +
  theme_classic() +
  theme(legend.position = "bottom") +
  scale_color_manual(values = colorPalette)

ggsave(tex_traj, file = paste0(fig_dir, "tex_v2_proportion_trajectory.pdf"),
       width = 6, height = 5)

# mean gene-activity of lineage/Treg markers in Tex vs Other
lineage_treg_genes <- c("CD8A", "CD8B", "CD4", "FOXP3", "IL2RA")
gsm <- getMatrixFromProject(project, useMatrix = "GeneScoreMatrix")
gs_rownames <- rowData(gsm)$name
want <- intersect(lineage_treg_genes, gs_rownames)
gs_sub <- assay(gsm)[match(want, gs_rownames), , drop = FALSE]
rownames(gs_sub) <- want
status_vec <- ifelse(as.character(project$ClustersHIV)[match(colnames(gsm), project$cellNames)] %in% tex_clusters,
                     "Tex", "Other")
tex_summary <- t(sapply(want, function(g) tapply(gs_sub[g, ], status_vec, mean)))
write.csv(as.data.frame(tex_summary),
          file = paste0(fig_dir, "tex_v2_lineage_treg_meanactivity.csv"))

#####################################################################
# Marker testing
#####################################################################
project$TexClusters <- ifelse(project$ClustersHIV %in% tex_clusters, "Tex", project$ClustersHIV)
project$Status <- ifelse(project$ClustersHIV %in% tex_clusters, "Tex", "Other")

markerTest <- getMarkerFeatures(
  ArchRProj = project,
  useMatrix = "PeakMatrix",
  groupBy = "Status",
  testMethod = "wilcoxon",
  bias = c("TSSEnrichment", "log10(nFrags)"),
  useGroups = c("Tex"),
  bgdGroups = "Other"
)

pv <- plotMarkers(seMarker = markerTest, name = "Tex", cutOff = "FDR <= 0.1 & abs(Log2FC) >= 1", plotAs = "Volcano")
ggsave(pv, file = paste0(fig_dir, "tex_v2_marker_volcano.pdf"), width = 6, height = 5)

motifsUp <- peakAnnoEnrichment(
  seMarker = markerTest,
  ArchRProj = project,
  peakAnnotation = "Motif",
  cutOff = "FDR <= 0.1 & Log2FC >= 0.5"
)
df <- data.frame(TF = rownames(motifsUp), mlog10Padj = assay(motifsUp)[, 1])
df <- df[order(df$mlog10Padj, decreasing = TRUE), ]
df$rank <- seq_len(nrow(df))
write.csv(df, paste0(fig_dir, "tex_v2_motif_enrichment_up.csv"), row.names = FALSE)

ggUp <- ggplot(df, aes(rank, mlog10Padj, color = mlog10Padj)) +
  geom_point(size = 1) +
  ggrepel::geom_label_repel(
    data = df[rev(seq_len(30)), ], aes(x = rank, y = mlog10Padj, label = TF),
    size = 1.5,
    nudge_x = 2,
    color = "black"
  ) + theme_ArchR() +
  ylab("-log10(P-adj) Motif Enrichment") +
  xlab("Rank Sorted TFs Enriched") +
  scale_color_gradientn(colors = paletteContinuous(set = "comet"))

ggsave(ggUp, file = paste0(fig_dir, "tex_v2_motif_enrichment.pdf"), width = 6, height = 5)

motifsDo <- peakAnnoEnrichment(
  seMarker = markerTest,
  ArchRProj = project,
  peakAnnotation = "Motif",
  cutOff = "FDR <= 0.1 & Log2FC <= -0.5"
)
df <- data.frame(TF = rownames(motifsDo), mlog10Padj = assay(motifsDo)[, 1])
df <- df[order(df$mlog10Padj, decreasing = TRUE), ]
df$rank <- seq_len(nrow(df))
write.csv(df, paste0(fig_dir, "tex_v2_motif_enrichment_down.csv"), row.names = FALSE)

ggDo <- ggplot(df, aes(rank, mlog10Padj, color = mlog10Padj)) +
  geom_point(size = 1) +
  ggrepel::geom_label_repel(
    data = df[rev(seq_len(30)), ], aes(x = rank, y = mlog10Padj, label = TF),
    size = 1.5,
    nudge_x = 2,
    color = "black"
  ) + theme_ArchR() +
  ylab("-log10(FDR) Motif Enrichment") +
  xlab("Rank Sorted TFs Enriched") +
  scale_color_gradientn(colors = paletteContinuous(set = "comet"))

ggsave(ggDo, file = paste0(fig_dir, "tex_v2_motif_depletion.pdf"), width = 6, height = 5)

#####################################################################

data("human_pwms_v2")
motifs <- human_pwms_v2
foxp <- names(motifs)[grepl("FOXP", names(motifs), ignore.case = TRUE)]

motif_positions <- motifmatchr::matchMotifs(
  pwms = motifs[foxp],
  subject = getPeakSet(project),
  genome = "hg38",
  out = "matches"
)
diff_peaks_gr <- getMarkers(markerTest, cutOff = "FDR <= 0.1 & abs(Log2FC) >= 1", returnGR = TRUE)$Tex
write.csv(as.data.frame(diff_peaks_gr), paste0(fig_dir, "tex_v2_diff_peaks_FDR0.1_LFC1.csv"), row.names = FALSE)

foxp_any <- Reduce(`|`, lapply(seq_len(ncol(motif_positions)), function(j) assay(motif_positions)[, j]))
foxp_family_peaks <- getPeakSet(project)[foxp_any]

peaks_matched <- list(
  cCREs       = getPeakSet(project),
  FOXP_family = foxp_family_peaks,
  DiffPeaks   = diff_peaks_gr
)

plot <- plotBrowserTrack(
  ArchRProj = project,
  features = peaks_matched,
  minCells = 50,
  tileSize = 500,
  geneSymbol = c("CTLA4", "HAVCR2"),
  ylim = c(0.001, 0.999),
  upstream = 75000,
  downstream = 75000,
  groupBy = "TexClusters",
  pal = c("C1" = "#B22222", "C4" = "#8E44AD", "C5" = "#E67E22", "C6" = "#F1C40F", "Tex" = "#27AE60")
)

plotPDF(
  plotList = plot,
  name = "Plot-Motif-HIV-CD8T-FOXPfamily_v2.pdf",
  ArchRProj = project,
  addDOC = FALSE, width = 5, height = 5
)
