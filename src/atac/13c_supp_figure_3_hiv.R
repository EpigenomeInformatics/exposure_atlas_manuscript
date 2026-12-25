#!/usr/bin/env Rscript

#####################################################################
# 13c_supp_figure_3_hiv.R -- Supplementary Figure 3A and 3C
# chromVAR scores of the 4 Sept run (a8389a2, HIV complete) with the corrected HIV stage labels
#####################################################################

suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(chromVAR)
  library(variancePartition)
  library(ComplexHeatmap)
  library(circlize)
  library(dplyr)
  library(ggplot2)
  library(grid)
})
set.seed(12)

repo_dir <- "/scratch/icbb/igunduz/irem_github/exposure_atlas_manuscript"
save_dir <- file.path(repo_dir, "sample_annots", "cvar_diffs")
source(file.path(repo_dir, "utils", "helpers.R"))

# files of the 4 Sept run
sept_file <- function(name) {
  out <- file.path(tempdir(), name)
  cmd <- paste("git -C", shQuote(repo_dir), "show",
               shQuote(paste0("a8389a2:sample_annots/cvar_diffs/", name)), ">", shQuote(out))
  if (system(cmd) != 0) stop("git show failed for ", name)
  out
}
dev      <- readRDS(sept_file("atac_chromvar_deviations_exposure_celltype.rds"))
vp_sept  <- read.csv(sept_file("varpart_within_celltype_by_cohort.csv"))

zmat <- assay(dev, "z")
meta <- as.data.frame(colData(dev))
meta <- fix_hiv_labels(meta, sample_col = "Sample", group_col = "Condition")
meta$Condition <- sub("Influenza_d30", "Influenza_d28", meta$Condition)

# -------------------------------------------------------------------
# Panel A: mean z-score per condition and cell type (weighted by cells)
# -------------------------------------------------------------------
motifs <- c("ap1_1", "ets_2", "mef2", "nfkb_1", "prdm5", "znf53", "thap1", "hltf", "ari5a",
            "ebox_cacgtg_1", "hd_16", "znf306", "hd_12", "irf_1", "ets_1")
condition_colors <- c(
  "C19_ctrl" = "#2b8cbe", "C19_mild" = "#a1d99b", "C19_mod" = "#41ab5d", "C19_sev" = "#006d2c",
  "HIV_ctrl" = "#4F619D", "HIV_acu" = "#893368", "HIV_chr" = "#825CA3",
  "Influenza_ctrl" = "#2b8cbe", "Influenza_d3" = "#fec44f", "Influenza_d6" = "#fe9929", "Influenza_d28" = "#d95f0e",
  "OP_low" = "#9ecae1", "OP_med" = "#4292c6", "OP_high" = "#08519c"
)
colors.cv <- ChrAccR::getConfigElement("colorSchemesCont")[[".default.div"]]
col_fun <- colorRamp2(seq(-5, 5, length.out = length(colors.cv)), colors.cv)

cell_types <- sort(unique(meta$Cell_Type))
mean_z <- lapply(setNames(cell_types, cell_types), function(ct) {
  sapply(names(condition_colors), function(co) {
    i <- which(meta$Condition == co & meta$Cell_Type == ct)
    drop(zmat[motifs, i, drop = FALSE] %*% meta$nCells[i]) / sum(meta$nCells[i])
  })
})

pdf(file.path(save_dir, "supp_figure_3A_hiv_fixed.pdf"), width = 20, height = 20)
grid.newpage()
pushViewport(viewport(layout = grid.layout(4, 3)))
for (i in seq_along(cell_types)) {
  ht <- Heatmap(
    mean_z[[i]],
    name = "z-score", col = col_fun,
    top_annotation = HeatmapAnnotation(
      Condition = names(condition_colors), col = list(Condition = condition_colors),
      show_legend = FALSE, show_annotation_name = FALSE, simple_anno_size = unit(0.3, "cm")
    ),
    column_split = factor(names(condition_colors), levels = names(condition_colors)),
    cluster_column_slices = FALSE, cluster_columns = FALSE, cluster_rows = FALSE,
    column_title = cell_types[i], show_column_names = FALSE,
    row_labels = sub("_cacgtg_1", "", motifs), row_names_gp = gpar(fontsize = 12),
    show_heatmap_legend = (i == 1)
  )
  pushViewport(viewport(layout.pos.row = ceiling(i / 3), layout.pos.col = (i - 1) %% 3 + 1))
  draw(ht, newpage = FALSE)
  popViewport()
}
draw(Legend(title = "Condition", at = names(condition_colors), legend_gp = gpar(fill = condition_colors)),
     x = unit(0.99, "npc"), y = unit(0.01, "npc"), just = c("right", "bottom"))
dev.off()

# -------------------------------------------------------------------
# Panel C: HIV refitted with the corrected stages, other cohorts as in the 4 Sept run
# -------------------------------------------------------------------
hiv_subject <- c(
  hiv6 = "HIV_S1", hiv12 = "HIV_S1", hiv9 = "HIV_S1",
  hiv8 = "HIV_S2", hiv4  = "HIV_S2", hiv1 = "HIV_S2",
  hiv2 = "HIV_S3", hiv7  = "HIV_S3", hiv3 = "HIV_S3",
  hiv11 = "HIV_S4", hiv10 = "HIV_S4", hiv5 = "HIV_S4"
)
vp_hiv <- bind_rows(lapply(cell_types, function(ct) {
  idx <- which(meta$Exposure == "HIV" & meta$Cell_Type == ct)
  m <- meta[idx, ]
  m$Condition <- factor(m$Condition)
  m$Donor <- factor(unname(hiv_subject[sub("_fragments.*$", "", m$Sample)]))
  z <- zmat[, idx]
  z <- z[apply(z, 1, var) > 0, ]
  use_donor <- nlevels(m$Donor) <= 0.75 * ncol(z)
  form <- if (use_donor) ~ (1 | Condition) + (1 | Donor) else ~ (1 | Condition)
  vp <- as.data.frame(fitExtractVarPartModel(z, form, m))
  data.frame(Exposure = "HIV", Cell_Type = ct, Motif = rownames(vp), Condition = vp$Condition)
}))
vp_cc <- bind_rows(
  vp_sept %>% filter(Exposure != "HIV") %>% select(Exposure, Cell_Type, Motif, Condition),
  vp_hiv
)
write.csv(vp_cc, file.path(save_dir, "varpart_within_celltype_by_cohort_hiv_fixed.csv"), row.names = FALSE)

p_cc <- ggplot(filter(vp_cc, Cell_Type != "Plasma"), aes(x = Cell_Type, y = Condition, fill = Exposure)) +
  geom_boxplot(outlier.shape = NA, position = position_dodge(width = 0.8),
               width = 0.7, linewidth = 0.3, colour = "grey25") +
  scale_fill_manual(values = c("C19" = "#238B45", "HIV" = "#88419D",
                               "Influenza" = "#D95F0E", "OP" = "#084594"), name = NULL) +
  coord_cartesian(ylim = c(0, 0.4)) +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom") +
  labs(x = NULL, y = "Fraction of variance\nexplained by exposure")
ggsave(file.path(save_dir, "supp_figure_3C_hiv_fixed.pdf"), p_cc, width = 10, height = 4.2)
