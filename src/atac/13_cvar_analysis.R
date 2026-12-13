#!/usr/bin/env Rscript

#####################################################################
# 13_cvar_analysis.R
# Created by IBG on 03-11-2025
# Corrected and Updated
#####################################################################

suppressPackageStartupMessages({
  library(ArchR)
  library(dplyr)
  library(ggplot2)
  library(chromVAR)
  library(stringr)
  library(ComplexHeatmap)
  library(circlize)
  library(stringr)
  library(grid)
  library(RColorBrewer)
})
set.seed(12)
addArchRThreads(threads = 30)

# -------------------------------------------------------------------
# 1. Setup and Load Project
# -------------------------------------------------------------------
outputDir <- "/icbb/projects/igunduz/archr_projects/icbb/projects/igunduz/archr_project_011023/"
source("/scratch/icbb/igunduz/irem_github/exposure_atlas_manuscript/utils/archr_utils.R")
source("/scratch/icbb/igunduz/irem_github/exposure_atlas_manuscript/utils/helpers.R")
project <- loadArchRProjectForce(outputDir)
# HIV stage fix, in memory only (utils/helpers.R)
project <- fix_hiv_labels_project(project)
save_dir <- "/scratch/icbb/igunduz/irem_github/exposure_atlas_manuscript/sample_annots/cvar_diffs"
if (!dir.exists(save_dir)) dir.create(save_dir, recursive = TRUE)

# Define Colors and Valid Cell Types 
cell_type_colors <- c(
  "B_mem" = "#AE017E",
  "B_naive" = "#F768A1",
  "DC" = "#67000D",
  "Mono_CD14" = "#FE9929",
  "Mono_CD16" = "#CC4C02",
  "NK_CD16" = "#A65628",
  "Plasma" = "#A106BD",
  "T_mait" = "#41B6C4",
  "T_mem_CD4" = "#4292c6",
  "T_mem_CD8" = "#0074cc",
  "T_mix" = "#888FB5",
  "T_naive" = "#C7E9B4"
)
names(cell_type_colors) <- names(cell_type_colors)

# -------------------------------------------------------------------
# 2. Create Pseudo-bulk and Deviations Object
# -------------------------------------------------------------------
# Re-create pseudo-bulk samples
exposure_cell <- paste0(project$sample_exposure_group, "_", project$ClusterCellTypes, "_", project$Sample)

project <- addCellColData(
  ArchRProj = project, data = exposure_cell,
  name = "exposure_cell", cells = project$cellNames,
  force = TRUE
)

# Get the chromVAR matrix
pseudo_chrom <- ArchR::getGroupSE(project, "altiusMatrix", groupBy = "exposure_cell", divideN = TRUE)

# Select z-scores and create chromVAR object
seZ <- pseudo_chrom[rowData(pseudo_chrom)$seqnames == "z", ]
zmat <- assay(seZ)
rownames(zmat) <- rowData(seZ)$name
devmat <- zmat

se_dev <- SummarizedExperiment(
  assays = SimpleList(deviations = devmat, z = zmat),
  rowData = DataFrame(
    name = rowData(seZ)$name,
    fractionMatches = rep(NA, nrow(seZ)),
    fractionBackgroundOverlap = rep(NA, nrow(seZ))
  ),
  colData = colData(seZ)
)
dev <- as(se_dev, "chromVARDeviations")

# -------------------------------------------------------------------
# 3. Metadata parsing
# -------------------------------------------------------------------
cn <- colnames(dev)

# A. Extract condition
colData(dev)$Condition <- str_extract(cn, "^[^_]+_[^_]+")
colData(dev)$Exposure <- str_extract(cn, "^[^_]+")

# B. Clean the remaining string to extract CellType and Sample
# Remove the Condition prefix
remainder <- str_remove(cn, paste0(colData(dev)$Condition, "_"))
# Remove file extension
remainder <- str_remove(remainder, "\\.tsv\\.gz$")
# Remove the _Bei tag if it exists in the middle
remainder <- str_replace(remainder, "_Bei_", "_")

# C. Match cell types
colData(dev)$Cell_Type <- NA_character_
colData(dev)$Sample <- NA_character_

for (ct in names(cell_type_colors)) {
  # match cell type at the start of the remainder
  pattern <- paste0("^", ct, "_")
  
  # Find indices where this cell type matches
  matches <- str_detect(remainder, pattern)
  
  # Assign Cell Type
  colData(dev)$Cell_Type[matches] <- ct
  
  # Extract Sample (remove the cell type + underscore from the remainder)
  colData(dev)$Sample[matches] <- str_remove(remainder[matches], pattern)
}

# Verify no NAs remain
if (sum(is.na(colData(dev)$Cell_Type)) > 0) {
  warning("Some Cell Types resulted in NA. Check 'names(cell_type_colors)' list against these names:")
  print(head(remainder[is.na(colData(dev)$Cell_Type)]))
}

# Save the cleaned object
saveRDS(dev, file = file.path(save_dir, "/atac_chromvar_deviations_exposure_celltype.rds"))
dev <- readRDS(file.path(save_dir, "/atac_chromvar_deviations_exposure_celltype.rds"))

# -------------------------------------------------------------------
# 4. Differential Analysis (Per Comparison AND Per Cell Type)
# -------------------------------------------------------------------

raw_comps <- c(
  "HIV_ctrl vs HIV_chr",
  "HIV_ctrl vs HIV_acu",
  "Influenza_d3 vs Influenza_ctrl",
  "Influenza_d30 vs Influenza_ctrl",
  "Influenza_d6 vs Influenza_ctrl",
  "OP_high vs OP_low",
  "OP_high vs OP_med",
  "OP_med vs OP_low",
  "C19_mild vs C19_ctrl",
  "C19_mod vs C19_ctrl",
  "C19_sev vs C19_ctrl"
)

results_list <- list()

# Outer Loop: Comparisons
for(comp_str in raw_comps) {
  
  parts <- str_split(comp_str, " vs ")[[1]]
  group1 <- parts[1]
  group2 <- parts[2]
  
  print(paste0("Processing comparison: ", comp_str))
  
  # Inner Loop: Cell Types
  for(ct in names(cell_type_colors)) {
    
    # Subset: Specific Exposure Groups AND Specific Cell Type
    subset_mask <- (colData(dev)$Condition %in% c(group1, group2)) & 
                   (colData(dev)$Cell_Type == ct)
    
    dev_sub <- dev[, subset_mask]
    
    # require >1 sample per group
    n_g1 <- sum(colData(dev_sub)$Condition == group1)
    n_g2 <- sum(colData(dev_sub)$Condition == group2)
    
    if(n_g1 > 1 && n_g2 > 1) {
      
      # Run Differential Deviations
      tryCatch({
        diff_res <- differentialDeviations(dev_sub, groups = "Condition")
        
        # Add Metadata
        diff_res$Motif_ID <- rownames(diff_res)
        diff_res$Comparison <- paste0(group1, "_vs_", group2)
        diff_res$Group1 <- group1
        diff_res$Group2 <- group2
        diff_res$Cell_Type <- ct # label with the cell type
        
        # Store in list
        list_name <- paste0(group1, "_vs_", group2, "_", ct)
        results_list[[list_name]] <- diff_res
        
      }, error = function(e) {
        message(paste("Skipping", comp_str, "for", ct, "- Error or insufficient variance."))
      })
      
    } else {
      message(paste("Skipping", comp_str, "for", ct, "- Insufficient samples (", n_g1, "vs", n_g2, ")"))
    }
  }
}

# Merge and Save
if(length(results_list) > 0) {
  final_merged_results <- do.call(rbind, results_list)
  saveRDS(final_merged_results, file.path(save_dir, "all_exposures_celltype_differential_deviations_merged.rds"))
} else {
  warning("No differential results were generated.")
}

# -------------------------------------------------------------------
# 4b. Motif collection robustness: Altius vs JASPAR 2020 (R2)
# -------------------------------------------------------------------
fig_dir <- "/scratch/icbb/igunduz/irem_github/exposure_atlas_manuscript/figures"
Sys.setenv(HDF5_USE_FILE_LOCKING = "FALSE")
# JASPAR 2020 chromVAR matrix: this project if it has one, else the integration project (Figures 4, 5)
if ("jaspar2020Matrix" %in% getAvailableMatrices(project)) {
  project_j <- project
} else {
  project_j <- loadArchRProjectForce("/icbb/projects/igunduz/archr_300824/icbb/projects/igunduz/archr_project_011023")
  project_j <- project_j[intersect(project_j$cellNames, project$cellNames), ]
  project_j <- addCellColData(project_j, data = setNames(exposure_cell, project$cellNames)[project_j$cellNames],
                              name = "exposure_cell", cells = project_j$cellNames, force = TRUE)
}
# only samples whose arrow file can be opened
arrows_j <- getArrowFiles(project_j)
arrow_ok <- sapply(arrows_j, function(a) file.exists(a) && !inherits(try(rhdf5::h5ls(a, recursive = FALSE), silent = TRUE), "try-error"))
write.csv(data.frame(sample = names(arrows_j), arrow = arrows_j, readable = arrow_ok),
          file.path(fig_dir, "motif_collection_arrows_used.csv"), row.names = FALSE)
project_j <- project_j[project_j$cellNames[project_j$Sample %in% names(arrows_j)[arrow_ok]], ]
pseudo_j <- ArchR::getGroupSE(project_j, "jaspar2020Matrix", groupBy = "exposure_cell", divideN = TRUE)
seZj <- pseudo_j[rowData(pseudo_j)$seqnames == "z", ]
common_pb <- intersect(colnames(dev), colnames(seZj))
zj <- assay(seZj)[, common_pb]
rownames(zj) <- rowData(seZj)$name
dev_j <- as(SummarizedExperiment(
  assays = SimpleList(deviations = zj, z = zj),
  rowData = DataFrame(name = rownames(zj), fractionMatches = NA, fractionBackgroundOverlap = NA),
  colData = colData(dev)[common_pb, ]), "chromVARDeviations")
# drop pseudobulks with no motif scores (all z = 0, e.g. HIV in the Altius matrix)
has_z <- function(d) d[, colSums(abs(deviationScores(d)), na.rm = TRUE) > 0]
dev_a <- has_z(dev)
dev_j <- has_z(dev_j)
write.csv(data.frame(pseudobulk = colnames(dev), altius_has_z = colnames(dev) %in% colnames(dev_a),
                     jaspar_has_z = colnames(dev) %in% colnames(dev_j)),
          file.path(fig_dir, "motif_collection_pseudobulks_used.csv"), row.names = FALSE)

# same test as above, plus the mean z-score difference (group1 - group2)
run_cmp <- function(d) {
  do.call(rbind, lapply(raw_comps, function(comp_str) {
    g <- str_split(comp_str, " vs ")[[1]]
    do.call(rbind, lapply(names(cell_type_colors), function(ct) {
      ds <- d[, d$Condition %in% g & d$Cell_Type == ct]
      if (sum(ds$Condition == g[1]) < 2 || sum(ds$Condition == g[2]) < 2) return(NULL)
      r <- tryCatch(differentialDeviations(ds, groups = "Condition"), error = function(e) NULL)
      if (is.null(r)) return(NULL)
      z <- deviationScores(ds)
      data.frame(motif = rownames(r), padj = r$p_value_adjusted,
                 diff = rowMeans(z[, ds$Condition == g[1], drop = FALSE], na.rm = TRUE) -
                        rowMeans(z[, ds$Condition == g[2], drop = FALSE], na.rm = TRUE),
                 comparison = comp_str, cell_type = ct)
    }))
  }))
}
res_coll <- rbind(transform(run_cmp(dev_a), collection = "Altius"), transform(run_cmp(dev_j), collection = "JASPAR 2020"))

# Vierstra v1.0 archetype clusters: Altius motifs are the archetypes, JASPAR 2020 motifs join the archetype of their TF
vc <- read.csv("/scratch/icbb/igunduz/irem_github/exposure_atlas_manuscript/sample_annots/vierstra_v1_motif_clusters.csv")
tf_key <- function(x) gsub("[^A-Z0-9]", "", gsub("\\(?VAR\\.[0-9]+\\)?", "", toupper(x)))
tf2arch <- vc %>%
  dplyr::mutate(key = tf_key(tf), db_rank = match(database, c("Jaspar2018", "HOCOMOCO_v11", "Taipale_Cell_2013"))) %>%
  dplyr::count(key, db_rank, cluster) %>%
  dplyr::arrange(key, db_rank, -n) %>%
  dplyr::distinct(key, .keep_all = TRUE)
arch_names <- unique(vc$cluster)
fam_of <- function(m, coll) ifelse(coll == "Altius",
  arch_names[match(tolower(m), gsub("[^a-z0-9]+", "_", tolower(arch_names)))],
  tf2arch$cluster[match(tf_key(m), tf2arch$key)])
# archetypes behind the families named in the manuscript
families <- c("AP-1" = "^(AP1|BATF)", "NF-kB" = "^(NFKB|REL)", "IRF" = "^IRF", "SPI" = "^SPI", "CEBP" = "CEBP",
              "FOX" = "^FOX", "T-box" = "^TBX", "RUNX" = "^RUNX", "EBF" = "^EBF")
ms_family <- function(a) {
  f <- sapply(families, function(p) grepl(p, a))
  f <- matrix(f, ncol = length(families))
  ifelse(rowSums(f) > 0, names(families)[max.col(f, ties.method = "first")], "other")
}
res_coll$family <- fam_of(res_coll$motif, res_coll$collection)
write.csv(unique(res_coll[, c("collection", "family", "motif")]) %>% dplyr::arrange(family, collection),
          file.path(fig_dir, "motif_collection_family_members.csv"), row.names = FALSE)

# per family: mean z-score difference over its members, smallest padj among them
fam_res <- res_coll %>%
  dplyr::filter(!is.na(family)) %>%
  dplyr::group_by(collection, comparison, cell_type, family) %>%
  dplyr::summarise(diff = mean(diff, na.rm = TRUE), padj = suppressWarnings(min(padj, na.rm = TRUE)),
                   n_motifs = dplyr::n(), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = collection, values_from = c(diff, padj, n_motifs)) %>%
  dplyr::mutate(same_sign = sign(diff_Altius) == sign(`diff_JASPAR 2020`),
                sig_altius = is.finite(padj_Altius) & padj_Altius < 0.05,
                sig_jaspar = is.finite(`padj_JASPAR 2020`) & `padj_JASPAR 2020` < 0.05,
                direction = ifelse(same_sign, "Same direction", "Opposite direction"))
write.csv(fam_res, file.path(fig_dir, "motif_collection_robustness.csv"), row.names = FALSE)

# cell-type signatures (Figure 1): each cell type vs all other pseudobulks
ct_sig <- function(d, coll) {
  z <- deviationScores(d)
  do.call(rbind, lapply(names(cell_type_colors), function(ct) {
    own <- d$Cell_Type %in% ct
    data.frame(motif = rownames(z), cell_type = ct, collection = coll,
               diff = rowMeans(z[, own, drop = FALSE], na.rm = TRUE) - rowMeans(z[, !own, drop = FALSE], na.rm = TRUE))
  }))
}
ct_res <- rbind(ct_sig(dev_a, "Altius"), ct_sig(dev_j, "JASPAR 2020"))
ct_res$family <- fam_of(ct_res$motif, ct_res$collection)
ct_fam <- ct_res %>%
  dplyr::filter(!is.na(family)) %>%
  dplyr::group_by(collection, cell_type, family) %>%
  dplyr::summarise(diff = mean(diff, na.rm = TRUE), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = collection, values_from = diff)
write.csv(ct_fam, file.path(fig_dir, "motif_collection_celltype_signatures.csv"), row.names = FALSE)

agree_stats <- function(x, y, what) {
  ok <- is.finite(x) & is.finite(y)
  data.frame(analysis = what, n = sum(ok), pearson_r = cor(x[ok], y[ok]), sign_agreement = mean(sign(x[ok]) == sign(y[ok])))
}
fam_sum <- rbind(agree_stats(fam_res$diff_Altius, fam_res$`diff_JASPAR 2020`, "exposure effects"),
                 agree_stats(ct_fam$Altius, ct_fam$`JASPAR 2020`, "cell-type signatures"),
                 data.frame(analysis = "exposure effects, padj < 0.05", n = sum(fam_res$sig_altius | fam_res$sig_jaspar),
                            pearson_r = NA, sign_agreement = mean(fam_res$same_sign[fam_res$sig_altius | fam_res$sig_jaspar], na.rm = TRUE)))
write.csv(fam_sum, file.path(fig_dir, "motif_collection_robustness_summary.csv"), row.names = FALSE)

# agreement per archetype: cell-type signatures and exposure effects
arch_agree <- dplyr::full_join(
  ct_fam %>% dplyr::filter(is.finite(Altius), is.finite(`JASPAR 2020`)) %>% dplyr::group_by(family) %>%
    dplyr::summarise(celltype_r = if (dplyr::n() > 2) cor(Altius, `JASPAR 2020`) else NA_real_,
                     celltype_same_sign = mean(sign(Altius) == sign(`JASPAR 2020`)), .groups = "drop"),
  fam_res %>% dplyr::filter(!is.na(same_sign)) %>% dplyr::group_by(family) %>%
    dplyr::summarise(n_jaspar_motifs = max(`n_motifs_JASPAR 2020`), n_tests = dplyr::n(),
                     exposure_r = if (dplyr::n() > 2) cor(diff_Altius, `diff_JASPAR 2020`) else NA_real_,
                     exposure_same_sign = mean(same_sign), n_padj05 = sum(sig_altius | sig_jaspar), .groups = "drop"),
  by = "family") %>%
  dplyr::mutate(manuscript_family = ms_family(family)) %>%
  dplyr::arrange(manuscript_family == "other", manuscript_family, -exposure_same_sign)
write.csv(arch_agree, file.path(fig_dir, "motif_collection_archetype_agreement.csv"), row.names = FALSE)

# paper style (Supplementary Figure 1H): classic theme, black panel border, bold strips
theme_resp <- theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold", hjust = 0, size = 16),
        strip.background = element_blank(), strip.text = element_text(face = "bold"),
        axis.text = element_text(colour = "black"), panel.border = element_rect(colour = "black", fill = NA))
pCA <- ggplot(ct_fam, aes(x = Altius, y = `JASPAR 2020`)) +
  geom_hline(yintercept = 0, linetype = "dashed") + geom_vline(xintercept = 0, linetype = "dashed") +
  geom_point(aes(colour = cell_type), size = 1.8, alpha = 0.8) +
  scale_colour_manual(values = cell_type_colors) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.5,
           label = sprintf("r = %.2f, same sign %.0f%%", fam_sum$pearson_r[2], 100 * fam_sum$sign_agreement[2])) +
  labs(title = "A", x = "Altius: cell type vs other (z)", y = "JASPAR 2020: cell type vs other (z)", colour = NULL) +
  theme_resp
fam_cols <- c(setNames(sub("#FFFF33", "#B8860B", RColorBrewer::brewer.pal(9, "Set1")), names(families)), other = "grey80")
pCB <- ggplot(dplyr::arrange(dplyr::mutate(fam_res, ms = ms_family(family)), ms != "other"),
              aes(x = diff_Altius, y = `diff_JASPAR 2020`)) +
  geom_hline(yintercept = 0, linetype = "dashed") + geom_vline(xintercept = 0, linetype = "dashed") +
  geom_point(aes(colour = ms), size = 1.5, alpha = 0.8) +
  scale_colour_manual(values = fam_cols) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.5,
           label = sprintf("r = %.2f, same sign %.0f%%", fam_sum$pearson_r[1], 100 * fam_sum$sign_agreement[1])) +
  labs(title = "B", x = "Altius: exposure effect (z)", y = "JASPAR 2020: exposure effect (z)", colour = NULL) +
  theme_resp
pCD <- arch_agree %>%
  dplyr::filter(!is.na(exposure_same_sign)) %>%
  dplyr::arrange(manuscript_family != "other") %>%
  ggplot(aes(x = celltype_same_sign, y = exposure_same_sign, colour = manuscript_family)) +
  geom_point(aes(size = n_jaspar_motifs), alpha = 0.8) +
  ggrepel::geom_text_repel(data = function(x) dplyr::filter(x, manuscript_family != "other"),
                           aes(label = family), size = 3, max.overlaps = 30, show.legend = FALSE) +
  scale_colour_manual(values = fam_cols) +
  scale_x_continuous(labels = scales::percent) + scale_y_continuous(labels = scales::percent) +
  labs(title = "C", x = "Same sign, cell-type signatures", y = "Same sign, exposure effects",
       colour = NULL, size = "JASPAR motifs") +
  theme_resp
pCC <- fam_res %>%
  dplyr::filter(cell_type %in% c("Mono_CD14", "T_mem_CD8"), !is.na(direction), ms_family(family) != "other") %>%
  ggplot(aes(x = comparison, y = family, fill = direction)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = ifelse(sig_altius | sig_jaspar, "*", "")), size = 4) +
  facet_grid(. ~ cell_type, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = c("Same direction" = "#4393c3", "Opposite direction" = "#f4a582"), name = NULL) +
  labs(title = "D", x = NULL, y = NULL) +
  theme_resp +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
fig_coll <- patchwork::wrap_plots(patchwork::wrap_plots(pCA, pCB, pCD, ncol = 3), pCC, ncol = 1, heights = c(1, 1.3))
ggsave(file.path(fig_dir, "response_figure_8_motif_collections.pdf"), fig_coll, width = 20, height = 14, useDingbats = FALSE)
ggsave(file.path(fig_dir, "response_figure_8_motif_collections.png"), fig_coll, width = 20, height = 14, dpi = 300, bg = "white")

# -------------------------------------------------------------------
# 5. Global PCA Plot
# -------------------------------------------------------------------
z_scores <- deviationScores(dev)
z_scores <- z_scores[complete.cases(z_scores), ]

# Run PCA
pca_res <- prcomp(t(z_scores), center = TRUE, scale. = TRUE)

# Prepare Data
pca_df <- as.data.frame(pca_res$x[, 1:2])
# Ensure alignment
pca_df$Cell_Type <- colData(dev)$Cell_Type[match(rownames(pca_df), colnames(dev))]
pca_df$Exposure <- colData(dev)$Exposure[match(rownames(pca_df), colnames(dev))]

# Plot
pca_plot <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Cell_Type, shape = Exposure)) +
  geom_point(size = 2.5, alpha = 0.8) +
  scale_color_manual(values = cell_type_colors) +
  scale_shape_manual(values = c(16, 17, 15, 3, 7, 8, 4, 10)[1:length(unique(pca_df$Exposure))]) +
  theme_classic() +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "right"
  ) +
  labs(title = "Global ChromVAR Deviations PCA", x = "PC1", y = "PC2")

ggsave(filename = file.path(save_dir, "global_deviations_pca.pdf"), plot = pca_plot, width = 10, height = 8)
print("Analysis Complete.")

# -------------------------------------------------------------------
# 6. Heatmap of Top Differential Motifs
# -------------------------------------------------------------------
# Filter for significance and high deviation difference
if (exists("final_merged_results")) {
  top_hits <- final_merged_results %>%
    as.data.frame() %>%
    filter(p_value_adjusted < 0.05) %>%
    pull(Motif_ID) %>%
    unique()
  
  if (length(top_hits) < 5) {
    stop("Fewer than 5 significant motifs found. Adjust p-value threshold or check data.")
  }
} else {
  stop("Result object 'final_merged_results' not found.")
}

condition_cell <- paste0(project$sample_exposure_group, "_", project$ClusterCellTypes)

project <- addCellColData(
  ArchRProj = project, data = condition_cell,
  name = "condition_cell", cells = project$cellNames,
  force = TRUE
)

# Get the chromVAR matrix
pseudo_chrom <- ArchR::getGroupSE(project, "altiusMatrix", groupBy = "condition_cell", divideN = TRUE)

# Select z-scores and create chromVAR object
seZ <- pseudo_chrom[rowData(pseudo_chrom)$seqnames == "z", ]
zmat <- assay(seZ)
rownames(zmat) <- rowData(seZ)$name
devmat <- zmat[top_hits, ]


# -------------------------------------------------------------------
# 6. Heatmap with Figure 1A Color Matching
# -------------------------------------------------------------------

condition_colors <- c(
  # COVID-19 (Greens)
  "C19_ctrl"      = "#2b8cbe",  # Control
  "C19_mild"      = "#a1d99b",  # Light Green
  "C19_mod"       = "#41ab5d",  # Medium Green
  "C19_sev"       = "#006d2c",  # Dark Green

  # Influenza (Oranges)
  "Influenza_ctrl"= "#2b8cbe",  # Control
  "Influenza_d3"  = "#fec44f",  # Day 3 (Yellow/Orange)
  "Influenza_d6"  = "#fe9929",  # Day 6 (Orange)
  # day 28 is the true final timepoint; "d30" is a legacy mislabel
  "Influenza_d30" = "#d95f0e",
  "Influenza_d28" = "#d95f0e",

  # HIV (Purples)
  "HIV_ctrl"      = "#4F619D",  # Control (Lavender/Pink)
  "HIV_chr"       = "#825CA3",  # Chronic (Medium Purple)
  "HIV_acu"       = "#893368",  # Acute (Dark Magenta)

  # Organophosphate (Blues)
  "OP_low"        = "#9ecae1",  # Low (Light Blue)
  "OP_med"        = "#4292c6",  # Medium (Medium Blue)
  "OP_high"       = "#08519c"   # High (Dark Blue)
)

# Parse Metadata
cn <- colnames(devmat) 
anno_df <- data.frame(ID = cn, stringsAsFactors = FALSE)
sorted_conds <- names(condition_colors)[order(nchar(names(condition_colors)), decreasing = TRUE)]
cond_pattern <- paste0("^(", paste(sorted_conds, collapse = "|"), ")")
anno_df$Condition <- str_extract(cn, cond_pattern)
sorted_types <- names(cell_type_colors)[order(nchar(names(cell_type_colors)), decreasing = TRUE)]
ct_pattern <- paste0("_(", paste(sorted_types, collapse = "|"), ")(_|$)" )
anno_df$Cell_Type <- str_extract(cn, ct_pattern)
anno_df$Cell_Type <- str_remove_all(anno_df$Cell_Type, "^_|_$")


# Heatmap Z-score Colors (Red-White-Blue)
colors.cv <- tryCatch({
  ChrAccR::getConfigElement("colorSchemesCont")[[".default.div"]]
}, error = function(e) {
  c("#2166AC", "white", "#B2182B") 
})
col_fun <- colorRamp2(seq(-5, 5, length.out = length(colors.cv)), colors.cv)

# 3. Create Heatmap
col_ha <- HeatmapAnnotation(
  df = anno_df[, c("Cell_Type", "Condition")],
  col = list(
    Cell_Type = cell_type_colors,
    Condition = condition_colors
  ),
  annotation_name_side = "left",
  simple_anno_size = unit(0.4, "cm")
)

pdf(file.path(save_dir, "differential_motifs_heatmap_fig1_colors.pdf"), width = 14, height = 10)

Heatmap(
  matrix = devmat,
  name = "z-score",
  col = col_fun, 
  top_annotation = col_ha,
  column_split = anno_df$Cell_Type,
  cluster_column_slices = FALSE, # Keep Cell Types in order
  column_title_rot = 45,
  column_gap = unit(1, "mm"),
  show_column_names = FALSE,
  show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 6),
  clustering_method_rows = "ward.D2",
  clustering_method_columns = "ward.D2",
  column_title = "Differential Deviations",
  use_raster = TRUE
)

dev.off()

# -------------------------------------------------------------------
# Individual cell-type heatmaps
# -------------------------------------------------------------------
dend_global <- hclust(dist(devmat), method = "ward.D2")
global_row_order <- dend_global$order

# --- 3. Setup Colors ---
colors.cv <- tryCatch({
  ChrAccR::getConfigElement("colorSchemesCont")[[".default.div"]]
}, error = function(e) {
  c("#2166AC", "white", "#B2182B") 
})
col_fun <- colorRamp2(seq(-5, 5, length.out = length(colors.cv)), colors.cv)

# --- 4. Define Grid Layout Parameters ---
unique_types <- sort(unique(anno_df$Cell_Type))
n_plots <- length(unique_types)

# Define grid dimensions (e.g., 3 columns wide)
ncol_grid <- 3 
nrow_grid <- ceiling(n_plots / ncol_grid)

# Create PDF with enough size for the grid
pdf(file.path(save_dir, "differential_motifs_heatmap_grid_layout.pdf"), width = 20, height = 5 * nrow_grid)

# Create the Grid Page
grid.newpage()
pushViewport(viewport(layout = grid.layout(nrow_grid, ncol_grid)))

# --- 5. Loop and Draw ---
for (i in seq_along(unique_types)) {
  
  ct <- unique_types[i]
  
  # A. Subset Data
  idx <- which(anno_df$Cell_Type == ct)
  sub_mat <- devmat[, idx, drop = FALSE]
  #sub_mat <- methylTFR:::computeRowZScore(as.matrix(sub_mat)) # Check if re-normalizing fixes anything
  sub_anno_df <- anno_df[idx, , drop = FALSE]
  
  # B. Create Annotation
  col_ha_sub <- HeatmapAnnotation(
    df = sub_anno_df[, "Condition", drop = FALSE],
    col = list(Condition = condition_colors),
    show_legend = FALSE, # Hide annotation legend to save space
    simple_anno_size = unit(0.3, "cm"),
    show_annotation_name = FALSE
  )
  
  # C. Create Heatmap Object
  ht <- Heatmap(
    matrix = sub_mat,
    name = "z-score",
    col = col_fun,
    top_annotation = col_ha_sub,
    
    # cluster columns within condition groups
    column_split = sub_anno_df$Condition, 
    cluster_column_slices = FALSE, 
    cluster_columns = TRUE,        
    
    # 2. Consistent Row Ordering
    cluster_rows = FALSE,          # Disable internal clustering
    row_order = global_row_order,  # Enforce the global order
    
    # 3. Aesthetics
    column_title = ct,
    column_title_gp = gpar(fontsize = 10, fontface = "bold"),
    show_column_names = FALSE,
    
    show_row_names = TRUE, # We need row names on all since they are in a grid
    row_names_gp = gpar(fontsize = 6),
    
    show_heatmap_legend = (i == 1),
    use_raster = TRUE
  )
  
  row_idx <- ceiling(i / ncol_grid)
  col_idx <- (i - 1) %% ncol_grid + 1
  
  pushViewport(viewport(layout.pos.row = row_idx, layout.pos.col = col_idx))
  draw(ht, newpage = FALSE) 
  popViewport()
}

lgd_cond = Legend(title = "Condition", at = names(condition_colors), legend_gp = gpar(fill = condition_colors))
draw(lgd_cond, x = unit(0.95, "npc"), y = unit(0.05, "npc"), just = c("right", "bottom"))

dev.off()
