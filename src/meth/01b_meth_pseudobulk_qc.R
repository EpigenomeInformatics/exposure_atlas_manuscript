#!/usr/bin/env Rscript

#####################################################################
# 01b_meth_pseudobulk_qc.R
# created on 2026-08-12 by Irem B. Gunduz
# QC per snmC-seq pseudobulk (supplementary table)
#
# Per-cell metrics summarised per cell type x sample. Sample, condition and age come from
# allc_full_sampleannot_290823.tsv; they are shifted in allc_sample_annot_final.csv.
# Nothing is read from the perSample bedGraphs, which were built with the shifted labels.
#####################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})
set.seed(12)

repo_dir <- "/scratch/icbb/igunduz/irem_github/exposure_atlas_manuscript"
fig_dir  <- file.path(repo_dir, "figures")
annot    <- file.path(repo_dir, "sample_annots")

if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)

## ---- 1. Per-cell annotation -------------------------------------------------
# as in 01_meth_pseudobulks.R: Other-cell is not pseudobulked
sampleAnnot <- data.table::fread(
  file.path(annot, "allc_sample_annot_final.csv")
) %>%
  dplyr::select(-dplyr::any_of(c("V1", "X"))) %>%
  dplyr::filter(cell_type != "Other-cell")

# corrected labels; commercial controls are not in allc_full and keep theirs
full_annot <- data.table::fread(file.path(annot, "allc_full_sampleannot_290823.tsv"))
i <- match(sampleAnnot$Cell_UID, full_annot$Cell_UID)
stopifnot(all(sampleAnnot$condition[is.na(i)] == "CommercialControl_healthy"))
sampleAnnot <- sampleAnnot %>%
  dplyr::mutate(
    Common_Minimal_Informative_ID = dplyr::coalesce(full_annot$CommonMinID[i], Common_Minimal_Informative_ID),
    condition = dplyr::coalesce(full_annot$condition[i], condition),
    age = dplyr::coalesce(as.character(full_annot$sample_age[i]), as.character(age)),
    # CoV_S_S11_D1 -> CoV_S11, HIV_S1_Pre -> HIV_S1, Ctrl_10_M_White_39yo -> Ctrl_10
    subject = sub("^([A-Za-z]+)_(?:n?S_)?(S?[0-9]+)_.*$", "\\1_\\2", Common_Minimal_Informative_ID, perl = TRUE)
  )

message("Annotation: ", nrow(sampleAnnot), " cells, ",
  dplyr::n_distinct(sampleAnnot$cell_type), " cell types, ",
  dplyr::n_distinct(sampleAnnot$Common_Minimal_Informative_ID), " samples")

# map the methylation condition labels onto the ATAC exposure_group names
condition_to_group <- c(
  CommercialControl_healthy = "C19_ctrl",
  COVID_mild                = "C19_mild",
  COVID_severe              = "C19_sev",
  HIV_pre                   = "HIV_ctrl",
  HIV_acute                 = "HIV_acu",
  HIV_chronic               = "HIV_chr",
  HIV_Pre                   = "HIV_ctrl",
  HIV_Acu                   = "HIV_acu",
  HIV_Cro                   = "HIV_chr",
  FLU_healthy               = "Influenza_ctrl",
  FLU_day30                 = "Influenza_d28",
  OP_low                    = "OP_low",
  OP_medium                 = "OP_med",
  OP_high                   = "OP_high"
)
# "FLU_day30" is the day-28 mislabel also corrected in Table S1. Raw value kept.

cell_summary <- sampleAnnot %>%
  dplyr::group_by(cell_type, Common_Minimal_Informative_ID) %>%
  dplyr::summarise(
    donor_id            = paste(sort(unique(subject)), collapse = ";"),
    library_id          = paste(sort(unique(Salk_ID)), collapse = ";"),
    condition_raw       = paste(sort(unique(condition)), collapse = ";"),
    sex                 = paste(sort(unique(Sex)), collapse = ";"),
    age                 = paste(sort(unique(age)), collapse = ";"),
    n_cells             = dplyr::n(),
    median_unique_reads = stats::median(TotalUniqueMappedReads, na.rm = TRUE),
    min_unique_reads    = min(TotalUniqueMappedReads, na.rm = TRUE),
    mean_mapping_ratio  = mean(TotalMappedRatio, na.rm = TRUE),
    mean_genome_cov     = mean(genome_cov, na.rm = TRUE),
    mean_CG_rate        = mean(CG_Rate, na.rm = TRUE),
    mean_CH_rate        = mean(CH_Rate, na.rm = TRUE),
    mean_CCC_rate       = mean(CCC_Rate, na.rm = TRUE),
    max_CCC_rate        = max(CCC_Rate, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    exposure_group = unname(condition_to_group[condition_raw])
  )

if (any(is.na(cell_summary$exposure_group))) {
  message("Unmapped condition label(s): ",
    paste(unique(cell_summary$condition_raw[is.na(cell_summary$exposure_group)]),
      collapse = ", "))
}

## ---- 2. Consistency checks --------------------------------------------------
pb_qc <- cell_summary
stopifnot(
  sum(pb_qc$n_cells) == nrow(sampleAnnot),
  !anyNA(pb_qc$exposure_group),
  !grepl(";", pb_qc$donor_id)
)

## ---- 3. Publication-ready table ---------------------------------------------
pb_supp <- pb_qc %>%
  dplyr::transmute(
    `Cell type`                      = cell_type,
    `Sample ID`                      = Common_Minimal_Informative_ID,
    `Donor ID`                       = donor_id,
    `Library ID`                     = library_id,
    `Exposure group`                 = exposure_group,
    `Condition (raw label)`          = condition_raw,
    Sex                              = sex,
    Age                              = age,
    `Cells pooled`                   = n_cells,
    `Median unique mapped reads per cell` = round(median_unique_reads),
    `Minimum unique mapped reads per cell` = round(min_unique_reads),
    `Mean mapping ratio (%)`         = round(mean_mapping_ratio, 2),
    `Mean genome coverage per cell`  = signif(mean_genome_cov, 3),
    `Mean mCG per cell (%)`          = round(100 * mean_CG_rate, 2),
    `Mean mCH per cell (%)`          = round(100 * mean_CH_rate, 2),
    `Mean CCC rate per cell (%)`     = round(100 * mean_CCC_rate, 3),
    `Max CCC rate per cell (%)`      = round(100 * max_CCC_rate, 3)
  ) %>%
  dplyr::arrange(`Cell type`, `Exposure group`, `Sample ID`)

write.csv(pb_supp, file.path(fig_dir, "meth_pseudobulk_qc.csv"), row.names = FALSE)
message("\nWrote ", nrow(pb_supp), " rows to figures/meth_pseudobulk_qc.csv")

## ---- 4. Per exposure-group x cell-type summary ------------------------------
# the per-pseudobulk table is for checking; this is for the methods sentence
group_supp <- pb_qc %>%
  dplyr::group_by(cell_type, exposure_group) %>%
  dplyr::summarise(
    `Pseudobulks`            = dplyr::n(),
    `Donors`                 = dplyr::n_distinct(donor_id),
    `Cells (total)`          = sum(n_cells),
    `Cells per pseudobulk (median)` = stats::median(n_cells),
    `Cells per pseudobulk (min)`    = min(n_cells),
    `Cells per pseudobulk (max)`    = max(n_cells),
    `Unique mapped reads per cell (median)` = round(stats::median(median_unique_reads)),
    `Genome coverage per cell (median)` = signif(stats::median(mean_genome_cov), 3),
    `Mean mCG per cell (%) (median)` = round(100 * stats::median(mean_CG_rate), 2),
    `Mean mCG per cell (%) (range)`  = sprintf("%.2f-%.2f",
      100 * min(mean_CG_rate), 100 * max(mean_CG_rate)),
    .groups = "drop"
  ) %>%
  dplyr::rename(`Cell type` = cell_type, `Exposure group` = exposure_group) %>%
  dplyr::arrange(`Cell type`, `Exposure group`)

write.csv(group_supp, file.path(fig_dir, "meth_pseudobulk_qc_by_group.csv"),
  row.names = FALSE)
message("Wrote ", nrow(group_supp),
  " rows to figures/meth_pseudobulk_qc_by_group.csv")
print(as.data.frame(group_supp))

message("\nBoth tables are picked up by src/atac/12_assemble_supplementary_tables.R")

#####################################################################
