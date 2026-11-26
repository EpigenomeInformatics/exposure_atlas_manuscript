#!/usr/bin/env Rscript

#####################################################################
# 12_assemble_supplementary_tables.R
# Single source of truth for the supplementary-table workbook + numbering.
#
# Run LAST, after the scripts that produce the individual tables:
#   - 01_v2_quality_control.R  -> All_Supplementary_Tables_updated.xlsx
#   - 04_2_cellprops.R         -> figures/cell_prop_wilcox_bonferroni.csv
#   - 13b_cvar_variance_decomposition.R -> cvar_diffs/varpart_within_celltype.csv
#   - sample_annots/allc_sample_annot_final.csv (snmC-seq per-cell annotation, pre-filter)
#   - src/atac/07_3_confounder_adjusted_DARs.R -> figures/confounder_adjusted_DAR_summary.csv
#     src/atac/07_6_covariate_balance.R        -> figures/covariate_balance_summary.csv
#   - src/meth/01b_meth_pseudobulk_qc.R -> figures/meth_pseudobulk_qc.csv
#         and figures/meth_pseudobulk_qc_by_group.csv
#   - src/atac/03_annotate.R -> sample_annots/cluster_jaccard_matrix.tsv
#   - src/atac/08_1_chraccr_plots.R -> moderate_vs_severe_DAR_summary.csv (its C19 plot_dir)
#
# Numbering is declared once in `final_layout`; the Index and sheet order derive from it.
#
#   S1    Sample metadata of the scATAC-seq dataset
#   S2    Molecular sex classifier performance
#   S3    Cluster-to-cell-type annotation mapping (Jaccard)
#   S4    Per-PC covariate association, sample x cell-type pseudobulk level
#   S5    Pairwise differential TF motif activity across cell types
#   S6    Cell-type composition statistics
#   S7    Variance partition of TF motif activity, exposure model
#   S8    Variance attributable to exposure within each cell type
#   S9    Differentially accessible genes in CD8+ T-cell clusters
#   S10   Differentially accessible cCREs in CD8+ T-cell clusters
#   S11   Differentially accessible cCREs, COVID-19 severe vs control (+ overlap with moderate)
#   S12   Covariate balance between compared groups
#   S13   Confounder-adjusted DARs vs unadjusted, sensitivity
#   S14   Bulk RNA-seq differential expression, CD14+ monocytes
#   S15   Differential gene activity & expression, COVID-19 severe vs control
#   S16   snmC-seq per-cell annotation
#   S17   snmC-seq per-sample summary (donor x timepoint x cell type)
#   S18   snmC-seq pseudobulk QC, per pseudobulk
#   S19   Pairwise Wilcoxon (methylTFR vs chromVAR) across cell types
#   S20   snmC-seq pseudobulk QC, per exposure group x cell type
#   S21   Differentially methylated cCREs, COVID-19 CD14+ monocytes
#   S22   miloR neighbourhood differential abundance, HIV CD8+ T cells
#         (12b_milo_hiv.R -> figures/milo_hiv_real_results.csv, milo_hiv_pseudo_seed_summary.csv)
#####################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)  # pivot_wider() for the snmC per-sample cell counts
  library(tibble) # tribble() for the layout table
  library(openxlsx)
})

repo_dir <- "/scratch/icbb/igunduz/irem_github/exposure_atlas_manuscript"
source(file.path(repo_dir, "utils/helpers.R"))  # fix_hiv_labels() for Table S1
fig_dir  <- file.path(repo_dir, "figures")
annot    <- file.path(repo_dir, "sample_annots")

supp_updated <- file.path(annot, "All_Supplementary_Tables_updated.xlsx")
supp_master  <- file.path(annot, "All_Supplementary_Tables.xlsx")
supp_in      <- if (file.exists(supp_updated)) supp_updated else supp_master
supp_out     <- file.path(annot, "All_Supplementary_Tables_final.xlsx")
comp_csv     <- file.path(fig_dir, "cell_prop_wilcox_bonferroni.csv")
allc_csv     <- file.path(annot, "allc_sample_annot_final.csv")
pbqc_csv     <- file.path(fig_dir, "meth_pseudobulk_qc.csv")
pbqc_grp_csv <- file.path(fig_dir, "meth_pseudobulk_qc_by_group.csv")
jacc_tsv     <- file.path(annot, "cluster_jaccard_matrix.tsv")
modsev_csv   <- "/icbb/projects/igunduz/finalize_echo_050824/C19/moderate_vs_severe_DAR_summary.csv"
milo_csv      <- file.path(fig_dir, "milo_hiv_real_results.csv")
milo_seed_csv <- file.path(fig_dir, "milo_hiv_pseudo_seed_summary.csv")
stopifnot(file.exists(milo_csv), file.exists(milo_seed_csv))

stopifnot(file.exists(supp_in), file.exists(comp_csv), file.exists(allc_csv),
          file.exists(jacc_tsv), file.exists(modsev_csv))
if (!all(file.exists(pbqc_csv, pbqc_grp_csv))) {
  stop("Missing the methylation pseudobulk QC tables. Run ",
    "src/meth/01b_meth_pseudobulk_qc.R first.")
}
message("Reading workbook: ", supp_in)

## ---- 1. Final layout --------------------------------------------------------
final_layout <- tibble::tribble(
  ~new,          ~description,
  "Table S1",    paste(
    "Sample metadata of the scATAC-seq dataset. For OP samples, record_id gives the",
    "participant, so repeat time points of one person share a record_id"),
  "Table S2",    paste(
    "Performance of the molecular sex classifier: training-set size, leave-one-out",
    "accuracy with its confidence interval, agreement with the held-out chrY",
    "threshold, and the marker thresholds used"),
  "Table S3",    paste(
    "Cluster-to-cell-type annotation mapping: each of the 22 graph-based scATAC",
    "clusters was assigned to a cell type using the Jaccard similarity between its",
    "cells and the mapped scRNA-seq labels; reported with the final assigned cell",
    "type and cluster size. Label columns are Jaccard indices (0 to 1), not cell",
    "counts, so a row does not sum to the cluster size"),
  "Table S4",    paste(
    "Association of the IterativeLSI and Harmony dimensions with known covariates",
    "at the sample x cell-type pseudobulk level, the only level at which cell type",
    "varies, before and after batch correction"),
  "Table S5",    paste(
    "Pairwise differential TF motif activity (Wilcoxon test of chromVAR deviation",
    "scores) across different cell types"),
  "Table S6",    paste(
    "Cell-type composition statistics: per-sample cell-type proportions compared",
    "between each exposure group and its matched within-cohort control",
    "(two-sided Wilcoxon rank-sum test, Bonferroni-adjusted)"),
  "Table S7",    paste(
    "Variance partition of TF motif activity across all pseudobulk profiles into",
    "cell-type, exposure and donor components, as a fraction of total variance per",
    "motif (~ Cell_Type + Exposure + Donor, all factors as random effects)"),
  "Table S8",    paste(
    "Variance in TF motif activity attributable to exposure within each cell type,",
    "modelled separately per lineage with exposure as a random effect",
    "(~ Exposure + Donor, donor fitted where the design supports it): median",
    "fraction of within-cell-type variance for exposure, donor and residual,",
    "with the number of pseudobulk profiles per lineage"),
  "Table S9",    "Differentially accessible genes in different clusters within CD8+ T cells",
  "Table S10",   "Differentially accessible cCREs in different clusters within CD8+ T cells",
  "Table S11",   paste(
    "Differentially accessible cCREs for COVID-19 severe vs control in CD14+ monocytes;",
    "the columns to the right summarise their overlap with the moderate vs control DARs:",
    "shared and one-group-only counts, direction concordance and fold-change correlation",
    "among the shared regions"),
  "Table S12",   paste(
    "Balance of the per-sample quality-control metrics between the groups compared",
    "in each within-cohort differential analysis: median and maximum standardised",
    "mean difference, the median expected under the null at these group sizes, and",
    "the number of comparisons in which the metric is imbalanced by permutation"),
  "Table S13",   paste(
    "Differentially accessible regions re-called with the per-sample quality-control",
    "metrics included in the differential model, compared with the unadjusted calls,",
    "per cell type, comparison and adjustment set: region counts, overlap, direction",
    "concordance and the correlation of fold changes"),
  "Table S14",   paste(
    "Bulk RNA-seq differential expression results for CD14+ monocytes",
    "(filtered: adj p < 0.05 and |log2FC| > 0.5)"),
  "Table S15",   paste(
    "Differential gene activity and gene expression of protein-coding genes",
    "for COVID-19 severe vs control in CD14+ monocytes"),
  "Table S16",   paste(
    "Per-cell annotation of the snmC-seq dataset: cell identifier, assigned cell",
    "type, donor sex and age, condition, mapping and coverage statistics, and",
    "global mCG / mCH / CCC methylation rates"),
  "Table S17",   paste(
    "Per-sample summary of the snmC-seq dataset: cohort, subject, timepoint,",
    "exposure level, donor sex and age, sequencing libraries, and the number of",
    "profiled nuclei in each FACS-sorted cell population, with per-sample means of",
    "the mapping, coverage and methylation-rate metrics"),
  "Table S18",   paste(
    "Quality-control statistics for each snmC-seq pseudobulk (one per cell type",
    "x sample): donor, exposure group, cells pooled, per-cell sequencing depth",
    "and mapping metrics, CpGs called, CpG coverage and its distribution, global",
    "mCG level, and the CCC rate as the bisulfite non-conversion estimate"),
  "Table S19",   paste(
    "Pairwise Wilcoxon test between one vs other cell type manner for methylTFR",
    "and chromVAR z-scores"),
  "Table S20",   paste(
    "snmC-seq pseudobulk quality control summarised per exposure group and cell",
    "type: number of pseudobulks and donors, cells pooled, CpGs called and global",
    "mCG level"),
  "Table S21",   "Differentially methylated cCREs in CD14+ monocytes",
  "Table S22",   paste(
    "miloR neighbourhood differential abundance in HIV CD8+ T cells: per neighbourhood,",
    "the majority cluster and its share of cells, log2 fold change chronic vs pre-infection",
    "(edgeR quasi-likelihood, ~ Subject + Stage, 12 samples), P value, FDR and spatial FDR.",
    "Right: neighbourhoods at spatial FDR < 0.1 per pseudo-replicate seed with real",
    "and within-subject permuted stage labels")
)

# lookup: final sheet name -> sheet name in supp_in (unlisted sheets written fresh)
source_sheet <- c(
  "Table S1"  = "Table S1",
  "Table S2"  = "Table S1E",
  "Table S3"  = "Table S2",
  "Table S5"  = "Table S4",
  "Table S7"  = "Table S3A",
  "Table S9"  = "Table S5",
  "Table S10" = "Table S6",
  "Table S11" = "Table S8",
  "Table S14" = "Table S9",
  "Table S15" = "Table S7",
  "Table S19" = "Table S10",
  "Table S21" = "Table S11"
)

# retired sheets, removed before any renaming
drop_sheets <- c("Table S1B", "Table S1C", "Table S1D",
                 "Table S3B", "Table S3C")

## ---- 2. New table content ---------------------------------------------------
# (a) cell-type composition statistics
comp_supp <- read.csv(comp_csv, stringsAsFactors = FALSE) %>%
  dplyr::transmute(
    `Cell type`                   = cell_type,
    `Group 1`                     = group1,
    `Group 2`                     = group2,
    `n (group 1)`                 = n1,
    `n (group 2)`                 = n2,
    `Median proportion (group 1)` = signif(median1, 3),
    `Median proportion (group 2)` = signif(median2, 3),
    `p (Wilcoxon rank-sum)`       = signif(p_value, 3),
    `p (Bonferroni-adjusted)`     = signif(p_adj, 3)
  )

# (b) snmC-seq per-cell annotation (Table S16); drops the row-number and absolute-path columns
allc_raw <- read.csv(allc_csv, stringsAsFactors = FALSE, check.names = FALSE)
drop_cols <- c("", "X", "allC_FilePathfull")
allc_supp <- allc_raw[, !colnames(allc_raw) %in% drop_cols, drop = FALSE]
message("snmC-seq annotation as read: ", nrow(allc_supp), " cells x ",
        ncol(allc_supp), " columns (dropped: ",
        paste(intersect(drop_cols, colnames(allc_raw)), collapse = ", "), ")")

# Restrict to the analysed cell set. The CSV is pre-filter (115 samples,
# 81,907 cells); the Results report 22,488. Filter chain, in src/integration/:
#   01_prepare_sampleannot.R  COVID/FLU/HIV/OP                -> 105 samples
#                             intersect with ATAC sample IDs  ->  39 samples
#                             >= 200 ATAC and >= 50 snmC      ->  38, 27,225 cells
#                             Other-cell dropped              ->  38, 23,981 cells
#   03_quality_check.R        N_valid_sites in [5e5, 4e6]     ->      22,488 cells
# The last step needs N_valid_sites, which the CSV does not carry, so use the
# saved post-QC annotation where available.
meth_qc_rds <- "/icbb/projects/igunduz/DARPA_analysis/artemis_031023/rawData/cellAnnot_meth.rds"
n_cells_expected <- 22488

if (file.exists(meth_qc_rds)) {
  qc_cells <- readRDS(meth_qc_rds)
  cell_ids <- if ("Cell_UID" %in% colnames(qc_cells)) qc_cells[["Cell_UID"]] else rownames(qc_cells)
  cell_ids <- unique(stats::na.omit(as.character(cell_ids)))
  n_before <- nrow(allc_supp)
  allc_supp <- allc_supp[allc_supp$Cell_UID %in% cell_ids, , drop = FALSE]
  message("Restricted to the post-QC cell set from cellAnnot_meth.rds: ",
          nrow(allc_supp), " of ", n_before, " cells")
  if (nrow(allc_supp) != n_cells_expected) {
    warning("Expected ", n_cells_expected, " cells, got ", nrow(allc_supp),
            "; check cellAnnot_meth.rds against the Results.")
  }
} else {
  warning("cellAnnot_meth.rds not found at ", meth_qc_rds,
          "; falling back to the repo filters, which omit the N_valid_sites step. ",
          "Cell count will exceed the ", n_cells_expected, " in the Results.")
  atac_cc <- file.path(annot, "cellColData.tsv.gz")
  stopifnot(file.exists(atac_cc))
  cc <- read.delim(gzfile(atac_cc), stringsAsFactors = FALSE)
  keep <- allc_supp$Common_Minimal_Informative_ID %in%
    intersect(unique(cc$sample_sampleId_cminid),
              unique(allc_supp$Common_Minimal_Informative_ID))
  allc_supp <- allc_supp[keep, , drop = FALSE]
  n_atac <- table(cc$sample_sampleId_cminid)
  n_meth <- table(allc_supp$Common_Minimal_Informative_ID)
  ok <- names(n_meth)[n_meth >= 50 &
                        n_atac[names(n_meth)] >= 200 &
                        !is.na(n_atac[names(n_meth)])]
  allc_supp <- allc_supp[allc_supp$Common_Minimal_Informative_ID %in% ok, , drop = FALSE]
  allc_supp <- allc_supp[allc_supp$cell_type != "Other-cell", , drop = FALSE]
  message("Fallback subset: ", nrow(allc_supp), " cells, ",
          length(unique(allc_supp$Common_Minimal_Informative_ID)), " samples")
}

message("snmC-seq annotation for S16: ", nrow(allc_supp), " cells, ",
        length(unique(allc_supp$Common_Minimal_Informative_ID)), " samples")
if (nrow(allc_supp) > 1e5) {
  message("NB this sheet is large; Excel's row limit is 1,048,576 so it fits, ",
          "but the workbook will be slow to open.")
}

# (b2) snmC-seq per-sample summary (Table S17): cells per donor, timepoint and
# cell type. Aggregated from allc_supp so it cannot disagree with S16.
# Subject / timepoint / exposure level are parsed from the sample identifier:
#   CoV_S_S11_D1          severity (S / nS), subject, day
#   Ctrl_10_M_White_39yo  index, sex, ethnicity, age
#   Flu_S10_D28           subject, day
#   HIV_S1_Pre            subject, stage (Pre / Acu / Cro)
#   OP_S12_High_D28       subject, exposure level, day (or NonFarm)
ct_levels <- c("B-cell", "Monocyte", "NK-cell",
               "Th-Naive", "Th-Mem", "Th-Eff",
               "Tc-Naive", "Tc-Mem", "Tc-Eff", "Other-cell")
# Other-cell is absent from the analysed set, so intersect rather than require equality
ct_levels <- intersect(ct_levels, unique(allc_supp$cell_type))
stopifnot(length(ct_levels) > 0,
          all(unique(allc_supp$cell_type) %in% ct_levels))

sid   <- allc_supp$Common_Minimal_Informative_ID
part  <- function(x, i) vapply(strsplit(x, "_", fixed = TRUE), function(p)
  if (length(p) >= i) p[i] else NA_character_, character(1))
cohort <- dplyr::case_when(
  startsWith(sid, "CoV_")  ~ "COVID-19",
  startsWith(sid, "Ctrl_") ~ "Control",
  startsWith(sid, "Flu_")  ~ "Influenza",
  startsWith(sid, "HIV_")  ~ "HIV",
  startsWith(sid, "OP_")   ~ "OP",
  TRUE ~ NA_character_
)
stopifnot(!any(is.na(cohort)))

allc_keyed <- allc_supp %>%
  dplyr::mutate(
    .sid    = sid,
    Cohort  = cohort,
    Subject = dplyr::case_when(
      Cohort == "COVID-19" ~ part(.sid, 3),
      Cohort == "Control"  ~ paste0("Ctrl", part(.sid, 2)),
      TRUE                 ~ part(.sid, 2)
    ),
    Timepoint = dplyr::case_when(
      Cohort == "COVID-19"  ~ part(.sid, 4),
      Cohort == "Influenza" ~ part(.sid, 3),
      Cohort == "HIV"       ~ dplyr::recode(part(.sid, 3),
                                Pre = "pre", Acu = "acute", Cro = "chronic"),
      Cohort == "OP"        ~ part(.sid, 4),
      TRUE                  ~ NA_character_
    ),
    `Exposure level` = dplyr::case_when(
      Cohort == "COVID-19" ~ dplyr::recode(part(.sid, 2), S = "severe", nS = "mild"),
      Cohort == "OP"       ~ part(.sid, 3),
      Cohort == "Control"  ~ "healthy",
      TRUE                 ~ NA_character_
    ),
    cell_type = factor(cell_type, levels = ct_levels)
  )

allc_meta <- allc_keyed %>%
  dplyr::group_by(`Sample ID` = .sid) %>%
  dplyr::summarise(
    Cohort           = dplyr::first(Cohort),
    Condition        = dplyr::first(condition),
    Subject          = dplyr::first(Subject),
    Timepoint        = dplyr::first(Timepoint),
    `Exposure level` = dplyr::first(`Exposure level`),
    Sex              = dplyr::first(stats::na.omit(Sex))[1],
    Age              = dplyr::first(stats::na.omit(age))[1],
    Libraries        = dplyr::n_distinct(Salk_ID),
    `Library IDs`    = paste(sort(unique(Salk_ID)), collapse = "; "),
    `Total cells`    = dplyr::n(),
    `Mean unique mapped reads` = round(mean(TotalUniqueMappedReads), 0),
    `Mean mapped ratio (%)`    = round(mean(TotalMappedRatio), 2),
    `Mean mCG rate`            = round(mean(CG_Rate), 4),
    `Mean mCH rate`            = round(mean(CH_Rate), 4),
    `Mean CCC rate`            = round(mean(CCC_Rate), 4),
    `Mean genome coverage`     = round(mean(genome_cov), 4),
    .groups = "drop"
  )

allc_counts <- allc_keyed %>%
  dplyr::count(`Sample ID` = .sid, cell_type, .drop = FALSE) %>%
  tidyr::pivot_wider(names_from = cell_type, values_from = n, values_fill = 0)

allc_sample_supp <- allc_meta %>%
  dplyr::left_join(allc_counts, by = "Sample ID") %>%
  dplyr::relocate(dplyr::all_of(ct_levels), .after = `Total cells`) %>%
  dplyr::arrange(Cohort, Subject, Timepoint)

# the join must not add rows, and the per-cell-type counts must sum to the total
stopifnot(nrow(allc_sample_supp) == dplyr::n_distinct(sid))
stopifnot(sum(allc_sample_supp$`Total cells`) == nrow(allc_supp))
stopifnot(all(rowSums(allc_sample_supp[, ct_levels]) ==
                allc_sample_supp$`Total cells`))
message("snmC-seq per-sample summary: ", nrow(allc_sample_supp), " samples, ",
        dplyr::n_distinct(allc_sample_supp$Subject), " subjects")

# Sex should not vary within a subject; four do (warning, not an error)
sex_clash <- allc_sample_supp %>%
  dplyr::group_by(Cohort, Subject) %>%
  dplyr::filter(dplyr::n_distinct(stats::na.omit(Sex)) > 1) %>%
  dplyr::ungroup()
if (nrow(sex_clash)) {
  warning(nrow(sex_clash), " samples in ",
          dplyr::n_distinct(sex_clash$Subject),
          " subject(s) have inconsistent Sex across timepoints; resolve before ",
          "submission (see Reviewer 1, comment 1)")
  print(as.data.frame(sex_clash[, c("Sample ID", "Cohort", "Subject",
                                    "Timepoint", "Sex", "Age")]))
}

# (c) snmC-seq pseudobulk QC (src/meth/01b_meth_pseudobulk_qc.R)
pbqc_supp     <- read.csv(pbqc_csv, stringsAsFactors = FALSE, check.names = FALSE)
pbqc_grp_supp <- read.csv(pbqc_grp_csv, stringsAsFactors = FALSE, check.names = FALSE)
message("snmC-seq pseudobulk QC: ", nrow(pbqc_supp), " pseudobulks, ",
        nrow(pbqc_grp_supp), " exposure group x cell type combinations")

# (d) covariate balance (07_6) and adjusted-vs-unadjusted DARs (07_3), as separate sheets
bal_csv <- file.path(fig_dir, "covariate_balance_summary.csv")
adj_csv <- file.path(fig_dir, "confounder_adjusted_DAR_summary.csv")
stopifnot(file.exists(bal_csv), file.exists(adj_csv))

bal_supp <- read.csv(bal_csv, stringsAsFactors = FALSE) %>%
  dplyr::transmute(
    `QC metric`                              = covariate,
    `Comparisons tested`                     = n_comparisons,
    `Median |SMD|`                           = signif(median_abs_SMD, 3),
    `Median |SMD| expected under the null`    = signif(null_median_abs_SMD, 3),
    `Max |SMD|`                              = signif(max_abs_SMD, 3),
    `Comparisons imbalanced (permutation)`   = n_imbalanced_perm,
    `Smallest permutation p`                 = signif(min_p_perm, 3)
  )

adj_supp <- read.csv(adj_csv, stringsAsFactors = FALSE) %>%
  dplyr::transmute(
    `Cell type`                    = cell,
    `Comparison`                   = comparison,
    `Adjustment set`               = adj_set,
    `DARs, unadjusted`             = DARs_unadjusted,
    `DARs, adjusted`               = DARs_adjusted,
    `Shared`                       = shared,
    `Recovered (%)`                = signif(recovered_pct, 3),
    `Direction concordance (%)`    = signif(sign_concordance_pct, 3),
    `Fold-change correlation (r)`  = signif(lfc_pearson_all, 3),
    `Regions tested`               = n_regions_tested
  ) %>%
  dplyr::arrange(`Cell type`, `Comparison`, `Adjustment set`)

message("Covariate balance: ", nrow(bal_supp), " metrics, ",
        sum(bal_supp$`Comparisons imbalanced (permutation)`), " imbalanced comparisons in total")
message("Confounder-adjusted DARs: ", nrow(adj_supp), " cell x comparison x design rows")

# (e) per-PC covariate association at pseudobulk level (S4) and within-cell-type exposure variance (S8)
ct_assoc_csv  <- file.path(fig_dir, "dim_covariate_association_by_celltype.csv")
within_ct_csv <- file.path(repo_dir, "sample_annots/cvar_diffs",
  "varpart_within_celltype.csv")
read_optional <- function(path, label) {
  if (!file.exists(path)) {
    warning(label, " not found at ", path, "; that sheet will be skipped.")
    return(NULL)
  }
  read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}
ct_assoc_supp  <- read_optional(ct_assoc_csv, "Cell-type association table")
within_ct_supp <- read_optional(within_ct_csv,
  "Within-cell-type exposure variance")

# (f) cluster-to-cell-type Jaccard matrix (S3), written fresh from 03_annotate.R;
#     the carried-over sheet had lost its decimal points (0.4947 -> 4947)
jacc_supp <- read.delim(jacc_tsv, stringsAsFactors = FALSE, check.names = FALSE)
jacc_cols <- setdiff(colnames(jacc_supp), c("Cluster", "Final_CellType", "N_cells"))
stopifnot(all(jacc_supp[, jacc_cols] >= 0 & jacc_supp[, jacc_cols] <= 1))
message("Jaccard matrix: ", nrow(jacc_supp), " clusters x ", length(jacc_cols), " labels")

# (g) moderate vs severe DAR overlap (08_1_chraccr_plots.R), written beside the S11 DAR table
modsev <- read.csv(modsev_csv, stringsAsFactors = FALSE)
stopifnot(nrow(modsev) == 1,
          modsev$shared + modsev$moderate_only == modsev$moderate_DARs,
          modsev$shared + modsev$severe_only == modsev$severe_DARs)
modsev_supp <- data.frame(
  `Moderate vs severe DAR overlap` = c(
    "DARs, moderate vs control",
    "DARs, severe vs control",
    "Shared",
    "Moderate only",
    "Severe only",
    "Direction concordance among shared (%)",
    "Fold-change correlation among shared (r)"),
  Value = c(modsev$moderate_DARs, modsev$severe_DARs, modsev$shared,
            modsev$moderate_only, modsev$severe_only,
            modsev$pct_sign_concordant, modsev$shared_lfc_pearson),
  check.names = FALSE
)
message("Moderate vs severe DARs: ", modsev$shared, " shared of ",
        modsev$moderate_DARs, " moderate and ", modsev$severe_DARs, " severe")

# (f) miloR, HIV CD8+ T cells (Table S22); stage labels by position, as in 10_tcells.R
milo_supp <- read.csv(milo_csv, stringsAsFactors = FALSE) %>%
  dplyr::transmute(
    Neighbourhood = Nhood,
    `Majority cluster` = Cluster,
    `Fraction of cells in majority cluster` = round(Cluster_fraction, 3),
    `log2FC chronic vs pre` = logFC,
    logCPM, F, `P value` = PValue, FDR, `Spatial FDR` = SpatialFDR,
    `Significant (spatial FDR < 0.1)` = !is.na(SpatialFDR) & SpatialFDR < 0.1
  ) %>%
  dplyr::arrange(`Spatial FDR`)
milo_seeds <- read.csv(milo_seed_csv, stringsAsFactors = FALSE)
milo_seed_supp <- data.frame(
  `Pseudo-replicate seed` = c(as.character(milo_seeds$seed), "median"),
  `Significant, real labels` = c(milo_seeds$n_sig_real_labels,
                                 median(milo_seeds$n_sig_real_labels)),
  `Significant, permuted labels` = c(milo_seeds$n_sig_permuted_null,
                                     median(milo_seeds$n_sig_permuted_null)),
  check.names = FALSE
)
message(sprintf("miloR: %d / %d neighbourhoods at spatial FDR < 0.1; pseudo-replicate median %s real vs %s permuted",
                sum(milo_supp$`Significant (spatial FDR < 0.1)`), nrow(milo_supp),
                median(milo_seeds$n_sig_real_labels), median(milo_seeds$n_sig_permuted_null)))

new_content <- list(
  "Table S22"  = milo_supp,
  "Table S3"   = jacc_supp,
  "Table S4"   = ct_assoc_supp,
  "Table S6"   = comp_supp,
  "Table S8"   = within_ct_supp,
  "Table S12"  = bal_supp,
  "Table S13"  = adj_supp,
  "Table S16"  = allc_supp,
  "Table S17"  = allc_sample_supp,
  "Table S18"  = pbqc_supp,
  "Table S20"  = pbqc_grp_supp
)
new_content <- new_content[!vapply(new_content, is.null, logical(1))]

## ---- 3. Rename the carried-over sheets --------------------------------------
wb <- openxlsx::loadWorkbook(supp_in)

if (all(names(new_content) %in% names(wb)) &&
    identical(dim(openxlsx::readWorkbook(wb, "Table S6")), dim(comp_supp))) {
  message("Workbook already assembled; nothing to do.")
} else {
  for (nm in intersect(drop_sheets, names(wb))) {
    openxlsx::removeWorksheet(wb, nm)
    message("Removed retired sheet: ", nm)
  }

  # temp prefix first: incoming and final names overlap, so rename via a temp name
  renames <- data.frame(
    old = unname(source_sheet),
    new = names(source_sheet),
    stringsAsFactors = FALSE
  )
  renames <- renames[renames$old != renames$new, , drop = FALSE]

  tmp_map <- list()
  for (i in seq_len(nrow(renames))) {
    old_i <- renames$old[i]
    new_i <- renames$new[i]
    if (old_i %in% names(wb)) {
      tmp_i <- paste0("__tmp__", new_i)
      openxlsx::renameWorksheet(wb, old_i, tmp_i)
      tmp_map[[tmp_i]] <- new_i
    }
  }
  for (tmp_i in names(tmp_map)) {
    openxlsx::renameWorksheet(wb, tmp_i, tmp_map[[tmp_i]])
  }
  message("Renamed ", length(tmp_map), " sheet(s)")

  ## ---- 4. Insert the new tables ---------------------------------------------
  hdr <- openxlsx::createStyle(textDecoration = "bold")
  for (nm in names(new_content)) {
    if (nm %in% names(wb)) openxlsx::removeWorksheet(wb, nm)
    openxlsx::addWorksheet(wb, nm)
    dat <- new_content[[nm]]
    openxlsx::writeData(wb, nm, dat, withFilter = TRUE, headerStyle = hdr)
    # auto-width is slow on tens of thousands of rows
    if (nrow(dat) < 5000) {
      openxlsx::setColWidths(wb, nm, cols = seq_along(dat), widths = "auto")
    } else {
      openxlsx::setColWidths(wb, nm, cols = seq_along(dat), widths = 18)
    }
    message("Wrote ", nm, " (", nrow(dat), " rows)")
  }

  # S11 is carried over; the overlap summary goes two columns right of the DAR table
  s11 <- openxlsx::readWorkbook(wb, "Table S11")
  stopifnot(nrow(s11) == modsev$severe_DARs)
  openxlsx::writeData(wb, "Table S11", modsev_supp, startCol = ncol(s11) + 2,
                      headerStyle = hdr)
  openxlsx::setColWidths(wb, "Table S11", cols = ncol(s11) + 2:3, widths = c(40, 10))
  message("Wrote the moderate vs severe overlap beside Table S11")

  # S22: pseudo-replicate real vs permuted counts, two columns right of the neighbourhood table
  openxlsx::writeData(wb, "Table S22", milo_seed_supp, startCol = ncol(milo_supp) + 2,
                      headerStyle = hdr)
  openxlsx::setColWidths(wb, "Table S22", cols = ncol(milo_supp) + 2:4, widths = c(22, 24, 28))
  message("Wrote the pseudo-replicate summary beside Table S22")

  # S21 is carried over with log2FC stored as text with a decimal comma
  s21 <- openxlsx::readWorkbook(wb, "Table S21")
  s21$log2FC <- as.numeric(sub(",", ".", s21$log2FC, fixed = TRUE))
  stopifnot(!anyNA(s21$log2FC))
  openxlsx::writeData(wb, "Table S21", s21, headerStyle = hdr)
  message("Stored Table S21 log2FC as numbers (", nrow(s21), " rows)")

  # S1 is carried over; hiv1/10/11/12 stage labels fixed (utils/helpers.R)
  s1 <- openxlsx::readWorkbook(wb, "Table S1")
  s1 <- fix_hiv_labels(s1, sample_col = "arrow_name", group_col = "exposure_group",
                       id_col = "sampleId")
  if ("exposure_grouping" %in% names(s1)) {
    hiv <- grepl("^HIV_", s1$exposure_group)
    s1$exposure_grouping[hiv] <- dplyr::recode(s1$exposure_group[hiv],
      HIV_ctrl = "healthy", HIV_acu = "acute", HIV_chr = "chronic")
  }
  # OP (R1, 1a): sex was copied wrongly from the snmC annotation for 15 samples; take sex
  # from there again and give each sample its OP subject in record_id (utils/helpers.R)
  op <- s1$exposure_type == "OP"
  op_meta <- op_subject_meta(s1$arrow_name[op], file.path(annot, "allc_full_sampleannot_290823.tsv"))
  stopifnot(identical(as.numeric(s1$Age[op]), op_meta$Age))
  message(sprintf("Table S1: OP sex corrected for %d of %d samples; %d samples from %d OP subjects",
                  sum(s1$Sex[op] != op_meta$Sex, na.rm = TRUE), sum(!is.na(op_meta$Sex)),
                  sum(!is.na(op_meta$subject)), dplyr::n_distinct(na.omit(op_meta$subject))))
  s1$Sex[op]       <- op_meta$Sex
  s1$record_id[op] <- op_meta$subject
  openxlsx::writeData(wb, "Table S1", s1, headerStyle = hdr)
  message("Table S1: HIV stage labels fixed for hiv1, hiv10, hiv11, hiv12")

  ## ---- 5. Order the sheets to match final_layout ----------------------------
  # one sheet per final_layout row, so the order is the layout order
  want  <- final_layout$new[final_layout$new %in% names(wb)]
  other <- setdiff(names(wb), c(want, "Index"))
  if (length(other)) {
    warning("Sheet(s) not declared in final_layout, appended at the end: ",
            paste(other, collapse = ", "))
  }
  missing <- setdiff(final_layout$new, names(wb))
  if (length(missing)) {
    warning("Declared in final_layout but absent from the workbook: ",
            paste(missing, collapse = ", "),
            " -- the numbering will have a gap; fix the missing input and re-run.")
  }
  ord_names <- c("Index"[("Index" %in% names(wb))], want, other)
  openxlsx::worksheetOrder(wb) <- match(ord_names, names(wb))

  ## ---- 6. Rebuild the Index sheet -------------------------------------------
  # built from final_layout, so it cannot drift from the sheet names
  idx <- data.frame(
    Table = final_layout$new,
    Description = final_layout$description,
    stringsAsFactors = FALSE
  )
  idx <- idx[idx$Table %in% names(wb), , drop = FALSE]

  if ("Index" %in% names(wb)) openxlsx::removeWorksheet(wb, "Index")
  openxlsx::addWorksheet(wb, "Index")
  openxlsx::writeData(wb, "Index", idx, headerStyle = hdr)
  openxlsx::setColWidths(wb, "Index", cols = 1:2, widths = c(14, 110))
  # one call: a second worksheetOrder() assignment resets the layout order set in section 5
  openxlsx::worksheetOrder(wb) <- match(c("Index", want, other), names(wb))

  openxlsx::saveWorkbook(wb, supp_out, overwrite = TRUE)
  message("Wrote ", supp_out, " (", nrow(idx), " tables)")
}
