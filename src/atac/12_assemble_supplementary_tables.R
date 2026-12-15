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
#   S23   Cell-type annotation without batch correction, per sample
#   S24   Per-motif TF activity statistics behind the footprint figures
#   S25   Cross-modality concordance of T-cell populations
#   S26   COVID-19 vs influenza fold-change correlation, permutation null
#   S27   Marker-gene profiles per batch x exposure group x cell type (01_v3)
#   S28   Altius vs JASPAR 2020 by motif archetype (13_cvar_analysis.R)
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
sex_lda_csv   <- file.path(fig_dir, "sex_lda_classifier_metrics.csv")
annot_conf_csv <- file.path(fig_dir, "annotation_confidence_per_sample.csv")
tex_markers_csv <- file.path(fig_dir, "tex_cluster_markers_FDR0.05_LFC0.25.csv")
tex_peaks_csv  <- file.path(fig_dir, "tex_diff_peaks_FDR0.1_LFC1.csv")
tex_sig_csv    <- file.path(fig_dir, "tex_exhaustion_signature.csv")
cl_markers_csv <- file.path(fig_dir, "main_cluster_markers_nonimputed.csv")
c19_motif_csv  <- file.path(fig_dir, "c19_mono_severe_vs_control_motif_stats.csv")
xmod_csv       <- file.path(fig_dir, "crossmodal_tcell_concordance.csv")
xmod_hc_csv    <- file.path(fig_dir, "crossmodal_highconcordance_summary.csv")
xmod_conf_csv  <- file.path(fig_dir, "crossmodal_tcell_confusion.csv")
flu_null_csv   <- file.path(fig_dir, "l2fc_mono_cd14_c19_vs_flu_null.csv")
marker_csv     <- file.path(fig_dir, "marker_activity_exposure_summary.csv")
arch_csv       <- file.path(fig_dir, "motif_collection_archetype_agreement.csv")
coll_csv       <- file.path(fig_dir, "motif_collection_robustness.csv")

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
    "counts, so a row does not sum to the cluster size. The last two columns list the",
    "defining genes per cluster from non-imputed gene scores, ordered by mean difference:",
    "canonical markers and the top 10 genes (Wilcoxon test with matched background,",
    "FDR <= 0.05, log2FC >= 0.25)"),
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
  "Table S9",    paste(
    "Differential gene activity (non-imputed gene scores) of each CD8+ memory T-cell",
    "subcluster in the HIV cohort against the other subclusters (Wilcoxon test with TSS",
    "enrichment and fragment-count matched background; FDR <= 0.05, log2FC >= 0.25);",
    "the columns to the right give the exhaustion signature score (mean z-scored gene",
    "score of PDCD1, HAVCR2, TIGIT, LAG3, CTLA4, TOX, ENTPD1 and CXCL13) per subcluster",
    "against the other subclusters (two-sided Wilcoxon, Bonferroni) and the number of",
    "subjects with a higher mean score"),
  "Table S10",   paste(
    "Differentially accessible cCREs in exhausted (C1, C2) versus other CD8+ memory T cells",
    "in the HIV cohort (Wilcoxon test with matched background; FDR <= 0.1, |log2FC| >= 1)"),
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
    "Differential gene expression derived from scRNA-seq for CD14+ monocytes",
    "(control vs severe COVID-19; filtered: adj p < 0.05 and |log2FC| > 0.5)"),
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
    "and within-subject permuted stage labels"),
  "Table S23",   paste(
    "Cell-type annotation without batch correction, per sample and cell type: number of",
    "cells, fraction assigned to the same cell type when clustering the uncorrected",
    "IterativeLSI embedding, fraction whose scRNA-seq label transfer (uncorrected",
    "embedding) agrees with the final annotation, and the median label-transfer score"),
  "Table S24",   paste(
    "Per-motif TF activity statistics behind the footprint figures. Memory minus naive",
    "in CD4+ and CD8+ T cells (Figure 4D, Supplementary Figure 9): z-score difference and",
    "P values from the two-sided parametric tests of chromVAR differentialDeviations and its",
    "methylTFR adaptation, BH-adjusted. Severe COVID-19 minus control in CD14+ monocytes",
    "(Figure 5D): z-score difference and two-sided Wilcoxon rank-sum P values, BH-adjusted"),
  "Table S25",   paste(
    "Cross-modality concordance of the T-cell populations in Figure 4, per cohort: fraction",
    "of accessibility cells whose nearest methylation cell in the CCA embedding comes from the",
    "matching sorted population, and the reverse. Right: memory minus naive chromVAR differences",
    "recomputed on concordant accessibility cells only, compared with all cells (Pearson r and",
    "fraction of motifs with the same sign, 632 JASPAR 2020 motifs). Far right: confusion table of",
    "each T-cell label against the label of its nearest cell in the other modality"),
  "Table S26",   paste(
    "Correlation of CD14+ monocyte accessibility fold changes between COVID-19 and influenza",
    "comparisons (25,000 peaks): Pearson r, parametric P value, two-sided empirical P value from",
    "1,000 peak-label permutations, and the 95th percentile of the permuted r"),
  "Table S27",   paste(
    "Canonical marker-gene profiles per batch, exposure group and cell type: number of samples,",
    "median correlation of each sample's centred marker profile (non-imputed gene scores) with its",
    "own cell type's mean profile, fraction of samples whose best-matching cell type is their own,",
    "the top three markers and how many of them are among the cell type's overall top three"),
  "Table S28",   paste(
    "Altius versus JASPAR 2020 motif collections, grouped by the archetype clusters of",
    "Vierstra et al. (v1.0; each JASPAR motif assigned to the archetype of its TF): agreement per",
    "archetype for cell-type signatures and exposure effects (same sign, Pearson r, number of",
    "tests with BH-adjusted P < 0.05). Right: z-score difference and adjusted P value per",
    "archetype, comparison and cell type in each collection")
)

# final numbering = order of first citation in the manuscript, related tables kept together
table_renumber <- c(
  "Table S1" = "Table S1",   "Table S2" = "Table S2",   "Table S3" = "Table S3",   "Table S23" = "Table S4",
  "Table S27" = "Table S5",  "Table S4" = "Table S6",   "Table S5" = "Table S7",   "Table S28" = "Table S8",
  "Table S6" = "Table S9",   "Table S7" = "Table S10",  "Table S8" = "Table S11",  "Table S9" = "Table S12",
  "Table S22" = "Table S13", "Table S10" = "Table S14", "Table S26" = "Table S15", "Table S11" = "Table S16",
  "Table S12" = "Table S17", "Table S13" = "Table S18", "Table S14" = "Table S19", "Table S15" = "Table S20",
  "Table S16" = "Table S21", "Table S17" = "Table S22", "Table S18" = "Table S23", "Table S25" = "Table S24",
  "Table S19" = "Table S25", "Table S24" = "Table S26", "Table S20" = "Table S27", "Table S21" = "Table S28"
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
# sample, condition and age from allc_full (shifted in the final csv)
full_annot <- read.delim(file.path(annot, "allc_full_sampleannot_290823.tsv"), stringsAsFactors = FALSE)
i <- match(allc_raw$Cell_UID, full_annot$Cell_UID)
allc_raw$Common_Minimal_Informative_ID[!is.na(i)] <- full_annot$CommonMinID[i[!is.na(i)]]
allc_raw$condition[!is.na(i)] <- full_annot$condition[i[!is.na(i)]]
allc_raw$age[!is.na(i)] <- full_annot$sample_age[i[!is.na(i)]]
drop_cols <- c("", "X", "allC_FilePathfull")
allc_supp <- allc_raw[, !colnames(allc_raw) %in% drop_cols, drop = FALSE]

# restrict to the post-QC cell set (22,488 cells); fallback: the filters of src/integration/01_prepare_sampleannot.R
meth_qc_rds <- "/icbb/projects/igunduz/DARPA_analysis/artemis_031023/rawData/cellAnnot_meth.rds"

if (file.exists(meth_qc_rds)) {
  qc_cells <- readRDS(meth_qc_rds)
  cell_ids <- if ("Cell_UID" %in% colnames(qc_cells)) qc_cells[["Cell_UID"]] else rownames(qc_cells)
  cell_ids <- unique(stats::na.omit(as.character(cell_ids)))
  allc_supp <- allc_supp[allc_supp$Cell_UID %in% cell_ids, , drop = FALSE]
} else {
  atac_cc <- file.path(annot, "cellColData.tsv.gz")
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
      Cohort == "OP"       ~ sub("^OP_", "", condition),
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

# (c) snmC-seq pseudobulk QC (src/meth/01b_meth_pseudobulk_qc.R)
pbqc_supp     <- read.csv(pbqc_csv, stringsAsFactors = FALSE, check.names = FALSE)
pbqc_grp_supp <- read.csv(pbqc_grp_csv, stringsAsFactors = FALSE, check.names = FALSE)

# (d) covariate balance (07_6) and adjusted-vs-unadjusted DARs (07_3), as separate sheets
bal_csv <- file.path(fig_dir, "covariate_balance_summary.csv")
adj_csv <- file.path(fig_dir, "confounder_adjusted_DAR_summary.csv")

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


# (e) per-PC covariate association at pseudobulk level (S4) and within-cell-type exposure variance (S8)
ct_assoc_csv  <- file.path(fig_dir, "dim_covariate_association_by_celltype.csv")
within_ct_csv <- file.path(repo_dir, "sample_annots/cvar_diffs",
  "varpart_within_celltype.csv")
read_optional <- function(path, label) {
  if (!file.exists(path)) {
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
# defining genes per cluster as list columns, so S3 is one table
cl_genes <- read.csv(cl_markers_csv, stringsAsFactors = FALSE) %>%
  dplyr::arrange(dplyr::desc(MeanDiff)) %>%
  dplyr::group_by(Cluster = cluster) %>%
  dplyr::summarise(`Canonical markers` = paste(gene[marker == "canonical"], collapse = ", "),
                   `Top 10 defining genes` = paste(gene[marker == "top 10"], collapse = ", "),
                   .groups = "drop")
jacc_supp <- dplyr::left_join(jacc_supp, cl_genes, by = "Cluster")

# (g) moderate vs severe DAR overlap (08_1_chraccr_plots.R), written beside the S11 DAR table
modsev <- read.csv(modsev_csv, stringsAsFactors = FALSE)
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

# (h) per-motif statistics behind the footprint figures (Table S24)
fp_tcell <- dplyr::bind_rows(lapply(list(CD4 = c("thmem", "TH", "cd4tmem"), CD8 = c("tcmem", "TC", "cd8tmem")), function(f) {
  g_m <- readRDS(file.path(annot, paste0("group_diff_", f[1], "_mtfr.rds")))
  d_m <- readRDS(file.path(annot, paste0("diff_res_", f[2], "_two.sided.rds")))
  g_c <- readRDS(file.path(annot, paste0("group_diff_", f[3], "_cvar.rds")))
  d_c <- readRDS(file.path(annot, paste0("diff_res_", f[3], "_cvar.rds")))
  m <- rownames(g_m)
  data.frame(motif = m,
             methylTFR_diff = -g_m$diff, methylTFR_p = d_m[m, "p_value"], methylTFR_padj = d_m[m, "p_value_adjusted"],
             chromVAR_diff = -g_c[m, "group_diff"], chromVAR_p = d_c[m, "p_value"], chromVAR_padj = d_c[m, "p_value_adjusted"])
}), .id = "lineage") %>%
  dplyr::mutate(comparison = paste(lineage, "T cells, memory minus naive")) %>%
  dplyr::select(-lineage)
fp_mono <- read.csv(c19_motif_csv, stringsAsFactors = FALSE) %>%
  dplyr::transmute(comparison = "CD14+ monocytes, severe COVID-19 minus control", motif = Motif,
                   methylTFR_diff = mTFR_diff, methylTFR_p = mTFR_pval, methylTFR_padj = mTFR_padj,
                   chromVAR_diff = cVAR_diff, chromVAR_p = cVAR_pval, chromVAR_padj = cVAR_padj)
fp_stats <- dplyr::bind_rows(fp_tcell, fp_mono) %>%
  dplyr::mutate(TF = sub("^[^_]*_", "", motif)) %>%
  dplyr::relocate(comparison, TF, motif)
write.csv(fp_stats, file.path(fig_dir, "footprint_motif_stats.csv"), row.names = FALSE)

new_content <- list(
  "Table S25"  = read.csv(xmod_csv, stringsAsFactors = FALSE),
  "Table S26"  = read.csv(flu_null_csv, stringsAsFactors = FALSE),
  "Table S27"  = read.csv(marker_csv, stringsAsFactors = FALSE),
  "Table S28"  = read.csv(arch_csv, stringsAsFactors = FALSE, check.names = FALSE),
  "Table S2"   = read.csv(sex_lda_csv, stringsAsFactors = FALSE),
  "Table S9"   = read.csv(tex_markers_csv, stringsAsFactors = FALSE),
  "Table S10"  = read.csv(tex_peaks_csv, stringsAsFactors = FALSE),
  "Table S22"  = milo_supp,
  "Table S23"  = read.csv(annot_conf_csv, stringsAsFactors = FALSE),
  "Table S24"  = fp_stats,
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

if (!(all(names(new_content) %in% names(wb)) &&
      identical(dim(openxlsx::readWorkbook(wb, "Table S6")), dim(comp_supp)))) {
  for (nm in intersect(drop_sheets, names(wb))) {
    openxlsx::removeWorksheet(wb, nm)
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
  }

  # S11 is carried over; the overlap summary goes two columns right of the DAR table
  s11 <- openxlsx::readWorkbook(wb, "Table S11")
  openxlsx::writeData(wb, "Table S11", modsev_supp, startCol = ncol(s11) + 2,
                      headerStyle = hdr)
  openxlsx::setColWidths(wb, "Table S11", cols = ncol(s11) + 2:3, widths = c(40, 10))

  # S22: pseudo-replicate real vs permuted counts, two columns right of the neighbourhood table
  openxlsx::writeData(wb, "Table S22", milo_seed_supp, startCol = ncol(milo_supp) + 2,
                      headerStyle = hdr)
  openxlsx::setColWidths(wb, "Table S22", cols = ncol(milo_supp) + 2:4, widths = c(22, 24, 28))

  # S9: exhaustion signature per subcluster, two columns right of the marker table
  openxlsx::writeData(wb, "Table S9", read.csv(tex_sig_csv, stringsAsFactors = FALSE),
                      startCol = ncol(new_content[["Table S9"]]) + 2, headerStyle = hdr)

  # S25 and S28: second table two columns right of the first
  openxlsx::writeData(wb, "Table S25", read.csv(xmod_hc_csv, stringsAsFactors = FALSE),
                      startCol = ncol(new_content[["Table S25"]]) + 2, headerStyle = hdr)
  openxlsx::writeData(wb, "Table S25", read.csv(xmod_conf_csv, stringsAsFactors = FALSE),
                      startCol = ncol(new_content[["Table S25"]]) + ncol(read.csv(xmod_hc_csv)) + 3, headerStyle = hdr)
  openxlsx::writeData(wb, "Table S28", read.csv(coll_csv, stringsAsFactors = FALSE, check.names = FALSE),
                      startCol = ncol(new_content[["Table S28"]]) + 2, headerStyle = hdr)

  # S21 is carried over with log2FC stored as text with a decimal comma
  s21 <- openxlsx::readWorkbook(wb, "Table S21")
  s21$log2FC <- as.numeric(sub(",", ".", s21$log2FC, fixed = TRUE))
  openxlsx::writeData(wb, "Table S21", s21, headerStyle = hdr)

  # S1 is carried over; hiv1/10/11/12 stage labels fixed (utils/helpers.R)
  s1 <- openxlsx::readWorkbook(wb, "Table S1")
  s1 <- fix_hiv_labels(s1, sample_col = "arrow_name", group_col = "exposure_group",
                       id_col = "sampleId")
  if ("exposure_grouping" %in% names(s1)) {
    hiv <- grepl("^HIV_", s1$exposure_group)
    s1$exposure_grouping[hiv] <- dplyr::recode(s1$exposure_group[hiv],
      HIV_ctrl = "healthy", HIV_acu = "acute", HIV_chr = "chronic")
  }
  # OP sex and subject (record_id) from the snmC annotation
  op <- s1$exposure_type == "OP"
  op_meta <- op_subject_meta(s1$arrow_name[op], file.path(annot, "allc_full_sampleannot_290823.tsv"))
  s1$Sex[op]       <- op_meta$Sex
  s1$record_id[op] <- op_meta$subject
  openxlsx::writeData(wb, "Table S1", s1, headerStyle = hdr)

  ## ---- 4b. Renumber to the final order ----------------------------------------
  ren <- table_renumber[names(table_renumber) %in% names(wb) & names(table_renumber) != table_renumber]
  for (nm in names(ren)) openxlsx::renameWorksheet(wb, nm, paste0("__tmp__", nm))
  for (nm in names(ren)) openxlsx::renameWorksheet(wb, paste0("__tmp__", nm), ren[[nm]])
  final_layout$new <- unname(table_renumber[final_layout$new])
  final_layout <- final_layout[order(as.integer(sub("Table S", "", final_layout$new))), ]

  ## ---- 5. Order the sheets to match final_layout ----------------------------
  # one sheet per final_layout row, so the order is the layout order
  want  <- final_layout$new[final_layout$new %in% names(wb)]
  other <- setdiff(names(wb), c(want, "Index"))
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
}
