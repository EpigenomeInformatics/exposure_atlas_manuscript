#!/usr/bin/env Rscript

#####################################################################
# 02_2_run_RnBeads_C19.R
# COVID-19 monocyte differential methylation with corrected sample labels
# allc_sample_annot_final.csv has shifted sample/condition labels for COVID cells;
# allc_full_sampleannot_290823.tsv has the correct ones. Nothing existing is overwritten.
# Same test as the published run: site-level limma combined per peak.
# Usage: Rscript 02_2_run_RnBeads_C19.R severe|check|mild|covid|mono1|mono2
#   severe: 13 severe samples vs 12 controls, corrected labels
#   check:  published data and labels, should give about the published 2,073 DMRs
#   mild:   12 mild samples vs 12 controls, corrected labels
#   covid:  all 25 COVID samples vs 12 controls, corrected labels
#   mono1:  6 severe samples with > 50% Monocyte1 cells vs 12 controls, corrected labels
#   mono2:  the other 7 severe samples vs 12 controls, corrected labels
#   Monocyte1 = cell cluster of Wang et al. 2026 (github.com/wangwl/ECHO, Figure2/COVID.meta.csv)
#####################################################################
set.seed(42)
mode <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(mode %in% c("severe", "check", "mild", "covid", "mono1", "mono2"))
suppressPackageStartupMessages({
  library(RnBeads)
  library(dplyr)
  library(data.table)
})
repo_dir <- "/scratch/icbb/igunduz/irem_github/exposure_atlas_manuscript"
source(file.path(repo_dir, "utils/createPseudoBulks.R"))

# helpers createPseudoBulks expects in the global environment
mcParseR <- function(pattern) {
  IUPAC_table <- c("A" = "A", "T" = "T", "C" = "C", "G" = "G", "R" = "AG", "Y" = "CT", "S" = "GC", "W" = "AT",
                   "K" = "GT", "M" = "AC", "B" = "CGT", "D" = "AGT", "H" = "ATC", "V" = "ACG", "N" = "ATCGN")
  if (pattern == "CGN") return(c("CGA", "CGC", "CGG", "CGT"))
  positions <- vector()
  for (base in unlist(strsplit(toupper(pattern), split = ""))) {
    pos <- as.character(IUPAC_table[base])
    positions <- c(positions, if (nchar(pos) > 3) unlist(strsplit(pos, split = "")) else pos)
  }
  if (NROW(positions) > 3) {
    beg <- positions[1:2]
    return(sapply(positions[-c(1:2)], function(i) stringr::str_flatten(c(beg, i)), USE.NAMES = FALSE))
  }
  stringr::str_flatten(positions)
}
chunkeR <- function(files, size = 50) split(files, ceiling(seq_along(files) / size))
cleanMem <- function() invisible(gc())

pb_dir <- "/icbb/projects/igunduz/DARPA/data/pseudoBulks/perSample_C19mono_relabelled_131226"
import_dir <- "/icbb/projects/igunduz/DARPA_analysis/rnbeads_C19_mono_relabelled_131226"
analysis_dir <- "/icbb/projects/igunduz/DARPA_analysis/rnbeads_C19_mono_relabelled_sitelevel"
old_dir <- "/icbb/projects/igunduz/DARPA_analysis/rnbeads_C19_monosub_080425_V2/Monocyte/C19_sev_vs_Ctrl/reports"
for (d in c(pb_dir, import_dir, analysis_dir)) if (!dir.exists(d)) dir.create(d, recursive = TRUE)

mono_1 <- c("CoV_S_S15_D1", "CoV_S_S11_D3", "CoV_S_S7_D1", "CoV_S_S11_D1")
mono1_corrected <- c("CoV_S_S15_D1", "CoV_S_S15_D7", "CoV_S_S8_D1", "CoV_S_S17_D7", "CoV_S_S17_D14", "CoV_S_S6_D1")

global_peaklist <- readRDS("/icbb/projects/igunduz/DARPA_analysis/artemis_031023/rawData/regionsGR.rds") %>%
  as.data.frame() %>%
  dplyr::select(Chromosome = seqnames, Start = start, End = end)
rnb.set.annotation(type = "archr_peaks", regions = global_peaklist, assembly = "hg38")

rs_path <- file.path(import_dir, "rnb.set_preprocessed")
if (!dir.exists(rs_path)) {
  # ---- corrected cell annotation: COVID labels from allc_full, controls from the final csv ----
  final <- fread(file.path(repo_dir, "sample_annots/allc_sample_annot_final.csv"))
  full <- fread(file.path(repo_dir, "sample_annots/allc_full_sampleannot_290823.tsv"))
  cells <- final[cell_type == "Monocyte"]
  cells[, `:=`(sample_id = full$CommonMinID[match(Cell_UID, full$Cell_UID)],
               condition_fixed = full$condition[match(Cell_UID, full$Cell_UID)])]
  cells[condition == "CommercialControl_healthy", `:=`(sample_id = Common_Minimal_Informative_ID,
                                                       condition_fixed = condition)]
  cells <- cells[condition_fixed %in% c("COVID_severe", "COVID_mild", "CommercialControl_healthy")]
  cells[, allc_path := gsub("/icbb/projects/igunduz/DARPA/", "/icbb/projects/share/datasets/ECHO/", allC_FilePathfull)]
  cells[!file.exists(allc_path), allc_path := allC_FilePathfull]

  # ---- per-sample monocyte pseudobulks, same settings as 01_meth_pseudobulks.R ----
  createPseudoBulks(cells,
    filePathCol = "allc_path", sampleIdCol = "sample_id",
    numThreads = 30, mcType = "CGN", groupName = "cell_type", singleBP = TRUE,
    groupName2 = "sample_id", fileType = "allc", singleCovOff = 99999,
    indexed = FALSE, excludeChr = c("chrX", "chrY", "chrM", "chrL"), outputDir = pb_dir
  )

  sannot <- cells[, .(n_cells = .N), by = .(sample_id, condition = condition_fixed)]
  sannot[, bedFile := paste0("Monocyte_", sample_id, ".bedGraph")]
  sannot[, C19_sev_vs_Ctrl := dplyr::case_when(condition == "CommercialControl_healthy" ~ "C19_ctrl",
                                               condition == "COVID_severe" & sample_id %in% mono_1 ~ "C19_sev_mono1",
                                               condition == "COVID_severe" ~ "C19_sev_mono2")]
  sannot[, C19_sevall_vs_Ctrl := dplyr::case_when(condition == "CommercialControl_healthy" ~ "C19_ctrl",
                                                  condition == "COVID_severe" ~ "C19_sev")]
  sannot[, C19_mild_vs_Ctrl := dplyr::case_when(condition == "CommercialControl_healthy" ~ "C19_ctrl",
                                                condition == "COVID_mild" ~ "C19_mild")]
  setcolorder(sannot, c("sample_id", "condition", "bedFile"))
  fwrite(sannot, file.path(pb_dir, "Monocyte_C19_relabelled_sampleannot.tsv"), sep = "\t")
  fwrite(sannot, file.path(repo_dir, "figures/c19_mono_relabelled_samples.csv"))

  # ---- RnBeads import and preprocessing, same options as 02_2_run_RnBeads_C19.R ----
  cmp_cols <- c("C19_sev_vs_Ctrl", "C19_sevall_vs_Ctrl", "C19_mild_vs_Ctrl")
  report_dir <- file.path(import_dir, "reports")
  rnb.initialize.reports(report_dir)
  parallel.setup(30)
  rnb.options(
    analysis.name = "Monocyte_C19_relabelled",
    assembly = "hg38",
    import.table.separator = "\t",
    region.aggregation = "sum",
    import.default.data.type = "data.dir",
    import.bed.style = "bismarkCytosine",
    filtering.sex.chromosomes.removal = TRUE,
    disk.dump.big.matrices = TRUE,
    strand.specific = FALSE,
    enforce.memory.management = TRUE,
    differential.comparison.columns.all.pairwise = cmp_cols,
    differential.enrichment.lola = FALSE,
    identifiers.column = "bedFile",
    region.types = c("archr_peaks")
  )
  rnb.set <- rnb.run.import(data.source = c(pb_dir, file.path(pb_dir, "Monocyte_C19_relabelled_sampleannot.tsv"), 3),
                            data.type = "bs.bed.dir", dir.reports = report_dir)$rnb.set
  rnb.set <- rnb.run.preprocessing(rnb.set, dir.reports = report_dir)$rnb.set
  save.rnb.set(rnb.set, rs_path, archive = FALSE)
  rm(rnb.set)
}

# ---- data for this mode ----
if (!parallel.isEnabled()) parallel.setup(if (mode %in% c("severe", "covid", "mono1", "mono2")) 20 else 10)
rnb.options(
  assembly = "hg38",
  region.types = c("archr_peaks"),
  region.aggregation = "sum",
  disk.dump.big.matrices = TRUE,
  enforce.memory.management = TRUE,
  differential.comparison.columns.all.pairwise = NULL,
  differential.site.test.method = "limma"
)
rs_old <- load.rnb.set(file.path(old_dir, "data_import_data/rnb.set_preprocessed"))
if (mode == "check") {
  rs <- rs_old
  grp <- as.character(pheno(rs)$C19_sev_vs_Ctrl)
  grp[grp == "C19_sev_mono2"] <- NA
  expected <- c(C19_ctrl = 12, C19_sev_mono1 = 4)
} else {
  rs <- load.rnb.set(rs_path)
  if (mode != "covid") {
    drop <- pheno(rs)$condition == (if (mode == "mild") "COVID_severe" else "COVID_mild")
    if (mode %in% c("mono1", "mono2")) {
      in_mono1 <- pheno(rs)$sample_id %in% mono1_corrected
      drop <- drop | (pheno(rs)$condition == "COVID_severe" & in_mono1 != (mode == "mono1"))
    }
    rs <- remove.samples(rs, which(drop))
  }
  # published missing-value filter, applied to the samples of this comparison only
  rs <- rnb.execute.na.removal(rs, 0.5)$dataset
  grp <- ifelse(pheno(rs)$condition == "CommercialControl_healthy", "C19_ctrl",
                switch(mode, severe = "C19_sev", mild = "C19_mild", covid = "C19_patients",
                       mono1 = "C19_sev_mono1", mono2 = "C19_sev_mono2"))
  expected <- switch(mode, severe = c(C19_ctrl = 12, C19_sev = 13), mild = c(C19_ctrl = 12, C19_mild = 12),
                     covid = c(C19_ctrl = 12, C19_patients = 25),
                     mono1 = c(C19_ctrl = 12, C19_sev_mono1 = 6), mono2 = c(C19_ctrl = 12, C19_sev_mono2 = 7))
}
print(table(grp, useNA = "ifany"))
stopifnot(identical(as.integer(table(grp)[names(expected)]), as.integer(expected)))
rs <- addPheno(rs, grp, "comparison_group")

# ---- differentials ----
dm_path <- file.path(analysis_dir, paste0(mode, "_rnbDiffMeth"))
if (dir.exists(dm_path)) {
  dm_new <- load.rnb.diffmeth(dm_path)
} else {
  dm_new <- rnb.execute.computeDiffMeth(rs, pheno.cols = "comparison_group", region.types = "archr_peaks", skip.sites = FALSE)
  tmp_path <- paste0(dm_path, "_tmp_", Sys.getpid())
  save.rnb.diffmeth(dm_new, tmp_path)
  file.rename(tmp_path, dm_path)
}

# ---- compare with the published run (old labels) ----
region_table <- function(dm, rs, cmp) {
  tab <- get.table(dm, cmp, "archr_peaks", return.data.frame = TRUE)
  ann <- annotation(rs, type = "archr_peaks")
  stopifnot(nrow(tab) == nrow(ann), c("mean.mean.diff", "mean.mean.quot.log2", "comb.p.adj.fdr") %in% names(tab))
  data.frame(region = paste(ann$Chromosome, ann$Start, ann$End, sep = "_"),
             diff = tab$mean.mean.diff, # control minus COVID
             log2_quot = tab$mean.mean.quot.log2, fdr = tab$comb.p.adj.fdr)
}

new_cmp <- get.comparisons(dm_new)
stopifnot(length(new_cmp) == 1)
new_tab <- region_table(dm_new, rs, new_cmp)
sig_tab <- new_tab[!is.na(new_tab$fdr) & new_tab$fdr < 0.05, ]
fwrite(new_tab, file.path(analysis_dir, paste0("all_peaks_", mode, ".csv")))
fwrite(sig_tab, file.path(analysis_dir, paste0("dmr_", mode, ".csv")))
cat("DMRs at FDR < 0.05,", mode, ":", nrow(sig_tab), "\n")

dm_old <- load.rnb.diffmeth(file.path(old_dir, "differential_methylation_data/differential_rnbDiffMeth"))
old_cmp <- grep("C19_sev_mono1", grep("mono2", get.comparisons(dm_old), invert = TRUE, value = TRUE), value = TRUE)
stopifnot(length(old_cmp) == 1)
old_tab <- region_table(dm_old, rs_old, old_cmp)

m <- merge(old_tab, new_tab, by = "region", suffixes = c("_old", "_new"))
old_sig <- !is.na(m$fdr_old) & m$fdr_old < 0.05
new_sig <- !is.na(m$fdr_new) & m$fdr_new < 0.05
res <- data.frame(run = mode, comparison = new_cmp, regions_shared = nrow(m),
                  sig_published = sum(!is.na(old_tab$fdr) & old_tab$fdr < 0.05),
                  sig_new = nrow(sig_tab),
                  sig_new_higher_in_covid = sum(sig_tab$diff < 0),
                  sig_both = sum(old_sig & new_sig),
                  sig_both_same_direction = sum(old_sig & new_sig & sign(m$diff_old) == sign(m$diff_new)),
                  pearson_r_diff = cor(m$diff_old, m$diff_new, use = "complete.obs"),
                  sign_agreement_published_sig = mean(sign(m$diff_old[old_sig]) == sign(m$diff_new[old_sig]), na.rm = TRUE))
fwrite(res, file.path(analysis_dir, paste0("summary_", mode, ".csv")))
print(res)
cat("FINISHED", mode, "\n")
