#!/usr/bin/env Rscript

#####################################################################
# 02_3_C19_relabelled_RnBeads.R 
# COVID-19 monocyte differential methylation with corrected sample labels
# allc_sample_annot_final.csv has shifted sample/condition labels for COVID cells;
# allc_full_sampleannot_290823.tsv has the correct ones. Nothing existing is overwritten.
#####################################################################
set.seed(42)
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
analysis_dir <- "/icbb/projects/igunduz/DARPA_analysis/rnbeads_C19_mono_relabelled_131226"
old_dir <- "/icbb/projects/igunduz/DARPA_analysis/rnbeads_C19_monosub_080425_V2/Monocyte/C19_sev_vs_Ctrl/reports"
for (d in c(pb_dir, analysis_dir)) if (!dir.exists(d)) dir.create(d, recursive = TRUE)

mono_1 <- c("CoV_S_S15_D1", "CoV_S_S11_D3", "CoV_S_S7_D1", "CoV_S_S11_D1")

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
global_peaklist <- readRDS("/icbb/projects/igunduz/DARPA_analysis/artemis_031023/rawData/regionsGR.rds") %>%
  as.data.frame() %>%
  dplyr::select(Chromosome = seqnames, Start = start, End = end)
rnb.set.annotation(type = "archr_peaks", regions = global_peaklist, assembly = "hg38")

cmp_cols <- c("C19_sev_vs_Ctrl", "C19_sevall_vs_Ctrl", "C19_mild_vs_Ctrl")
report_dir <- file.path(analysis_dir, "reports")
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
save.rnb.set(rnb.set, file.path(analysis_dir, "rnb.set_preprocessed"), archive = FALSE)

# ---- differentials only (no report) ----
dm_new <- rnb.execute.computeDiffMeth(rnb.set, pheno.cols = cmp_cols, region.types = "archr_peaks", skip.sites = TRUE)
save.rnb.diffmeth(dm_new, file.path(analysis_dir, "rnbDiffMeth"))

# ---- compare with the published run (old labels) ----
region_table <- function(dm, rs, cmp) {
  tab <- get.table(dm, cmp, "archr_peaks", return.data.frame = TRUE)
  ann <- annotation(rs, type = "archr_peaks")
  data.frame(region = paste(ann$Chromosome, ann$Start, ann$End, sep = "_"),
             diff = tab$mean.mean.diff, log2_quot = tab$mean.mean.quot.log2, fdr = tab$comb.p.adj.fdr)
}
dm_old <- load.rnb.diffmeth(file.path(old_dir, "differential_methylation_data/differential_rnbDiffMeth"))
rs_old <- load.rnb.set(file.path(old_dir, "data_import_data/rnb.set_preprocessed"))
old_cmp <- grep("C19_sev_mono1", grep("mono2", get.comparisons(dm_old), invert = TRUE, value = TRUE), value = TRUE)
old_tab <- region_table(dm_old, rs_old, old_cmp)

new_cmps <- get.comparisons(dm_new)
new_cmps <- new_cmps[!grepl("mono2", new_cmps)]
cmp_res <- do.call(rbind, lapply(new_cmps, function(cmp) {
  new_tab <- region_table(dm_new, rnb.set, cmp)
  fwrite(new_tab[!is.na(new_tab$fdr) & new_tab$fdr < 0.05, ],
         file.path(analysis_dir, paste0("dmr_", gsub("[^A-Za-z0-9]+", "_", cmp), ".csv")))
  m <- merge(old_tab, new_tab, by = "region", suffixes = c("_old", "_new"))
  old_sig <- !is.na(m$fdr_old) & m$fdr_old < 0.05
  new_sig <- !is.na(m$fdr_new) & m$fdr_new < 0.05
  data.frame(old_comparison = old_cmp, new_comparison = cmp,
             regions_shared = nrow(m),
             sig_old = sum(!is.na(old_tab$fdr) & old_tab$fdr < 0.05),
             sig_new = sum(!is.na(new_tab$fdr) & new_tab$fdr < 0.05),
             sig_both = sum(old_sig & new_sig),
             sig_both_same_direction = sum(old_sig & new_sig & sign(m$diff_old) == sign(m$diff_new)),
             pearson_r_diff = cor(m$diff_old, m$diff_new, use = "complete.obs"),
             sign_agreement_old_sig = mean(sign(m$diff_old[old_sig]) == sign(m$diff_new[old_sig]), na.rm = TRUE))
}))
fwrite(cmp_res, file.path(repo_dir, "figures/c19_mono_dmr_relabelled_vs_published.csv"))
