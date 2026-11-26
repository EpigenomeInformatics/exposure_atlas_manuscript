#!/usr/bin/env Rscript

#####################################################################
# 07_1_run_ChrAccR.R
# created on 2023-08-24 by Irem Gunduz
# Run vanilla ChrAccR analysis
#####################################################################

suppressPackageStartupMessages({
  library(ArchR)
  library(ChrAccR)
  library(dplyr)
})
set.seed(12) # set seed
source("/scratch/icbb/igunduz/irem_github/exposure_atlas_manuscript/utils/archr_utils.R")
source("/scratch/icbb/igunduz/irem_github/exposure_atlas_manuscript/utils/helpers.R")
outputDir <- "/icbb/projects/igunduz/archr_projects/icbb/projects/igunduz/archr_project_011023/"
project <- loadArchRProjectForce(outputDir, force = TRUE)

# read the sample annotation
sampleannot <- read.delim("/icbb/projects/igunduz/sampleannot.tsv") %>%
  dplyr::filter(!sample_exposure_group %in% c("C19_mild", "C19_mod", "C19_sev", "C19_ctrl"))
sampleannot$fragmentFiles <- gsub(x = sampleannot$fragmentFiles, pattern = ".bed", replacement = ".tsv.gz")
# hiv1/10/11/12 stage fix (utils/helpers.R); sample IDs rebuilt so they carry the right stage
sampleannot <- fix_hiv_labels(sampleannot, sample_col = "fragmentFiles", id_col = "sampleIdCol")
message(nrow(sampleannot), " samples (HIV, Influenza, OP)")
print(table(sampleannot$sample_exposure_group))

# set directory for the output
outputDir <- "/icbb/projects/igunduz/DARPA_analysis/BedFiles_final/"
# new dated folder; the existing ChrAccRuns_2023-10-02 run is left untouched
rundir <- paste0("/icbb/projects/igunduz/DARPA_analysis/chracchr_run_011023/ChrAccRuns_", Sys.Date(), "/")
if (!dir.exists(rundir)) dir.create(rundir)
message("rundir: ", rundir)

# set the cell types and the comparisons
cells <- c("Mono_CD14", "NK_CD16", "T_mem_CD8", "T_mem_CD4", "T_naive", "T_mix", "T_naive", "Mono_CD16", "T_mait")
diffCompNames <- c(
  "HIV_ctrl vs HIV_chr [sample_exposure_group]",
  "HIV_ctrl vs HIV_acu [sample_exposure_group]",
  "Influenza_d3 vs Influenza_ctrl [sample_exposure_group]",
  "Influenza_d30 vs Influenza_ctrl [sample_exposure_group]",
  "Influenza_d6 vs Influenza_ctrl [sample_exposure_group]",
  "OP_high vs OP_low [sample_exposure_group]",
  "OP_high vs OP_med [sample_exposure_group]",
  "OP_med vs OP_low [sample_exposure_group]"
)
lapply(cells, function(cell) {
  # reassign the fragment file paths
  sampleannot$fragmentFiles2 <- paste0(
    paste0(outputDir, cell, "/"),
    gsub(x = sampleannot$fragmentFiles, pattern = ".tsv.gz", replacement = ".tsv.gz.bed")
  )
  # check the bed files
  beds <- Sys.glob(file.path(paste0(outputDir, cell), "*.bed"))
  beds <- beds[beds %in% sampleannot$fragmentFiles2]
  sampleannot <- sampleannot %>%
    dplyr::filter(fragmentFiles2 %in% beds) %>%
    dplyr::mutate(beds = beds)
  sampleannot$beds <- beds


  # Filter the original table
  filtered_table <- table(sampleannot$sample_exposure_group)
  filtered_table <- filtered_table[filtered_table >= 3]
  filtered_names <- names(filtered_table)

  # filter the sample annotation
  sampleannot <- sampleannot[sampleannot$sample_exposure_group %in% filtered_names, ]

  # Find the matching elements in diffCompNames
  diffCompNames <- diffCompNames[sapply(strsplit(diffCompNames, " vs "), function(x) {
    before <- gsub(" \\[.*\\]", "", x[1]) # Remove text within square brackets
    after <- gsub(" \\[.*\\]", "", x[2]) # Remove text within square brackets
    before_in_filtered <- before %in% filtered_names
    after_in_filtered <- after %in% filtered_names
    before_in_filtered && after_in_filtered
  })]

  peaks <- getPeakSet(project)
  regionSetList <- list(
    archr_peaks = sort(peaks)
  )
  # set configuration elements
  setConfigElement("annotationColumns", c("sampleIdCol", "sample_exposure_type", "sample_exposure_group"))
  setConfigElement("differentialColumns", c("sample_exposure_group"))
  setConfigElement("filteringSexChroms", TRUE)
  setConfigElement("differentialCutoffL2FC", 0.5)
  setConfigElement("differentialCompNames", diffCompNames)
  setConfigElement("lolaDbPaths", "/icbb/projects/igunduz/annotation/lolaDB/hg38/")

  message("Running vanilla analysis for ", paste0(cell))
  # if the rundir exist continue with existing analysis
  if (!file.exists(paste0(rundir, cell))) {
    # run ChrAccR on the aggregated fragment files
    ChrAccR::run_atac(
      anaDir = paste0(rundir, cell), genome = "hg38",
      input = "beds", sampleAnnot = sampleannot,
      sampleIdCol = "sampleIdCol", regionSets = regionSetList
    )
  } else {
    # run ChrAccR on the aggregated fragment files
    ChrAccR::run_atac(
      anaDir = paste0(rundir, cell), genome = "hg38",
      sampleAnnot = sampleannot,
      sampleIdCol = "sampleIdCol", regionSets = regionSetList
    )
  }
})


#####################################################################
