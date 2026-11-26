#!/usr/bin/env Rscript

#####################################################################
# 07_3_confounder_adjusted_DARs.R
# created on 2026-08-08 by Irem B. Gunduz
# Re-call DARs with per-sample technical covariates and compare to the unadjusted results
#####################################################################

suppressPackageStartupMessages({
  library(ArchR)
  library(ChrAccR)
  library(dplyr)
  library(readxl)
  library(ggplot2)
})
set.seed(12)

repo_dir <- "/scratch/icbb/igunduz/irem_github/exposure_atlas_manuscript"
source(file.path(repo_dir, "utils/chraccr_plots.R")) # cutL0.5fc2Padj05
# Scratch space for the adjusted ChrAccR/DESeq2 runs (large, stays off the repo)
out_dir <- "/icbb/projects/igunduz/finalize_echo_050824/confounder_adjusted/"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# figures and summary tables go into the repo figures/ directory
fig_dir <- file.path(repo_dir, "figures")
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)

## ---- Adjustment-set grid ----------------------------------------------------
# refit each comparison under several designs to test covariate choice
adj_sets <- list(
  TSS               = "mean_TSS",
  FRIP              = "mean_FRIP",
  nFrags            = "mean_log10_nFrags",
  nCells            = "n_cells",
  TSS_FRIP          = c("mean_TSS", "mean_FRIP"),
  QC_all            = c("mean_TSS", "mean_FRIP", "mean_log10_nFrags", "n_cells"),
  Sex               = "Sex_predicted",
  Donor             = "Donor_ID",
  TSS_FRIP_Sex      = c("mean_TSS", "mean_FRIP", "Sex_predicted"),
  TSS_FRIP_Donor    = c("mean_TSS", "mean_FRIP", "Donor_ID")
)

# applied to every comparison
default_set <- "TSS_FRIP"

# which comparisons get the full grid (matched on "<cell> | <grp1> vs <grp2>")
combo_scope <- c(
  "Mono_CD14 | C19_sev vs C19_ctrl",
  "Mono_CD14 | C19_mod vs C19_ctrl",
  "T_mem_CD8 | HIV_ctrl vs HIV_acu",
  "T_mem_CD8 | HIV_ctrl vs HIV_chr"
)

# minimum residual df to attempt a design
min_resid_df <- 2L

# the grouping column the comparisons are defined on
grp_col <- "sample_exposure_group"

# reuse an adjusted fit already on disk; FALSE forces refitting
resume <- TRUE

# normalise a sample id for joining ChrAccR ids to the ArchR QC table
norm_key <- function(x) {
  x <- basename(as.character(x))
  x <- sub("\\.tsv\\.gz.*$", "", x)   # drop .tsv.gz and anything after it
  x <- sub("_fragments$", "", x)      # drop a trailing _fragments
  x
}

## ---- 0. Donor and predicted sex from Table S1 -------------------------------
# from Table S1 (written by 01_v2_quality_control.R)
suppTables <- file.path(repo_dir, "sample_annots/All_Supplementary_Tables_updated.xlsx")
if (!file.exists(suppTables)) {
  suppTables <- file.path(repo_dir, "sample_annots/All_Supplementary_Tables.xlsx")
}
s1 <- readxl::read_excel(suppTables, sheet = "Table S1")
donor_sex <- data.frame(
  Sample        = as.character(s1$arrow_name),
  Donor_ID      = if ("Donor_ID" %in% names(s1)) as.character(s1$Donor_ID) else NA_character_,
  Sex_predicted = if ("Sex_predicted" %in% names(s1)) as.character(s1$Sex_predicted) else NA_character_,
  stringsAsFactors = FALSE
)
if (all(is.na(donor_sex$Donor_ID))) {
  message("NB Table S1 has no Donor_ID column -- run 01_v2_quality_control.R ",
    "first if you want the Donor adjustment sets.")
}

## ---- 1. Per-sample QC metrics from the ArchR project ------------------------
archr_dir <- "/icbb/projects/igunduz/archr_projects/icbb/projects/igunduz/archr_project_011023/"
source("/scratch/icbb/igunduz/irem_github/exposure_atlas_manuscript/utils/archr_utils.R")  # loadArchRProjectForce: missing GroupCoverages
project <- loadArchRProjectForce(archr_dir)

qc_by_sample <- getCellColData(project,
  select = c("Sample", "TSSEnrichment", "nFrags", "FRIP")
) %>%
  as.data.frame() %>%
  dplyr::group_by(Sample) %>%
  dplyr::summarise(
    n_cells = dplyr::n(),
    mean_TSS = mean(TSSEnrichment, na.rm = TRUE),
    mean_log10_nFrags = mean(log10(nFrags), na.rm = TRUE),
    mean_FRIP = mean(FRIP, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(sample_key = norm_key(Sample))

# build a lookup bridging ChrAccR sample ids to ArchR Sample via every descriptor column
archr_sample_meta <- as.data.frame(getCellColData(project))
archr_sample_meta <- archr_sample_meta[!duplicated(archr_sample_meta$Sample), , drop = FALSE]
message("ArchR per-sample descriptor columns: ",
        paste(colnames(archr_sample_meta), collapse = ", "))
id_lookup <- do.call(rbind, lapply(colnames(archr_sample_meta), function(cn) {
  data.frame(key = norm_key(archr_sample_meta[[cn]]),
             Sample = archr_sample_meta$Sample, column = cn, stringsAsFactors = FALSE)
}))
id_lookup <- id_lookup[!is.na(id_lookup$key) & id_lookup$key != "", ]
id_lookup <- id_lookup[!duplicated(id_lookup$key), ]
rm(project)
gc()

## ---- 1b. Can this design be fitted at all? ----------------------------------
# reject covariates that are constant, collinear with sample, or nested within groups, plus a residual df floor
feasible_adj <- function(sa, cols, comp) {
  grps <- strsplit(sub(" \\[.*", "", comp), " vs ", fixed = TRUE)[[1]]
  keep <- as.character(sa[[grp_col]]) %in% grps
  sub  <- sa[keep, , drop = FALSE]
  n    <- nrow(sub)
  grp  <- droplevels(factor(as.character(sub[[grp_col]])))
  reasons <- character(0)
  df_used <- 0L

  for (cc in cols) {
    v <- if (cc %in% colnames(sub)) sub[[cc]] else NULL
    if (is.null(v) || all(is.na(v))) {
      reasons <- c(reasons, paste0(cc, ": absent or all NA"))
      next
    }
    if (anyNA(v)) reasons <- c(reasons, paste0(cc, ": has NA values"))
    if (is.numeric(v)) {
      if (!is.finite(stats::sd(v, na.rm = TRUE)) || stats::sd(v, na.rm = TRUE) == 0) {
        reasons <- c(reasons, paste0(cc, ": constant"))
      }
      df_used <- df_used + 1L
    } else {
      f <- droplevels(factor(as.character(v)))
      if (nlevels(f) < 2) {
        reasons <- c(reasons, paste0(cc, ": single level"))
      } else if (nlevels(f) >= n) {
        reasons <- c(reasons, paste0(cc, ": one sample per level (collinear with sample)"))
      } else {
        tb <- table(f, grp)
        if (all(rowSums(tb > 0) == 1)) {
          reasons <- c(reasons, paste0(cc, ": nested within the compared groups"))
        }
      }
      df_used <- df_used + max(0L, nlevels(f) - 1L)
    }
  }

  df_resid <- n - 1L - (nlevels(grp) - 1L) - df_used
  if (df_resid < min_resid_df) {
    reasons <- c(reasons, sprintf("residual df %d < %d", df_resid, min_resid_df))
  }
  list(ok = length(reasons) == 0, n = n, df_resid = df_resid,
       reason = paste(unique(reasons), collapse = "; "))
}

## ---- 2. Helper: run one comparison, adjusted vs unadjusted ------------------
# anaDir_existing : ChrAccR run directory containing <cell>/data/dsATAC_processed
# comp            : "GRP1 vs GRP2 [sample_exposure_group]"
# extra_adj       : adjustment columns already used in the original run
run_adjusted <- function(anaDir_existing, cell, comp, extra_adj = character(0),
                         set_name = default_set) {
  set_cols <- adj_sets[[set_name]]
  tag <- gsub("[^A-Za-z0-9]+", "_", sub(" \\[.*", "", comp))
  # dir carries the design so runs do not overwrite each other
  ana_adj <- if (identical(set_name, "TSS_FRIP") &&
                 dir.exists(file.path(out_dir, paste0(cell, "__", tag, "__adjusted")))) {
    file.path(out_dir, paste0(cell, "__", tag, "__adjusted"))
  } else {
    file.path(out_dir, paste0(cell, "__", tag, "__adj-", set_name))
  }

  # reuse an existing fit; the DESeq2 step is the expensive part
  done <- list.files(ana_adj, pattern = "diffTab.*\\.tsv$",
    recursive = TRUE, full.names = TRUE)
  if (resume && length(done) > 0) {
    message("  [", set_name, "] adjusted table already on disk, reusing it")
    return(compare_adjusted(anaDir_existing, cell, comp, ana_adj, set_name))
  }

  ds <- ChrAccR::loadDsAcc(file.path(anaDir_existing, cell, "data", "dsATAC_filtered"))
  sa <- ChrAccR::getSampleAnnot(ds)

  # bridge ChrAccR ids to ArchR Sample via the lookup, trying every column
  try_map <- function(v) id_lookup$Sample[match(norm_key(v), id_lookup$key)]
  cand   <- c(list(.rownames = rownames(sa)), as.list(as.data.frame(sa)))
  mapped <- lapply(cand, try_map)
  scores <- vapply(mapped, function(m) sum(!is.na(m)), integer(1))
  best   <- names(cand)[which.max(scores)]
  message("  ChrAccR->ArchR mapping scores (matched / ", length(rownames(sa)), "): ",
          paste(sprintf("%s=%d", names(cand), scores), collapse = ", "))
  arch_samp <- mapped[[best]]
  idx <- match(arch_samp, qc_by_sample$Sample)

  if (any(is.na(idx))) {
    warning(cell, " / ", comp, ": ", sum(is.na(idx)),
      " sample(s) could not be matched to QC metrics")
    message("  unmatched ChrAccR ids: ", paste(head(rownames(sa)[is.na(idx)], 10), collapse = ", "))
    message("  sa columns: ", paste(colnames(sa), collapse = ", "))
  } else {
    message("  matched all ", length(idx), " samples to QC metrics via '", best, "'")
  }
  # DESeq2 rejects NA in the design, so stop if any samples are unmatched
  if (mean(is.na(idx)) > 0) {
    stop(sum(is.na(idx)), " of ", length(idx),
      " samples could not be mapped to QC metrics; fix the id_lookup / bridge ",
      "column (see mapping scores above) before adjusting.")
  }
  # attach everything any design might use
  for (cc in c("mean_TSS", "mean_FRIP", "mean_log10_nFrags", "n_cells")) {
    sa[[cc]] <- qc_by_sample[[cc]][idx]
  }
  ds_i <- match(arch_samp, donor_sex$Sample)
  sa[["Donor_ID"]]      <- donor_sex$Donor_ID[ds_i]
  sa[["Sex_predicted"]] <- donor_sex$Sex_predicted[ds_i]

  # refuse unfittable designs, recording why
  fs <- feasible_adj(sa, unique(c(extra_adj, set_cols)), comp)
  if (!fs$ok) {
    message("  [", set_name, "] not feasible: ", fs$reason)
    return(skip_row(cell, comp, set_name, set_cols, fs))
  }
  message("  [", set_name, "] n = ", fs$n, ", residual df = ", fs$df_resid)

  # write the augmented annotation back onto the object
  ds@sampleAnnot <- sa

  # DESeq2 needs integer counts, so round any non-integer count matrix
  ct_slots <- tryCatch(names(ds@counts), error = function(e) character(0))
  for (rt in ct_slots) {
    cm <- tryCatch(as.matrix(ds@counts[[rt]]), error = function(e) NULL)
    if (is.null(cm)) next
    if (any(abs(cm - round(cm)) > 1e-6, na.rm = TRUE)) {
      message("  region type '", rt, "': non-integer counts detected, rounding for DESeq2")
      ds@counts[[rt]] <- round(cm)
    }
  }

  # ---- adjusted run, into a fresh directory ----
  if (!dir.exists(ana_adj)) dir.create(ana_adj, recursive = TRUE)

  setConfigElement("differentialColumns", c("sample_exposure_group"))
  setConfigElement("differentialCompNames", comp)
  setConfigElement("differentialAdjColumns", unique(c(extra_adj, set_cols)))
  setConfigElement("differentialCutoffL2FC", 0.5)
  setConfigElement("filteringSexChroms", TRUE)
  run_atac_differential(ds, ana_adj)
  rm(ds)
  gc()

  compare_adjusted(anaDir_existing, cell, comp, ana_adj, set_name)
}

## ---- 2b. Compare an adjusted run against its unadjusted counterpart ---------
# Split out so a cached fit can be summarised without refitting.
compare_adjusted <- function(anaDir_existing, cell, comp, ana_adj, set_name) {
  # "diffTab_<i>_" only: "diffTab.*" also caught diffTabChromVar_*, which sort() puts first in a C locale
  read_diff <- function(dir) {
    f <- list.files(dir, pattern = "^diffTab_[0-9]+_archrPeaks.*\\.tsv$",
      recursive = TRUE, full.names = TRUE
    )
    if (length(f) == 0) {
      f <- list.files(dir, pattern = "^diffTab_[0-9]+_.*\\.tsv$", recursive = TRUE, full.names = TRUE)
    }
    stopifnot(length(f) >= 1)
    dm <- read.delim(f[1])
    isDiff <- cutL0.5fc2Padj05(dm[, c("log2FoldChange", "padj")])
    isDiff[is.na(isDiff)] <- FALSE
    data.frame(
      id = paste0(dm$chrom, ":", dm$chromStart + 1, "-", dm$chromEnd),
      log2FC = dm$log2FoldChange, padj = dm$padj, isDiff = isDiff,
      stringsAsFactors = FALSE
    )
  }

  adj <- read_diff(ana_adj)
  # pick the comparison by group labels in the filename, else by row index
  ddir <- file.path(anaDir_existing, cell, "reports", "differential_data")
  unadj_all <- sort(list.files(ddir,
    pattern = "^diffTab_[0-9]+_archrPeaks.*\\.tsv$", full.names = TRUE
  ))
  if (length(unadj_all) == 0) {
    unadj_all <- sort(list.files(ddir, pattern = "^diffTab_[0-9]+_.*\\.tsv$", full.names = TRUE))
  }
  stopifnot(length(unadj_all) >= 1)
  want <- sub(" \\[.*", "", comp)
  grps <- strsplit(want, " vs ", fixed = TRUE)[[1]]
  hit <- unadj_all[grepl(grps[1], basename(unadj_all), fixed = TRUE) &
    grepl(grps[2], basename(unadj_all), fixed = TRUE)]
  if (length(hit) >= 1) {
    unadj_file <- hit[1]
  } else {
    ct <- readRDS(file.path(ddir, "comparisonTable.rds"))
    i <- which(paste0(ct$grp1, " vs ", ct$grp2) == want)
    stopifnot(length(i) == 1, length(unadj_all) >= i)
    unadj_file <- unadj_all[i]
  }
  dm <- read.delim(unadj_file)
  isD <- cutL0.5fc2Padj05(dm[, c("log2FoldChange", "padj")])
  isD[is.na(isD)] <- FALSE
  unadj <- data.frame(
    id = paste0(dm$chrom, ":", dm$chromStart + 1, "-", dm$chromEnd),
    log2FC = dm$log2FoldChange, padj = dm$padj, isDiff = isD, stringsAsFactors = FALSE
  )

  m <- merge(unadj, adj, by = "id", suffixes = c("_unadj", "_adj"))
  a <- m$id[m$isDiff_unadj]
  b <- m$id[m$isDiff_adj]
  shared <- intersect(a, b)
  conc <- if (length(shared)) {
    mean(sign(m$log2FC_unadj[match(shared, m$id)]) ==
      sign(m$log2FC_adj[match(shared, m$id)])) * 100
  } else NA_real_

  data.frame(
    cell = cell, comparison = want,
    adj_set = set_name,
    adj_columns = paste(adj_sets[[set_name]], collapse = " + "),
    DARs_unadjusted = length(a), DARs_adjusted = length(b),
    shared = length(shared),
    recovered_pct = ifelse(length(a) > 0, round(100 * length(shared) / length(a), 1), NA),
    sign_concordance_pct = round(conc, 1),
    lfc_pearson_all = round(cor(m$log2FC_unadj, m$log2FC_adj, use = "complete.obs"), 3),
    n_regions_tested = nrow(m),
    n_samples = NA_integer_, residual_df = NA_integer_,
    status = "ok",
    stringsAsFactors = FALSE
  )
}

# blank row for comparisons that did not complete
blank_row <- function(cell, comp, set_name, status) {
  data.frame(
    cell = cell, comparison = sub(" \\[.*", "", comp),
    adj_set = set_name,
    adj_columns = paste(adj_sets[[set_name]], collapse = " + "),
    DARs_unadjusted = NA_integer_, DARs_adjusted = NA_integer_,
    shared = NA_integer_, recovered_pct = NA_real_,
    sign_concordance_pct = NA_real_, lfc_pearson_all = NA_real_,
    n_regions_tested = NA_integer_,
    n_samples = NA_integer_, residual_df = NA_integer_,
    status = status,
    stringsAsFactors = FALSE
  )
}

fail_row <- function(cell, comp, set_name, msg) {
  blank_row(cell, comp, set_name, paste0("failed: ", msg))
}

skip_row <- function(cell, comp, set_name, set_cols, fs) {
  r <- blank_row(cell, comp, set_name, paste0("not feasible: ", fs$reason))
  r$n_samples   <- fs$n
  r$residual_df <- fs$df_resid
  r
}

## ---- 3. Discover every cell type and comparison with saved differential data -
covid_dir <- "/icbb/projects/igunduz/DARPA_analysis/chracchr_run_011023/ChrAccRuns_covid_2023-10-02/"
other_dir <- "/icbb/projects/igunduz/DARPA_analysis/chracchr_run_011023/ChrAccRuns_2023-10-02/"

# sweep every cell type that has both a filtered DsATAC object and a saved run
skipped <- list()
note_skip <- function(anaDir, cell, reason) {
  message("  skipping ", cell, ": ", reason)
  skipped[[length(skipped) + 1L]] <<- data.frame(
    analysis_dir = anaDir, cell = cell, reason = reason, stringsAsFactors = FALSE
  )
}

discover_jobs <- function(anaDir, extra_adj = character(0)) {
  if (!dir.exists(anaDir)) {
    message("analysis directory not found, skipping: ", anaDir)
    return(list())
  }
  cells <- basename(list.dirs(anaDir, recursive = FALSE))
  message("Scanning ", anaDir, " (", length(cells), " directories)")
  out <- list()
  for (cell in cells) {
    ds_path <- file.path(anaDir, cell, "data", "dsATAC_filtered")
    ddir <- file.path(anaDir, cell, "reports", "differential_data")
    if (!dir.exists(ds_path)) {
      note_skip(anaDir, cell, "no dsATAC_filtered object")
      next
    }
    if (!dir.exists(ddir)) {
      note_skip(anaDir, cell, "no differential_data directory")
      next
    }
    tabs <- list.files(ddir, pattern = "diffTab.*\\.tsv$", full.names = TRUE)
    if (length(tabs) == 0) {
      note_skip(anaDir, cell, "no saved diffTab tables")
      next
    }
    ct_file <- file.path(ddir, "comparisonTable.rds")
    if (!file.exists(ct_file)) {
      note_skip(anaDir, cell, "no comparisonTable.rds")
      next
    }
    ct <- tryCatch(readRDS(ct_file), error = function(e) NULL)
    if (is.null(ct) || nrow(ct) == 0) {
      note_skip(anaDir, cell, "comparisonTable.rds empty or unreadable")
      next
    }
    for (i in seq_len(nrow(ct))) {
      out[[length(out) + 1L]] <- list(
        dir = anaDir, cell = cell,
        comp = paste0(ct$grp1[i], " vs ", ct$grp2[i], " [sample_exposure_group]"),
        adj = extra_adj
      )
    }
    message("  ", cell, ": ", nrow(ct), " comparison(s)")
  }
  out
}

# processing_date was the adjustment column in the original COVID-19 run
jobs <- c(
  discover_jobs(covid_dir, extra_adj = "processing_date"),
  discover_jobs(other_dir, extra_adj = character(0))
)
message("Total comparisons to process: ", length(jobs))

skip_df <- if (length(skipped)) do.call(rbind, skipped) else
  data.frame(analysis_dir = character(0), cell = character(0), reason = character(0))
write.csv(skip_df, file.path(fig_dir, "confounder_adjusted_skipped_cells.csv"),
  row.names = FALSE)
message("Skipped ", nrow(skip_df), " cell-type directory(ies); see ",
  "confounder_adjusted_skipped_cells.csv")

## ---- 3b. Expand each comparison over the adjustment sets --------------------
# Everything gets the default set; combo_scope comparisons also get the grid.
label_of <- function(j) paste0(j$cell, " | ", sub(" \\[.*", "", j$comp))
use_all_sets <- identical(combo_scope, "all")

runs <- list()
for (j in jobs) {
  sets <- if (use_all_sets || label_of(j) %in% combo_scope) {
    names(adj_sets)
  } else {
    default_set
  }
  for (sn in sets) {
    runs[[length(runs) + 1L]] <- c(j, list(set_name = sn))
  }
}
message("Comparisons discovered: ", length(jobs),
  "; model fits queued (comparison x adjustment set): ", length(runs))

## ---- 3c. Run the sweep ------------------------------------------------------
# rewritten after every fit so a crash still leaves a usable table
summary_csv <- file.path(fig_dir, "confounder_adjusted_DAR_fit_log.csv")
res_list <- list()

for (k in seq_along(runs)) {
  j <- runs[[k]]
  message("=== [", k, "/", length(runs), "] ", j$cell, " | ", j$comp,
    "  {", j$set_name, "}")
  r <- tryCatch(
    run_adjusted(j$dir, j$cell, j$comp, j$adj, set_name = j$set_name),
    error = function(e) {
      message("  FAILED: ", conditionMessage(e))
      fail_row(j$cell, j$comp, j$set_name, conditionMessage(e))
    }
  )
  res_list[[k]] <- r
  res <- do.call(rbind, res_list)
  write.csv(res, summary_csv, row.names = FALSE)
  gc()
}

res <- do.call(rbind, res_list)
n_ok   <- sum(res$status == "ok", na.rm = TRUE)
n_skip <- sum(grepl("^not feasible", res$status), na.rm = TRUE)
n_fail <- sum(grepl("^failed", res$status), na.rm = TRUE)
message(sprintf("%d fitted, %d refused as not feasible, %d failed (of %d)",
  n_ok, n_skip, n_fail, nrow(res)))

## ---- 3d. Does the choice of covariates change the answer? -------------------
# per comparison: how much counts move across designs and effect-size correlation
stability <- res %>%
  dplyr::filter(status == "ok") %>%
  dplyr::group_by(cell, comparison) %>%
  dplyr::summarise(
    n_designs        = dplyr::n(),
    DARs_unadjusted  = dplyr::first(DARs_unadjusted),
    DARs_adj_min     = min(DARs_adjusted),
    DARs_adj_max     = max(DARs_adjusted),
    recovered_min    = min(recovered_pct, na.rm = TRUE),
    recovered_max    = max(recovered_pct, na.rm = TRUE),
    lfc_r_min        = min(lfc_pearson_all, na.rm = TRUE),
    designs          = paste(adj_set, collapse = ", "),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    DAR_range_pct = ifelse(DARs_unadjusted > 0,
      round(100 * (DARs_adj_max - DARs_adj_min) / DARs_unadjusted, 1), NA_real_)
  )
write.csv(stability,
  file.path(fig_dir, "confounder_adjusted_DAR_design_stability.csv"),
  row.names = FALSE)
message("Per-comparison stability across designs written to ",
  "confounder_adjusted_DAR_design_stability.csv")
print(as.data.frame(stability))

## ---- 4. Figures ------------------------------------------------------------
# figures are drawn by 07_4 from the tables above
ok <- res[!is.na(res$status) & res$status == "ok", , drop = FALSE]
message("Fit log written to confounder_adjusted_DAR_fit_log.csv (status per ",
  "comparison x design, including designs refused as not feasible)")
message(nrow(ok), " comparison(s) available for plotting. Run ",
  "src/atac/07_4_confounder_adjusted_DAR_plots.R to write the figures into ",
  fig_dir, " (nothing is re-fitted there).")

message("Done. Adjusted runs in ", out_dir, "; figures and summary tables in ", fig_dir)

#####################################################################
