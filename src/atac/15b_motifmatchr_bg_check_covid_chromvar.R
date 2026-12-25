#!/usr/bin/env Rscript

#####################################################################
# 15b_motifmatchr_bg_check_covid_chromvar.R
# COVID-19 CD14+ monocytes: chromVAR with JASPAR2020 hits from the installed motifmatchr versus hits
# corrected for the background sign error (see 15_motifmatchr_bg_check.R). Both runs use the same
# counts, GC bias and background peaks, so they differ only in the motif hits.
#
# in:  ChrAccR dsATAC_filtered (Mono_CD14), chromvar_jaspar2020_101224_corrected_zscores.rds (samples, published scores)
# out: figures/motifmatchr_bg_check_covid_chromvar.csv  per motif: old vs new z-scores, severe vs control tests
#      figures/motifmatchr_bg_check_covid_chromvar_z.rds  z-score matrices of both runs
#####################################################################
set.seed(12)
suppressPackageStartupMessages({
  library(ChrAccR)
  library(chromVAR)
  library(motifmatchr)
  library(TFBSTools)
  library(SummarizedExperiment)
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(BiocParallel)
  library(HDF5Array)
})
register(MulticoreParam(30))

repo_dir <- "/scratch/icbb/igunduz/irem_github/exposure_atlas_manuscript"
fig_dir  <- file.path(repo_dir, "figures")
ds_dir   <- "/icbb/projects/igunduz/DARPA_analysis/chracchr_run_011023/ChrAccRuns_covid_2023-10-02/Mono_CD14/data/dsATAC_filtered/"
genome   <- BSgenome.Hsapiens.UCSC.hg38

published <- readRDS(file.path(ds_dir, "chromvar_jaspar2020_101224_corrected_zscores.rds"))
ds <- ChrAccR::loadDsAcc(ds_dir)
samples <- intersect(colnames(published), getSamples(ds))
cnt <- as.matrix(ds@counts[["archr_peaks"]])
colnames(cnt) <- getSamples(ds)
cnt <- cnt[, samples]
gr <- ds@coord[["archr_peaks"]]
keep <- rowSums(cnt) > 0
se <- SummarizedExperiment(assays = list(counts = cnt[keep, ]), rowRanges = gr[keep])
se <- addGCBias(se, genome = genome)
bgp <- getBackgroundPeaks(se)

jaspar <- prepareMotifmatchr("hg38", "jaspar2020")$motifs
if (inherits(jaspar, "PFMatrixList")) jaspar <- do.call(PWMatrixList, lapply(jaspar, toPWM))
bg_freqs <- setNames(motifmatchr:::get_bg("subject", getSeq(genome, rowRanges(se)), genome), c("A", "C", "G", "T"))

# same motif as log-odds against bg_freqs, with bg(pwm) = bg_freqs so motifmatchr applies no correction
fix_pwms <- function(pwms, bg_freqs) {
  out <- lapply(pwms, function(x) {
    m <- as.matrix(x)
    b <- bg(x)[rownames(m)]
    p <- switch(motifmatchr:::pwmType(x), frequency = m, log2 = 2^m * b, log = exp(m) * b)
    x@profileMatrix <- log(p / bg_freqs[rownames(m)])
    x@bg <- bg_freqs[rownames(m)]
    x
  })
  out <- do.call(PWMatrixList, out)
  names(out) <- names(pwms)
  out
}

z_run <- function(pwms) {
  hits <- matchMotifs(pwms, se, genome = genome, bg = bg_freqs)
  deviationScores(computeDeviations(se, hits, background_peaks = bgp))
}
z_old <- z_run(jaspar)
z_new <- z_run(fix_pwms(jaspar, bg_freqs))
saveRDS(list(old = z_old, new = z_new), file.path(fig_dir, "motifmatchr_bg_check_covid_chromvar_z.rds"))

# severe minus control, two-sided Wilcoxon, BH (as for Supplementary Table 26); EV08 excluded as in Figure 5D
use <- samples[samples != "C19_ctrl_EV08"]
sev <- !grepl("ctrl", use)
test <- function(z) {
  z <- z[, use]
  p <- apply(z, 1, function(v) wilcox.test(v[sev], v[!sev])$p.value)
  data.frame(diff = rowMeans(z[, sev]) - rowMeans(z[, !sev]), p = p, padj = p.adjust(p, "BH"))
}
t_old <- test(z_old); t_new <- test(z_new)
motifs <- rownames(z_old)
pub <- published[match(motifs, rownames(published)), samples]
out <- data.frame(
  motif = motifs, name = sub(".*_", "", motifs),
  r_old_new = sapply(motifs, function(m) cor(z_old[m, samples], z_new[m, samples])),
  r_old_published = sapply(seq_along(motifs), function(i) cor(z_old[i, samples], pub[i, ])),
  diff_old = t_old$diff, p_old = t_old$p, padj_old = t_old$padj,
  diff_new = t_new$diff, p_new = t_new$p, padj_new = t_new$padj)
write.csv(out, file.path(fig_dir, "motifmatchr_bg_check_covid_chromvar.csv"), row.names = FALSE)
