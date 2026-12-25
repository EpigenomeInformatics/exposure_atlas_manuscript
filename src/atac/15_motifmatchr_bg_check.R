#!/usr/bin/env Rscript

#####################################################################
# 15_motifmatchr_bg_check.R
# Impact of the motifmatchr background-correction sign error (fixed in 1.36.1) on our motif calls.
# Hits from the installed motifmatchr (as used by ArchR and ChrAccR, bg = "subject") are compared with
# hits from the same motifs re-expressed as log-odds against the peak background, which motifmatchr
# then uses unchanged.
#
# in:  hiv_tcell_project.rds, the full ArchR project, figures/tex_v2_leave_one_donor_out_cache.rds
# out: figures/motifmatchr_bg_check_matrices.csv   per motif: largest change in the scoring matrix
#      figures/motifmatchr_bg_check_hits.csv       per motif: hits before/after, % of hits changed
#      figures/motifmatchr_bg_check_hiv_enrichment.csv  Tex DAR motif enrichment before/after (Figure 2G)
#####################################################################
set.seed(12)
suppressPackageStartupMessages({
  library(ArchR)
  library(motifmatchr)
  library(TFBSTools)
  library(chromVARmotifs)
  library(ChrAccR)
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(Matrix)
  library(dplyr)
})

repo_dir  <- "/scratch/icbb/igunduz/irem_github/exposure_atlas_manuscript"
fig_dir   <- file.path(repo_dir, "figures")
outputDir <- "/icbb/projects/igunduz/archr_projects/icbb/projects/igunduz/archr_project_011023/"
genome    <- BSgenome.Hsapiens.UCSC.hg38

hiv_peaks <- getPeakSet(readRDS(file.path(outputDir, "hiv_tcell_project.rds")))
all_peaks <- getPeakSet(readRDS(file.path(outputDir, "Save-ArchR-Project.rds")))
data("human_pwms_v2")
jaspar <- prepareMotifmatchr("hg38", "jaspar2020")$motifs
if (inherits(jaspar, "PFMatrixList")) jaspar <- do.call(PWMatrixList, lapply(jaspar, toPWM))

peak_bg <- function(peaks) {
  b <- motifmatchr:::get_bg("subject", getSeq(genome, peaks), genome)
  setNames(b, c("A", "C", "G", "T"))
}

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

compare_set <- function(label, pwms, peaks) {
  bg_freqs <- peak_bg(peaks)
  fixed <- fix_pwms(pwms, bg_freqs)
  m_old <- motifmatchr:::convert_pwms(pwms, bg_freqs)
  m_new <- motifmatchr:::convert_pwms(fixed, bg_freqs)
  mats <- data.frame(set = label, motif = names(pwms), name = TFBSTools::name(pwms),
                     type = vapply(pwms, motifmatchr:::pwmType, character(1)),
                     max_abs_change = mapply(function(a, b) max(abs(a - b)), m_old, m_new))
  hits_old <- assay(matchMotifs(pwms, peaks, genome = genome, bg = bg_freqs, out = "matches"))
  hits_new <- assay(matchMotifs(fixed, peaks, genome = genome, bg = bg_freqs, out = "matches"))
  n_old <- colSums(hits_old); n_new <- colSums(hits_new); n_both <- colSums(hits_old & hits_new)
  hits <- data.frame(set = label, motif = names(pwms), name = TFBSTools::name(pwms),
                     hits_old = n_old, hits_new = n_new, hits_both = n_both,
                     pct_hits_changed = round(100 * (1 - n_both / pmax(n_old + n_new - n_both, 1)), 2),
                     bg_A = bg_freqs[["A"]], bg_C = bg_freqs[["C"]], bg_G = bg_freqs[["G"]], bg_T = bg_freqs[["T"]])
  list(mats = mats, hits = hits, old = hits_old, new = hits_new)
}

hiv <- compare_set("HIV T cells, cisbp (ArchR Motif)", human_pwms_v2, hiv_peaks)
cov <- compare_set("Full atlas, JASPAR2020 (ChrAccR / chromVAR)", jaspar, all_peaks)
write.csv(rbind(hiv$mats, cov$mats), file.path(fig_dir, "motifmatchr_bg_check_matrices.csv"), row.names = FALSE)
write.csv(rbind(hiv$hits, cov$hits), file.path(fig_dir, "motifmatchr_bg_check_hits.csv"), row.names = FALSE)

# Figure 2G: hypergeometric motif enrichment in Tex hyper-/hypo-accessible peaks, as in peakAnnoEnrichment
full <- readRDS(file.path(fig_dir, "tex_v2_leave_one_donor_out_cache.rds"))$full
peak_id <- paste0(seqnames(hiv_peaks), ":", start(hiv_peaks), "-", end(hiv_peaks))
full <- full[match(peak_id, full$peak), ]
enrich <- function(hits, sel) {
  n_sel <- sum(sel, na.rm = TRUE)
  in_sel <- colSums(hits[which(sel), , drop = FALSE]); total <- colSums(hits)
  p <- phyper(in_sel - 1, total, nrow(hits) - total, n_sel, lower.tail = FALSE)
  -log10(p.adjust(p, "BH"))
}
enr <- bind_rows(lapply(c(up = "Hyper-accessible in Tex", down = "Hypo-accessible in Tex"), function(dir) {
  sel <- if (dir == "Hyper-accessible in Tex") full$FDR <= 0.1 & full$Log2FC >= 0.5 else full$FDR <= 0.1 & full$Log2FC <= -0.5
  data.frame(direction = dir, motif = colnames(hiv$old), name = TFBSTools::name(human_pwms_v2),
             mlog10Padj_old = enrich(hiv$old, sel), mlog10Padj_new = enrich(hiv$new, sel)) %>%
    mutate(rank_old = rank(-mlog10Padj_old, ties.method = "min"), rank_new = rank(-mlog10Padj_new, ties.method = "min"))
}))
write.csv(enr, file.path(fig_dir, "motifmatchr_bg_check_hiv_enrichment.csv"), row.names = FALSE)
