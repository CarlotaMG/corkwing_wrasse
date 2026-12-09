# ------------------------------------------------------------------
# Expression filters shared by the gene-level DESeq2 analyses
# (pairwise_contrast.Rmd and the downsampling robustness scripts), so
# that the main analysis and every downsampled run use the same rules.
#
# 1. filter_expressed(): before fitting, keep genes with at least
#    `min_count` reads in at least `min_samples` samples. The default
#    min_samples = 2 is the size of the smallest group (Southern fish at
#    15 and 18 °C), so genes expressed only in one small group are kept.
#
# 2. drop_zero_group_calls(): after testing, a gene with zero reads in
#    every sample of one of the two compared groups is not counted as
#    differentially expressed unless the other group has reads in at
#    least min(min_detect, group size) of its samples (and in at least
#    two samples). This removes calls driven by reads in one or two
#    individuals, for which DESeq2 can return very small p-values when
#    the other group is all zeros, while keeping consistent on/off
#    differences. Such calls get padj = NA and zero_group_call = TRUE.
#
# expressed_rows() applies rule 1 to a count matrix (used by reports that
# filter the matrix before building a DESeq2 dataset).
#
# Usage: source("scripts/DE/DE_filters.R") from the chapter1_rnaseq folder.
# Requires DESeq2.
# ------------------------------------------------------------------

# Logical vector: rows of a count matrix that pass the expression filter
expressed_rows <- function(counts, min_count = 10, min_samples = 2) {
  rowSums(counts >= min_count) >= min_samples
}

filter_expressed <- function(dds, min_count = 10, min_samples = 2) {
  dds[expressed_rows(DESeq2::counts(dds), min_count, min_samples), ]
}

drop_zero_group_calls <- function(res, dds, group_a, group_b,
                                  min_detect = 3, group_col = "condition") {
  cts <- DESeq2::counts(dds)[rownames(res), , drop = FALSE]
  grp <- as.character(SummarizedExperiment::colData(dds)[[group_col]])
  a <- cts[, grp == group_a, drop = FALSE]
  b <- cts[, grp == group_b, drop = FALSE]
  stopifnot(ncol(a) > 0, ncol(b) > 0)
  need_a <- max(2, min(min_detect, ncol(a)))
  need_b <- max(2, min(min_detect, ncol(b)))
  det_a <- rowSums(a > 0)
  det_b <- rowSums(b > 0)
  flag <- (det_a == 0 & det_b < need_b) | (det_b == 0 & det_a < need_a)
  res$zero_group_call <- flag
  res$padj[flag] <- NA
  res
}
