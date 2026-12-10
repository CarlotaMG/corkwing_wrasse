# ------------------------------------------------------------------
# Size of the temperature response in hybrids relative to Western fish
#
# Used by pairwise_contrast.Rmd (section "Size of the hybrid temperature
# response") and by hybrid_magnitude_leave_one_out.R, so that both use
# exactly the same calculations.
#
# Input: a fitted DESeq2 dataset with design ~ length + origin * temperature,
# reference levels Western (W) and 12 °C, and a colData column `condition`
# with the groups W12 ... S18.
#
# For each temperature step (15 vs 12, 18 vs 15, 18 vs 12 °C):
#   * Unshrunken (MLE) log2 fold changes and standard errors of the
#     temperature response in Western fish (W) and hybrids (H), the
#     interaction contrast (H response - W response) and the average
#     response ((W + H) / 2).
#   * Genes with zero reads in any of the four groups compared are excluded.
#   * Response size: mean squared fold change minus mean squared standard
#     error estimates the mean squared true response of each origin; the
#     ratio of square roots (H / W) is the noise-corrected size of the hybrid
#     response relative to the Western one. The signal share
#     1 - mean(se^2) / mean(lfc^2) shows how much of the spread is real
#     response; the ratio is not reliable where a share is only a few percent.
#   * Gene subsets: mean normalized count >= min_mean (main result), all
#     genes, responsive genes (main subset with a significant average H + W
#     response; treats both origins equally, biases the ratio toward 1) and
#     the main subset without count outliers (maximum Cook's distance above
#     DESeq2's default cutoff; sensitivity).
#   * The ratio is NA where either corrected signal is zero or negative.
#   * Genes whose response differs between H and W (interaction contrast,
#     adjusted p < alpha): share smaller in hybrids (|H| < |W|), and
#     direction (same / opposite) reported separately, because a near-zero
#     hybrid response has a random sign.
#   * Optional exploratory comparison with Southern fish (15 vs 12 °C only;
#     two Southern fish at 15 °C, and 18 °C comparisons depend on L1158).
#
# Requires DESeq2. Returns data frames only (no plotting).
# ------------------------------------------------------------------

hybrid_magnitude <- function(dds, min_mean = 10, alpha = 0.05,
                             n_boot = 1000, do_boot = TRUE, do_south = TRUE,
                             seed = 1) {

  cn <- DESeq2::resultsNames(dds)
  cvec <- function(...) {
    w <- c(...)
    stopifnot(all(names(w) %in% cn))
    v <- setNames(rep(0, length(cn)), cn)
    v[names(w)] <- w
    v
  }

  W15 <- cvec(temperature_15_vs_12 = 1)
  W18 <- cvec(temperature_18_vs_12 = 1)
  H15 <- cvec(temperature_15_vs_12 = 1, originH.temperature15 = 1)
  H18 <- cvec(temperature_18_vs_12 = 1, originH.temperature18 = 1)
  steps <- list(
    "15_vs_12" = list(a = "15", b = "12", W = W15,       H = H15),
    "18_vs_15" = list(a = "18", b = "15", W = W18 - W15, H = H18 - H15),
    "18_vs_12" = list(a = "18", b = "12", W = W18,       H = H18)
  )

  cts <- DESeq2::counts(dds)
  grp <- as.character(SummarizedExperiment::colData(dds)$condition)
  all_zero <- function(g) {
    stopifnot(any(grp == g))
    rowSums(cts[, grp == g, drop = FALSE]) == 0
  }

  size_stats <- function(lfc_num, se_num, lfc_den, se_den) {
    ms_n <- mean(lfc_num^2); nz_n <- mean(se_num^2)
    ms_d <- mean(lfc_den^2); nz_d <- mean(se_den^2)
    # Ratio undefined (NA) where either corrected signal is zero or negative
    ratio <- if (ms_n - nz_n > 0 && ms_d - nz_d > 0) sqrt(ms_n - nz_n) / sqrt(ms_d - nz_d) else NA_real_
    c(share_num = 1 - nz_n / ms_n,
      share_den = 1 - nz_d / ms_d,
      ratio     = ratio)
  }

  boot_ci <- function(d, num, den) {
    if (!do_boot) return(c(NA_real_, NA_real_))
    r <- replicate(n_boot, {
      i <- sample.int(nrow(d), replace = TRUE)
      size_stats(d[[paste0("lfc_", num)]][i], d[[paste0("se_", num)]][i],
                 d[[paste0("lfc_", den)]][i], d[[paste0("se_", den)]][i])[["ratio"]]
    })
    unname(quantile(r, c(0.025, 0.975), na.rm = TRUE))
  }

  cooks <- SummarizedExperiment::assays(dds)[["cooks"]]
  n_par <- length(cn)
  outlier_gene <- if (is.null(cooks)) rep(FALSE, nrow(dds)) else
    apply(cooks, 1, max, na.rm = TRUE) > qf(0.99, n_par, ncol(dds) - n_par)

  set.seed(seed)
  size_rows <- list(); int_rows <- list(); gene_rows <- list()

  for (st in names(steps)) {
    s  <- steps[[st]]
    rW <- DESeq2::results(dds, contrast = s$W)
    rH <- DESeq2::results(dds, contrast = s$H)
    rI <- DESeq2::results(dds, contrast = s$H - s$W)
    rA <- DESeq2::results(dds, contrast = (s$W + s$H) / 2)

    zero <- Reduce(`|`, lapply(c(paste0("W", s$a), paste0("W", s$b),
                                 paste0("H", s$a), paste0("H", s$b)), all_zero))
    ok <- !zero & !is.na(rW$log2FoldChange) & !is.na(rH$log2FoldChange) &
      is.finite(rW$lfcSE) & is.finite(rH$lfcSE)

    d <- data.frame(
      contrast = st,
      gene_id  = rownames(rW),
      baseMean = rW$baseMean,
      lfc_W = rW$log2FoldChange, se_W = rW$lfcSE,
      lfc_H = rH$log2FoldChange, se_H = rH$lfcSE,
      lfc_int  = rI$log2FoldChange,
      padj_int = ifelse(ok, rI$padj, NA),
      padj_avg = ifelse(ok, rA$padj, NA),
      excluded_zero_group = zero,
      stringsAsFactors = FALSE
    )
    gene_rows[[st]] <- d

    main <- ok & d$baseMean >= min_mean
    # Count outliers: with a continuous covariate (length) DESeq2 does not apply
    # its Cook's distance filter, so genes are flagged here directly, with the
    # cutoff DESeq2 uses by default (99% quantile of F(p, m - p)); the
    # sensitivity subset excludes them
    no_outlier <- !outlier_gene
    subsets <- setNames(
      list(main, ok, main & !is.na(d$padj_avg) & d$padj_avg < alpha, main & no_outlier),
      c(paste0("mean count >= ", min_mean, " (main)"), "all genes",
        "responsive genes", paste0("mean count >= ", min_mean, ", without count outliers"))
    )
    for (nm in names(subsets)) {
      dd <- d[subsets[[nm]], ]
      ss <- size_stats(dd$lfc_H, dd$se_H, dd$lfc_W, dd$se_W)
      ci <- boot_ci(dd, "H", "W")
      size_rows[[paste(st, nm)]] <- data.frame(
        contrast = st, genes = nm, n_genes = nrow(dd),
        rms_W_observed = sqrt(mean(dd$lfc_W^2)),
        rms_H_observed = sqrt(mean(dd$lfc_H^2)),
        signal_share_W = ss[["share_den"]],
        signal_share_H = ss[["share_num"]],
        ratio_H_W      = ss[["ratio"]],
        ratio_ci_low   = ci[1], ratio_ci_high = ci[2],
        median_abs_ratio_H_W = median(abs(dd$lfc_H)) / median(abs(dd$lfc_W)),
        stringsAsFactors = FALSE
      )
    }

    sig <- d[ok & !is.na(d$padj_int) & d$padj_int < alpha, ]
    smaller <- abs(sig$lfc_H) < abs(sig$lfc_W)
    same    <- sign(sig$lfc_H) == sign(sig$lfc_W)
    int_rows[[st]] <- data.frame(
      contrast = st,
      tested   = sum(ok & !is.na(d$padj_int)),
      excluded_zero_group = sum(zero),
      significant = nrow(sig),
      smaller_in_hybrid = sum(smaller),
      pct_smaller_in_hybrid = round(100 * mean(smaller), 1),
      smaller_same_direction     = sum(smaller & same),
      smaller_opposite_direction = sum(smaller & !same),
      larger_same_direction      = sum(!smaller & same),
      larger_opposite_direction  = sum(!smaller & !same),
      stringsAsFactors = FALSE
    )
  }

  out <- list(
    size        = do.call(rbind, size_rows),
    interaction = do.call(rbind, int_rows),
    genes       = do.call(rbind, gene_rows)
  )
  rownames(out$size) <- NULL; rownames(out$interaction) <- NULL; rownames(out$genes) <- NULL

  if (do_south) {
    S15 <- cvec(temperature_15_vs_12 = 1, originS.temperature15 = 1)
    rS  <- DESeq2::results(dds, contrast = S15)
    d15 <- gene_rows[["15_vs_12"]]
    stopifnot(identical(d15$gene_id, rownames(rS)))
    zeroS <- Reduce(`|`, lapply(c("W12", "W15", "H12", "H15", "S12", "S15"), all_zero))
    okS <- !zeroS & d15$baseMean >= min_mean &
      !is.na(d15$lfc_W) & !is.na(d15$lfc_H) & !is.na(rS$log2FoldChange) &
      is.finite(d15$se_W) & is.finite(d15$se_H) & is.finite(rS$lfcSE)
    ds <- data.frame(lfc_W = d15$lfc_W, se_W = d15$se_W,
                     lfc_H = d15$lfc_H, se_H = d15$se_H,
                     lfc_S = rS$log2FoldChange, se_S = rS$lfcSE)[okS, ]
    south_rows <- list()
    for (pr in list(c("H", "S"), c("H", "W"), c("S", "W"))) {
      ss <- size_stats(ds[[paste0("lfc_", pr[1])]], ds[[paste0("se_", pr[1])]],
                       ds[[paste0("lfc_", pr[2])]], ds[[paste0("se_", pr[2])]])
      ci <- boot_ci(ds, pr[1], pr[2])
      south_rows[[paste(pr, collapse = "/")]] <- data.frame(
        contrast = "15_vs_12", ratio = paste(pr, collapse = " / "),
        n_genes = nrow(ds),
        signal_share_num = ss[["share_num"]], signal_share_den = ss[["share_den"]],
        estimate = ss[["ratio"]], ci_low = ci[1], ci_high = ci[2],
        mean_se_num = mean(ds[[paste0("se_", pr[1])]]),
        mean_se_den = mean(ds[[paste0("se_", pr[2])]]),
        stringsAsFactors = FALSE
      )
    }
    out$south <- do.call(rbind, south_rows)
    rownames(out$south) <- NULL
  }

  out
}

# ------------------------------------------------------------------
# Hybrid response relative to the average of the two parental responses
#
# For each temperature step, the noise-corrected response size (as in
# hybrid_magnitude()) of hybrids (H), Western (W) and Southern (S) fish and
# of the parental average ((W + S) / 2), using genes with a mean normalized
# count >= min_mean and reads in all six groups compared. Ratios are NA where
# a corrected signal is zero or negative. No standard error is given, because
# Southern fish are represented by two individuals at 15 and 18 °C (one at
# 18 °C when L1158 is excluded), and with one dispersion estimate per gene the
# Southern noise is probably underestimated, which pushes the hybrid /
# parental-average ratio down.
# ------------------------------------------------------------------

parental_average_ratio <- function(dds, min_mean = 10, label = "all fish") {
  cn <- DESeq2::resultsNames(dds)
  cvec <- function(...) {
    w <- c(...)
    stopifnot(all(names(w) %in% cn))
    v <- setNames(rep(0, length(cn)), cn)
    v[names(w)] <- w
    v
  }
  t15 <- cvec(temperature_15_vs_12 = 1); t18 <- cvec(temperature_18_vs_12 = 1)
  H15 <- t15 + cvec(originH.temperature15 = 1); H18 <- t18 + cvec(originH.temperature18 = 1)
  S15 <- t15 + cvec(originS.temperature15 = 1); S18 <- t18 + cvec(originS.temperature18 = 1)
  steps <- list(
    "15_vs_12" = list(a = "15", b = "12", W = t15,       H = H15,       S = S15),
    "18_vs_15" = list(a = "18", b = "15", W = t18 - t15, H = H18 - H15, S = S18 - S15),
    "18_vs_12" = list(a = "18", b = "12", W = t18,       H = H18,       S = S18)
  )
  cts <- DESeq2::counts(dds)
  grp <- as.character(SummarizedExperiment::colData(dds)$condition)
  all_zero <- function(g) rowSums(cts[, grp == g, drop = FALSE]) == 0
  msig <- function(r, i) mean(r$log2FoldChange[i]^2) - mean(r$lfcSE[i]^2)
  ratio <- function(n, d) if (!is.na(n) && !is.na(d) && n > 0 && d > 0) sqrt(n / d) else NA_real_

  do.call(rbind, lapply(names(steps), function(st) {
    s  <- steps[[st]]
    rs <- lapply(list(W = s$W, H = s$H, S = s$S, M = (s$W + s$S) / 2),
                 function(v) DESeq2::results(dds, contrast = v))
    groups <- as.vector(outer(c("W", "H", "S"), c(s$a, s$b), paste0))
    zero <- Reduce(`|`, lapply(groups, all_zero))
    ok <- !zero & rs$W$baseMean >= min_mean &
      Reduce(`&`, lapply(rs, function(r) !is.na(r$log2FoldChange) & is.finite(r$lfcSE)))
    sig <- sapply(rs, msig, i = ok)
    data.frame(
      contrast = st, fish = label, n_genes = sum(ok),
      hybrid_west          = ratio(sig[["H"]], sig[["W"]]),
      south_west           = ratio(sig[["S"]], sig[["W"]]),
      parental_avg_west    = ratio(sig[["M"]], sig[["W"]]),
      hybrid_parental_avg  = ratio(sig[["H"]], sig[["M"]]),
      stringsAsFactors = FALSE
    )
  }))
}
