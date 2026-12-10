# ------------------------------------------------------------------
# Leave-one-fish-out check for the size of the hybrid temperature response
#
# The bootstrap interval over genes in pairwise_contrast.Rmd ("Size of the
# hybrid temperature response") is too narrow, because the real uncertainty
# comes from having five fish per group. This script refits the interaction
# model 30 times, each time leaving out one Western or hybrid fish, and
# recomputes the hybrid / Western response size and the share of
# interaction genes with a smaller response in hybrids. The range across
# runs shows whether a single individual drives the result.
#
# Run 0 is the reference run with all fish (should reproduce the report).
# Model, gene set and filters are those of pairwise_contrast.Rmd
# (~ length + origin * temperature; genes with >= 10 reads in >= 2 samples
# in the full dataset, so every run uses the same genes; length scaled
# across all 39 fish). Calculations: scripts/DE/hybrid_magnitude_functions.R.
#
# The gene subsets (mean count >= 10, responsive genes) are re-derived in
# each run, so n_genes varies slightly between runs.
#
# Each run refits DESeq2 on all genes (several minutes), so the full check
# takes roughly 1.5-3 hours. Finished runs are skipped when the script is
# restarted, so it can be stopped and resumed.
#
# Usage (from the chapter1_rnaseq folder):
#   Rscript scripts/DE/hybrid_magnitude_leave_one_out.R <abundance_matrix> <sample_metadata.xlsx> <output_dir> [run_id]
# Without arguments (e.g. as an RStudio background job) the defaults are
# data/DE/abundance_matrix.txt, data/sample_conditions_rnaseq.xlsx and
# results/DE/hybrid_response_magnitude. The run number is the optional fourth
# argument or, if omitted, SLURM_ARRAY_TASK_ID (one array task per run);
# without either, all runs are done. After an array job, run the script once
# more without a run number to write the combined summary (finished runs are
# skipped). Per-run tables go to <output_dir>/leave_one_out/, the combined
# tables to <output_dir>.
# ------------------------------------------------------------------

suppressPackageStartupMessages({
  library(DESeq2)
  library(readxl)
})

source("scripts/DE/DE_filters.R")
source("scripts/DE/hybrid_magnitude_functions.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) %in% c(1, 2) || length(args) > 4) {
  stop("Usage: Rscript scripts/DE/hybrid_magnitude_leave_one_out.R ",
       "<abundance_matrix> <sample_metadata.xlsx> <output_dir> [run_id]")
}
counts_file <- if (length(args) >= 3) args[1] else "data/DE/abundance_matrix.txt"
meta_file   <- if (length(args) >= 3) args[2] else "data/sample_conditions_rnaseq.xlsx"
base_dir    <- if (length(args) >= 3) args[3] else "results/DE/hybrid_response_magnitude"
out_dir     <- file.path(base_dir, "leave_one_out")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Data, as in pairwise_contrast.Rmd ----
abundance_matrix <- read.table(counts_file, header = TRUE,
                               row.names = 1, check.names = FALSE)
colnames(abundance_matrix) <- sub(".*Melops", "", colnames(abundance_matrix))

meta <- read_excel(meta_file)
sample_info <- data.frame(
  sample      = sub("L", "", meta$RNA_Later_ID),
  origin      = factor(meta$Origin, levels = c("W", "H", "S")),
  temperature = factor(meta$`Temperature (celsius)`, levels = c(12, 15, 18)),
  condition   = factor(meta$RNAseqgroup,
                       levels = c("W12", "W15", "W18", "H12", "H15", "H18",
                                  "S12", "S15", "S18")),
  length      = as.numeric(scale(meta$`Total length (mm)`)),
  stringsAsFactors = FALSE
)
sample_info <- sample_info[match(colnames(abundance_matrix), sample_info$sample), ]
stopifnot(identical(sample_info$sample, colnames(abundance_matrix)))
rownames(sample_info) <- sample_info$sample

abundance_matrix <- round(pmax(as.matrix(abundance_matrix), 0))

# Gene set of the main analysis (filter applied once, to all 39 fish)
keep_genes <- expressed_rows(abundance_matrix, min_count = 10, min_samples = 2)
abundance_matrix <- abundance_matrix[keep_genes, ]

# ---- Runs: 0 = all fish; 1-30 = leave out one Western or hybrid fish ----
drop_ids <- sample_info$sample[sample_info$origin %in% c("W", "H")]
runs <- c("none", drop_ids)

# Run number: optional argument, otherwise SLURM_ARRAY_TASK_ID (cluster array
# job), otherwise all runs. The combined summary is written only when all runs
# are requested (run the script once more without a number after an array job).
slurm_id <- Sys.getenv("SLURM_ARRAY_TASK_ID", "")
run_ids  <- if (length(args) == 4) as.integer(args[4]) else
  if (nzchar(slurm_id)) as.integer(slurm_id) else seq_along(runs) - 1
combine  <- length(run_ids) > 1

for (r in run_ids) {
  dropped  <- runs[r + 1]
  out_file <- file.path(out_dir, sprintf("run_%02d.csv", r))
  if (file.exists(out_file)) {
    message("Run ", r, " already done, skipping")
    next
  }
  t0 <- Sys.time()
  keep <- sample_info$sample != dropped

  dds <- DESeqDataSetFromMatrix(
    countData = abundance_matrix[, keep],
    colData   = sample_info[keep, ],
    design    = ~ length + origin * temperature
  )
  dds <- DESeq(dds, quiet = TRUE)

  res <- hybrid_magnitude(dds, min_mean = 10, alpha = 0.05,
                          do_boot = FALSE, do_south = FALSE)

  size <- res$size[, c("contrast", "genes", "n_genes",
                       "signal_share_W", "signal_share_H", "ratio_H_W")]
  int  <- res$interaction[, c("contrast", "significant", "pct_smaller_in_hybrid")]
  out  <- merge(size, int, by = "contrast")
  out$run     <- r
  out$dropped <- if (dropped == "none") "none" else
    paste0("L", dropped, " (", as.character(sample_info[dropped, "condition"]), ")")
  out$minutes <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)

  write.csv(out, out_file, row.names = FALSE)
  message("Run ", r, " (dropped: ", out$dropped[1], ") done in ", out$minutes[1], " min")
}

# ---- Combine finished runs ----
if (!combine) quit(save = "no")
files <- list.files(out_dir, pattern = "^run_\\d+\\.csv$", full.names = TRUE)
all_runs <- do.call(rbind, lapply(files, read.csv))
write.csv(all_runs, file.path(base_dir, "leave_one_out_all_runs.csv"), row.names = FALSE)

loo <- all_runs[all_runs$run > 0, ]
if (nrow(loo) > 0) {
  # Approximate stratified jackknife standard error of the ratio (strata =
  # the six Western and hybrid groups). The leave-one-out range only shows
  # whether a single fish drives the result; the jackknife SE is the
  # uncertainty estimate (rough with five fish per group).
  jk_se <- function(x) {
    grp <- sub(".*\\((.*)\\)$", "\\1", x$dropped)   # W12, H15, ...
    sqrt(sum(tapply(x$ratio_H_W, grp, function(t)
      (length(t) - 1) / length(t) * sum((t - mean(t))^2))))
  }
  keys <- unique(loo[, c("contrast", "genes")])
  summ <- do.call(rbind, lapply(seq_len(nrow(keys)), function(k) {
    x   <- loo[loo$contrast == keys$contrast[k] & loo$genes == keys$genes[k], ]
    ref <- all_runs[all_runs$run == 0 & all_runs$contrast == keys$contrast[k] &
                      all_runs$genes == keys$genes[k], ]
    data.frame(
      contrast = keys$contrast[k], genes = keys$genes[k],
      runs = nrow(x),
      ratio_all_fish = if (nrow(ref)) ref$ratio_H_W else NA,
      ratio_jackknife_se = jk_se(x),
      ratio_min = suppressWarnings(min(x$ratio_H_W, na.rm = TRUE)),
      ratio_max = suppressWarnings(max(x$ratio_H_W, na.rm = TRUE)),
      dropped_at_min = x$dropped[which.min(x$ratio_H_W)][1],
      dropped_at_max = x$dropped[which.max(x$ratio_H_W)][1],
      signal_share_H_min = min(x$signal_share_H, na.rm = TRUE),
      significant_min = min(x$significant),
      pct_smaller_all_fish = if (nrow(ref)) ref$pct_smaller_in_hybrid else NA,
      pct_smaller_min = suppressWarnings(min(x$pct_smaller_in_hybrid, na.rm = TRUE)),
      pct_smaller_max = suppressWarnings(max(x$pct_smaller_in_hybrid, na.rm = TRUE))
    )
  }))
  write.csv(summ, file.path(base_dir, "leave_one_out_summary.csv"), row.names = FALSE)
  print(summ)
}
