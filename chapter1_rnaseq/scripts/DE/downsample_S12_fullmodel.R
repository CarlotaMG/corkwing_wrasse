# ------------------------------------------------------------------
# Robustness check (full-model version): effect of Southern sample size
# on Tier 3 inheritance classification at 12 °C.
# Three of the five S12 fish are removed from the FULL dataset (36 samples),
# Light version for a laptop: single core, no reference run, saves after each run.
# so the model matches the main analysis, where S15 and S18 have n = 2.
#
# Standalone script for running as an RStudio background job.
# Recreates only the objects needed (no full DESeq2 run on all samples).
# ------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(DESeq2)
  library(readxl)
  library(here)
})

# Work from the project root (same as knitr root.dir in the Rmd)
setwd(here::here())

# Load isoform-level abundance files
counts_file <- "results/assembly/trinity/abundance_estimation/compiled_abundance/abundance_matrix_isoforms.isoform.counts.matrix"
tpm_file    <- "results/assembly/trinity/abundance_estimation/compiled_abundance/abundance_matrix_isoforms.isoform.TPM.not_cross_norm"

counts_raw <- read.delim(counts_file, header = TRUE, sep = "\t", check.names = FALSE)
tpm_raw    <- read.delim(tpm_file,    header = TRUE, sep = "\t", check.names = FALSE)

colnames(counts_raw)[1] <- "isoform"
colnames(tpm_raw)[1]    <- "isoform"

counts_raw <- counts_raw[, !colnames(counts_raw) %in% "abundance_estimation"]
tpm_raw    <- tpm_raw[, !colnames(tpm_raw) %in% "abundance_estimation"]

rownames(counts_raw) <- counts_raw$isoform
rownames(tpm_raw)    <- tpm_raw$isoform
counts_raw <- counts_raw[, -1]
tpm_raw    <- tpm_raw[, -1]

abundance_matrix <- as.data.frame(lapply(counts_raw, as.numeric))
tpm_matrix       <- as.data.frame(lapply(tpm_raw,    as.numeric))
rownames(abundance_matrix) <- rownames(counts_raw)
rownames(tpm_matrix)       <- rownames(tpm_raw)

keep_complete <- complete.cases(abundance_matrix) & complete.cases(tpm_matrix)
abundance_matrix <- abundance_matrix[keep_complete, ]
tpm_matrix       <- tpm_matrix[keep_complete, ]

colnames(abundance_matrix) <- sub(".*Melops", "", colnames(abundance_matrix))
colnames(tpm_matrix)       <- sub(".*Melops", "", colnames(tpm_matrix))

# Load sample metadata (ordered to match the abundance matrix)
sample_info <- readxl::read_excel("data/sample_conditions_rnaseq.xlsx") %>%
  mutate(
    sample = sub("L", "", RNA_Later_ID),
    origin = factor(Origin, levels = c("W","H","S")),
    temperature = factor(`Temperature (celsius)`, levels = c(12,15,18)),
    condition = factor(RNAseqgroup,
                       levels = c("H12","S12","W12",
                                  "H15","S15","W15",
                                  "H18","S18","W18")),
    length = scale(`Total length (mm)`)
  ) %>%
  select(sample, origin, temperature, condition, length) %>%
  arrange(match(sample, colnames(abundance_matrix)))

stopifnot(identical(sample_info$sample, colnames(abundance_matrix)))

# Same filtering as the main Tier 3 analysis
abund_tmp <- as.matrix(abundance_matrix)
tpm_tmp   <- as.matrix(tpm_matrix)
keep <- rowSums(abund_tmp) >= 10 & rowSums(tpm_tmp >= 1) >= 2

abund_num <- round(abund_tmp[keep, ])
storage.mode(abund_num) <- "integer"

# Sample-to-condition mapping
sample_map <- split(sample_info$sample, sample_info$condition)

# Sample IDs at 12 °C
S12_samples <- sample_map[["S12"]]
H12_samples <- sample_map[["H12"]]
W12_samples <- sample_map[["W12"]]

# All possible pairs of Southern individuals
S_pairs <- combn(S12_samples, 2, simplify = FALSE)

# Classify inheritance at 12 °C using a given set of Southern individuals
classify_subset <- function(S_set) {

  message("Running Southern set: ", paste(S_set, collapse = "+"))

  # Remove the S12 fish not in S_set; keep all other samples (full model)
  drop_samples <- setdiff(S12_samples, S_set)
  keep_samples <- setdiff(sample_info$sample, drop_samples)
  counts_sub <- abund_num[, keep_samples]
  counts_sub <- counts_sub[rowSums(counts_sub) >= 10, ]

  info_sub <- sample_info[match(keep_samples, sample_info$sample), ]

  # Fit DESeq2 model on the subset
  dds_sub <- DESeqDataSetFromMatrix(
    countData = counts_sub,
    colData   = info_sub,
    design    = ~ length + condition
  )
  dds_sub <- DESeq(dds_sub, quiet = TRUE)

  # Adjusted p-values for the three contrasts
  padj_HS <- results(dds_sub, contrast = c("condition", "H12", "S12"))$padj
  padj_HW <- results(dds_sub, contrast = c("condition", "H12", "W12"))$padj
  padj_SW <- results(dds_sub, contrast = c("condition", "S12", "W12"))$padj

  # Group means from normalised counts
  nc <- counts(dds_sub, normalized = TRUE)
  meanH <- rowMeans(nc[, H12_samples])
  meanS <- rowMeans(nc[, S_set])
  meanW <- rowMeans(nc[, W12_samples])

  # DE flags and hybrid position
  DE_HS <- padj_HS < 0.05
  DE_HW <- padj_HW < 0.05
  DE_SW <- padj_SW < 0.05
  H_between <- (meanH > pmin(meanS, meanW)) & (meanH < pmax(meanS, meanW))

  # Count inheritance categories (same definitions as main classification)
  data.frame(
    S_individuals = paste(S_set, collapse = "+"),
    n_South       = length(S_set),
    DE_SW         = sum(DE_SW, na.rm = TRUE),
    Additive      = sum(DE_SW & !DE_HS & !DE_HW & H_between, na.rm = TRUE),
    West_like     = sum(DE_SW & !DE_HW & DE_HS, na.rm = TRUE),
    South_like    = sum(DE_SW & !DE_HS & DE_HW, na.rm = TRUE),
    Misexpressed  = sum(DE_HS & DE_HW, na.rm = TRUE)
  )
}

# Output file (results are saved after each run, so progress is kept)
dir.create("results/DE/tier3_DE/robustness", recursive = TRUE, showWarnings = FALSE)
out_file <- "results/DE/tier3_DE/robustness/downsample_S12_fullmodel_summary.csv"

# Runs: the ten pairs of Southern individuals
# (the reference with all five Southern individuals is the main Tier 3 analysis:
#  466 West-like, 410 South-like and 245 additive isoforms at 12 °C)
all_sets <- S_pairs

# Skip runs that were already completed in a previous attempt
done <- if (file.exists(out_file)) read.csv(out_file)$S_individuals else character(0)

for (S_set in all_sets) {
  set_name <- paste(S_set, collapse = "+")
  if (set_name %in% done) {
    message("Already done, skipping: ", set_name)
    next
  }
  res <- classify_subset(S_set)
  write.table(
    res, out_file,
    sep = ",", row.names = FALSE,
    col.names = !file.exists(out_file),
    append = file.exists(out_file)
  )
}

# Combine and summarise all runs
downsample_summary <- read.csv(out_file) %>%
  mutate(West_like_share = round(100 * West_like / (West_like + South_like), 1))

print(downsample_summary)

downsample_range <- downsample_summary %>%
  summarise(
    mean_share = round(mean(West_like_share), 1),
    min_share  = round(min(West_like_share), 1),
    max_share  = round(max(West_like_share), 1)
  )

print(downsample_range)
