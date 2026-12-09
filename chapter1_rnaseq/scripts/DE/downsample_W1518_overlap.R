# ------------------------------------------------------------------
# Robustness check: does the larger Western response between 15 and
# 18 °C (4,157 DE genes, n = 5 + 5) compared with Southern fish
# (668 DE genes, n = 2 + 2) reflect the difference in sample size?
#
# The Western 15 °C AND 18 °C groups are both reduced to two
# individuals, so that Western and Southern fish have the same design
# (n = 5 at 12 °C, n = 2 at 15 °C, n = 2 at 18 °C). There are
# 10 x 10 = 100 possible combinations; they are run in a fixed random
# order (set.seed below), so any number of completed runs is a random
# sample of all combinations. N_RUNS sets how many are run; the script
# resumes where it stopped, so it can be restarted or extended.
#
# A reference run with all individuals is done first to check that
# the numbers match pairwise_contrast.Rmd (W 18 vs 15 = 4,157;
# S 18 vs 15 = 668; H 18 vs 15 = 346).
#
# The interaction model, filtering and significance criteria are
# identical to pairwise_contrast.Rmd (gene level,
# ~ length + origin * temperature, padj < 0.05). Adjusted p-values
# from results() equal those reported by lfcShrink().
#
# Run as an RStudio background job (working directory = project root).
# Results are saved after each run, so progress is kept.
# ------------------------------------------------------------------

N_RUNS <- 20   # number of downsampled combinations to run (max 100)

suppressPackageStartupMessages({
  library(tidyverse)
  library(DESeq2)
  library(readxl)
  library(here)
})

setwd(here::here())

# Gene abundance matrix (same as pairwise_contrast.Rmd)
abundance_matrix <- read.table(
  "data/DE/abundance_matrix.txt",
  header = TRUE, row.names = 1, check.names = FALSE
)
colnames(abundance_matrix) <- sub(".*Melops", "", colnames(abundance_matrix))

# Sample metadata (same as pairwise_contrast.Rmd)
sample_info <- read_excel("data/sample_conditions_rnaseq.xlsx") %>%
  mutate(
    sample = sub("L", "", RNA_Later_ID),
    origin = factor(Origin, levels = c("W", "H", "S")),
    temperature = factor(`Temperature (celsius)`, levels = c(12, 15, 18)),
    condition = factor(RNAseqgroup, levels = c("W12", "W15", "W18",
                                               "H12", "H15", "H18",
                                               "S12", "S15", "S18")),
    length = scale(`Total length (mm)`)
  ) %>%
  select(sample, origin, temperature, condition, length) %>%
  arrange(match(sample, colnames(abundance_matrix)))

stopifnot(identical(sample_info$sample, colnames(abundance_matrix)))
abundance_matrix <- round(pmax(as.matrix(abundance_matrix), 0))

print(table(sample_info$condition))

W15_samples <- sample_info$sample[sample_info$condition == "W15"]
W18_samples <- sample_info$sample[sample_info$condition == "W18"]

# All 100 combinations of two W15 and two W18 individuals, in a fixed random order
combos <- expand.grid(
  W15 = sapply(combn(W15_samples, 2, simplify = FALSE), paste, collapse = "+"),
  W18 = sapply(combn(W18_samples, 2, simplify = FALSE), paste, collapse = "+"),
  stringsAsFactors = FALSE
)
set.seed(20261208)
combos <- combos[sample(nrow(combos)), ]

sig <- function(res) rownames(res)[which(!is.na(res$padj) & res$padj < 0.05)]

run_subset <- function(W15_set, W18_set, label) {

  message("Running: ", label, " (", format(Sys.time()), ")")
  t0 <- Sys.time()

  drop_samples <- c(setdiff(W15_samples, W15_set), setdiff(W18_samples, W18_set))
  keep_samples <- setdiff(sample_info$sample, drop_samples)

  counts_sub <- abundance_matrix[, keep_samples]
  info_sub   <- sample_info[match(keep_samples, sample_info$sample), ]

  dds <- DESeqDataSetFromMatrix(
    countData = counts_sub,
    colData   = info_sub,
    design    = ~ length + origin * temperature
  )
  dds <- dds[rowSums(counts(dds)) >= 10, ]
  dds <- DESeq(dds, quiet = TRUE)

  # Western (reference origin)
  W15v12  <- sig(results(dds, name = "temperature_15_vs_12"))
  W18v12  <- sig(results(dds, name = "temperature_18_vs_12"))
  W18v15  <- sig(results(dds, contrast = c("temperature", "18", "15")))
  # Southern
  S18v12  <- sig(results(dds, contrast = list(c("temperature_18_vs_12", "originS.temperature18"))))
  S18v15  <- sig(results(dds, contrast = list(c("temperature_18_vs_12", "originS.temperature18"),
                                              c("temperature_15_vs_12", "originS.temperature15"))))
  # Hybrid
  H18v15  <- sig(results(dds, contrast = list(c("temperature_18_vs_12", "originH.temperature18"),
                                              c("temperature_15_vs_12", "originH.temperature15"))))

  data.frame(
    run               = label,
    W15_individuals   = paste(W15_set, collapse = "+"),
    W18_individuals   = paste(W18_set, collapse = "+"),
    n_W15             = length(W15_set),
    n_W18             = length(W18_set),
    W_15v12           = length(W15v12),
    W_18v12           = length(W18v12),
    W_18v15           = length(W18v15),
    S_18v12           = length(S18v12),
    S_18v15           = length(S18v15),
    H_18v15           = length(H18v15),
    W_S_18v15_shared  = length(intersect(W18v15, S18v15)),
    H_shared_with_W_18v15 = length(intersect(W18v15, H18v15)),
    H_shared_with_S_18v15 = length(intersect(S18v15, H18v15)),
    minutes           = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  )
}

dir.create("results/DE/temperature_contrast_interaction_model/robustness",
           recursive = TRUE, showWarnings = FALSE)
out_file <- "results/DE/temperature_contrast_interaction_model/robustness/downsample_W1518_overlap_summary.csv"

done <- if (file.exists(out_file)) read.csv(out_file)$run else character(0)

save_row <- function(row) {
  write.table(row, out_file, sep = ",", row.names = FALSE,
              col.names = !file.exists(out_file), append = file.exists(out_file))
  print(row)
}

# Reference run with all individuals (check against pairwise_contrast.Rmd)
if (!"reference" %in% done) {
  save_row(run_subset(W15_samples, W18_samples, "reference"))
}

# Downsampled runs
for (i in seq_len(min(N_RUNS, nrow(combos)))) {
  label <- paste0("run", sprintf("%03d", i))
  if (label %in% done) next
  save_row(run_subset(strsplit(combos$W15[i], "\\+")[[1]],
                      strsplit(combos$W18[i], "\\+")[[1]],
                      label))
}

message("Finished. Summary written to ", out_file)
print(read.csv(out_file))
