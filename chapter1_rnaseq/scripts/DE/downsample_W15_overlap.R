# ------------------------------------------------------------------
# Robustness check: is the larger overlap between hybrid and Western
# temperature responses (15 vs 12 °C) an artefact of the smaller
# Southern sample at 15 °C (n = 2)?
#
# Western fish at 15 °C are reduced to two individuals (all possible
# pairs), so that Western and Southern have the same design
# (n = 5 at 12 °C, n = 2 at 15 °C). The interaction model, filtering
# and significance criteria are identical to pairwise_contrast.Rmd
# (gene level, ~ length + origin * temperature, padj < 0.05), using the
# shared filters in scripts/DE/DE_filters.R (genes with >= min_count reads
# in >= min_samples samples; calls removed when one group has zero reads
# and the other group has reads in fewer than min_detect individuals).
# Adjusted p-values from results() equal those reported by lfcShrink().
#
# Run as an RStudio background job (working directory = project root).
# Results are saved after each run, so progress is kept.
# ------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(DESeq2)
  library(readxl)
  library(here)
})

setwd(here::here())
source("scripts/DE/DE_filters.R")

# Filter settings (identical to pairwise_contrast.Rmd)
min_count   <- 10
min_samples <- 2
min_detect  <- 3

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
W_pairs <- combn(W15_samples, 2, simplify = FALSE)

sig <- function(res) rownames(res)[which(!is.na(res$padj) & res$padj < 0.05)]

run_subset <- function(W_set) {

  message("Running Western 15 °C set: ", paste(W_set, collapse = "+"))

  drop_samples <- setdiff(W15_samples, W_set)
  keep_samples <- setdiff(sample_info$sample, drop_samples)

  counts_sub <- abundance_matrix[, keep_samples]
  info_sub   <- sample_info[match(keep_samples, sample_info$sample), ]

  dds <- DESeqDataSetFromMatrix(
    countData = counts_sub,
    colData   = info_sub,
    design    = ~ length + origin * temperature
  )
  dds <- filter_expressed(dds, min_count = min_count, min_samples = min_samples)
  dds <- DESeq(dds, quiet = TRUE)

  sig_zg <- function(res, a, b) sig(drop_zero_group_calls(res, dds, a, b, min_detect = min_detect))
  W15 <- sig_zg(results(dds, name = "temperature_15_vs_12"), "W15", "W12")
  S15 <- sig_zg(results(dds, contrast = list(c("temperature_15_vs_12", "originS.temperature15"))), "S15", "S12")
  H15 <- sig_zg(results(dds, contrast = list(c("temperature_15_vs_12", "originH.temperature15"))), "H15", "H12")

  all3 <- Reduce(intersect, list(W15, S15, H15))

  data.frame(
    W15_individuals = paste(W_set, collapse = "+"),
    n_W15           = length(W_set),
    DE_W            = length(W15),
    DE_S            = length(S15),
    DE_H            = length(H15),
    All_three       = length(all3),
    W_and_H_only    = length(setdiff(intersect(W15, H15), S15)),
    S_and_H_only    = length(setdiff(intersect(S15, H15), W15)),
    W_and_S_only    = length(setdiff(intersect(W15, S15), H15)),
    H_shared_with_W = length(intersect(W15, H15)),
    H_shared_with_S = length(intersect(S15, H15))
  )
}

dir.create("results/DE/temperature_contrast_interaction_model/robustness",
           recursive = TRUE, showWarnings = FALSE)
out_file <- "results/DE/temperature_contrast_interaction_model/robustness/downsample_W15_overlap_summary.csv"

done <- if (file.exists(out_file)) read.csv(out_file)$W15_individuals else character(0)

for (W_set in W_pairs) {
  id <- paste(W_set, collapse = "+")
  if (id %in% done) next
  row <- run_subset(W_set)
  write.table(row, out_file, sep = ",", row.names = FALSE,
              col.names = !file.exists(out_file), append = file.exists(out_file))
  print(row)
}

message("Finished. Summary written to ", out_file)
print(read.csv(out_file))
