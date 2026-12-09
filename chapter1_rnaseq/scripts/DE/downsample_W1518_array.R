# ------------------------------------------------------------------
# Robustness check: Western 15 °C AND 18 °C groups both reduced to two
# individuals, so that Western and Southern fish have the same design
# (n = 5 at 12 °C, n = 2 at 15 °C, n = 2 at 18 °C).
#
# Task 0     = reference run with all individuals
#              (should reproduce the numbers of pairwise_contrast.Rmd)
# Task 1-100 = the 100 combinations of Western 15 °C and 18 °C pairs,
#              in a fixed random order (seed 20261208).
#
# Each task refits the full DESeq2 model, so the tasks are intended to be
# run in parallel, e.g. as a SLURM array job (the task number is then read
# from SLURM_ARRAY_TASK_ID), but a single task can also be run anywhere by
# giving its number as the optional fourth argument.
#
# Model, filtering and significance criteria are identical to
# pairwise_contrast.Rmd (gene level, ~ length + origin * temperature,
# padj < 0.05), using the shared filters in scripts/DE/DE_filters.R:
# genes kept with >= min_count reads in >= min_samples samples, and
# calls removed when one group has zero reads and the other group has
# reads in fewer than min_detect individuals. Requires DESeq2 and readxl only.
#
# Usage (from the chapter1_rnaseq folder):
#   Rscript scripts/DE/downsample_W1518_array.R <abundance_matrix> <sample_metadata.xlsx> <output_dir> [task_id]
#           [--min-count=10] [--min-samples=2] [--min-detect=3]
# Each task writes one CSV; combine them with combine_downsample_W1518.R
# ------------------------------------------------------------------

suppressPackageStartupMessages({
  library(DESeq2)
  library(readxl)
})

# Check arguments (named filter options may be given anywhere)
args <- commandArgs(trailingOnly = TRUE)
get_opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit) == 0) return(default)
  as.integer(sub(paste0("^--", name, "="), "", hit[1]))
}
min_count   <- get_opt("min-count", 10)
min_samples <- get_opt("min-samples", 2)
min_detect  <- get_opt("min-detect", 3)
args <- args[!grepl("^--", args)]
if (!length(args) %in% c(3, 4)) {
  cat("Usage: Rscript scripts/DE/downsample_W1518_array.R <abundance_matrix> <sample_metadata.xlsx> <output_dir> [task_id] [--min-count=10] [--min-samples=2] [--min-detect=3]\n")
  quit(save = "no", status = 1)
}
source("scripts/DE/DE_filters.R")
counts_file <- args[1]
meta_file   <- args[2]
out_dir     <- args[3]

# Task number: optional fourth argument, otherwise SLURM_ARRAY_TASK_ID, otherwise 0
task <- if (length(args) == 4) as.integer(args[4]) else as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", "0"))
stopifnot(!is.na(task), task >= 0, task <= 100)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_file <- file.path(out_dir, sprintf("task_%03d.csv", task))
if (file.exists(out_file)) {
  message("Already done: ", out_file)
  quit(save = "no")
}

# Gene abundance matrix (same as pairwise_contrast.Rmd)
abundance_matrix <- read.table(counts_file,
                               header = TRUE, row.names = 1, check.names = FALSE)
colnames(abundance_matrix) <- sub(".*Melops", "", colnames(abundance_matrix))

# Sample metadata (same definitions as pairwise_contrast.Rmd)
meta <- as.data.frame(read_excel(meta_file))
sample_info <- data.frame(
  sample      = sub("L", "", meta$RNA_Later_ID),
  origin      = factor(meta$Origin, levels = c("W", "H", "S")),
  temperature = factor(meta[["Temperature (celsius)"]], levels = c(12, 15, 18)),
  condition   = factor(meta$RNAseqgroup, levels = c("W12", "W15", "W18",
                                                    "H12", "H15", "H18",
                                                    "S12", "S15", "S18")),
  length      = as.numeric(scale(meta[["Total length (mm)"]])),
  stringsAsFactors = FALSE
)
sample_info <- sample_info[match(colnames(abundance_matrix), sample_info$sample), ]
stopifnot(identical(sample_info$sample, colnames(abundance_matrix)))
abundance_matrix <- round(pmax(as.matrix(abundance_matrix), 0))

W15_samples <- sample_info$sample[sample_info$condition == "W15"]
W18_samples <- sample_info$sample[sample_info$condition == "W18"]

# Same 100 combinations, same seeded order as downsample_W1518_overlap.R
combos <- expand.grid(
  W15 = sapply(combn(W15_samples, 2, simplify = FALSE), paste, collapse = "+"),
  W18 = sapply(combn(W18_samples, 2, simplify = FALSE), paste, collapse = "+"),
  stringsAsFactors = FALSE
)
set.seed(20261208)
combos <- combos[sample(nrow(combos)), ]

if (task == 0) {
  W15_set <- W15_samples; W18_set <- W18_samples; label <- "reference"
} else {
  W15_set <- strsplit(combos$W15[task], "\\+")[[1]]
  W18_set <- strsplit(combos$W18[task], "\\+")[[1]]
  label <- sprintf("run%03d", task)
}

sig <- function(res) rownames(res)[which(!is.na(res$padj) & res$padj < 0.05)]

message("Task ", task, " (", label, "): W15 = ", paste(W15_set, collapse = "+"),
        ", W18 = ", paste(W18_set, collapse = "+"), "  ", format(Sys.time()))
t0 <- Sys.time()

drop_samples <- c(setdiff(W15_samples, W15_set), setdiff(W18_samples, W18_set))
keep_samples <- setdiff(sample_info$sample, drop_samples)

dds <- DESeqDataSetFromMatrix(
  countData = abundance_matrix[, keep_samples],
  colData   = sample_info[match(keep_samples, sample_info$sample), ],
  design    = ~ length + origin * temperature
)
dds <- filter_expressed(dds, min_count = min_count, min_samples = min_samples)
dds <- DESeq(dds, quiet = TRUE)

# Significant genes after removing zero-group calls (see DE_filters.R)
sig_zg <- function(res, a, b) sig(drop_zero_group_calls(res, dds, a, b, min_detect = min_detect))
W15v12 <- sig_zg(results(dds, name = "temperature_15_vs_12"), "W15", "W12")
W18v12 <- sig_zg(results(dds, name = "temperature_18_vs_12"), "W18", "W12")
W18v15 <- sig_zg(results(dds, contrast = c("temperature", "18", "15")), "W18", "W15")
S18v12 <- sig_zg(results(dds, contrast = list(c("temperature_18_vs_12", "originS.temperature18"))), "S18", "S12")
S18v15 <- sig_zg(results(dds, contrast = list(c("temperature_18_vs_12", "originS.temperature18"),
                                              c("temperature_15_vs_12", "originS.temperature15"))), "S18", "S15")
H18v15 <- sig_zg(results(dds, contrast = list(c("temperature_18_vs_12", "originH.temperature18"),
                                              c("temperature_15_vs_12", "originH.temperature15"))), "H18", "H15")

row <- data.frame(
  run                   = label,
  W15_individuals       = paste(W15_set, collapse = "+"),
  W18_individuals       = paste(W18_set, collapse = "+"),
  n_W15                 = length(W15_set),
  n_W18                 = length(W18_set),
  W_15v12               = length(W15v12),
  W_18v12               = length(W18v12),
  W_18v15               = length(W18v15),
  S_18v12               = length(S18v12),
  S_18v15               = length(S18v15),
  H_18v15               = length(H18v15),
  W_S_18v15_shared      = length(intersect(W18v15, S18v15)),
  H_shared_with_W_18v15 = length(intersect(W18v15, H18v15)),
  H_shared_with_S_18v15 = length(intersect(S18v15, H18v15)),
  min_count             = min_count,
  min_samples           = min_samples,
  min_detect            = min_detect,
  minutes               = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
)
write.csv(row, out_file, row.names = FALSE)
print(row)
