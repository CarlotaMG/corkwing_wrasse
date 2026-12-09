# Combine the per-task CSVs written by downsample_W1518_array.R
# into the summary file read by pairwise_contrast.Rmd.
# Usage (from the chapter1_rnaseq folder):
#   Rscript scripts/DE/combine_downsample_W1518.R <task_csv_dir> <summary_csv>

# Check arguments
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  cat("Usage: Rscript scripts/DE/combine_downsample_W1518.R <task_csv_dir> <summary_csv>\n")
  quit(save = "no", status = 1)
}
in_dir   <- args[1]
out_file <- args[2]

files <- sort(list.files(in_dir, pattern = "^task_\\d{3}\\.csv$", full.names = TRUE))
res <- do.call(rbind, lapply(files, read.csv))
res <- res[order(res$run != "reference", res$run), ]

cat("Tasks found:", nrow(res), "of 101\n")
missing <- setdiff(sprintf("task_%03d.csv", 0:100), basename(files))
if (length(missing) > 0) cat("Missing:", paste(missing, collapse = ", "), "\n")

ref <- res[res$run == "reference", ]
cat("Reference run: W 18 vs 15 =", ref$W_18v15, "(expected 4157); S =", ref$S_18v15,
    "(expected 668); H =", ref$H_18v15, "(expected 346)\n")

ds <- res[res$run != "reference", ]
cat("Downsampled runs:", nrow(ds), "\n")
cat("W 18 vs 15 (2 + 2 Western fish):", min(ds$W_18v15), "-", max(ds$W_18v15),
    " median", median(ds$W_18v15), "\n")
cat("Runs with W 18 vs 15 <= S 18 vs 15 of the same run:", sum(ds$W_18v15 <= ds$S_18v15), "\n")

write.csv(res, out_file, row.names = FALSE)
cat("Written:", out_file, "\n")
