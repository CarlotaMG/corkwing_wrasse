# ------------------------------------------------------------------
# Supplementary figure: eye-gene score (West-dominant 12°C genes with
# vision orthologs) in relation to total length, all 39 individuals.
#
# Reads results/figures/manuscript_data/vision_score_length.csv and
# vision_score_length_stats.csv, written by functional_enrichment.Rmd.
# Origin colours as in figure_trajectories.R. Run from chapter1_rnaseq/.
# ------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(here)
})

setwd(here::here())

out_dir <- "results/figures/manuscript"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

origin_colors      <- c(W = "#8da0cb", H = "#66c2a5", S = "#fc8d62")
origin_labels      <- c(W = "West", H = "Hybrid", S = "South")
temperature_shapes <- c("12" = 16, "15" = 15, "18" = 17)

d <- read_csv("results/figures/manuscript_data/vision_score_length.csv",
              show_col_types = FALSE) %>%
  mutate(origin      = factor(origin, levels = c("W", "H", "S")),
         temperature = factor(temperature, levels = c(12, 15, 18)))

st <- read_csv("results/figures/manuscript_data/vision_score_length_stats.csv",
               show_col_types = FALSE) %>%
  filter(scope == "all")

format_p <- function(p) if (p < 0.001) "P < 0.001" else paste0("P = ", signif(p, 2))

fig <- ggplot(d, aes(length_mm, eye_gene_score)) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
              colour = "black", linewidth = 0.6) +
  geom_point(aes(colour = origin, shape = temperature), size = 3.5) +
  scale_colour_manual(values = origin_colors, labels = origin_labels, name = "Origin") +
  scale_shape_manual(values = temperature_shapes, name = "Temperature (°C)") +
  labs(x = "Total length (mm)",
       y = "Eye-gene score (mean z-score)",
       subtitle = paste0("r = ", round(st$r, 2), ", ", format_p(st$p), ", n = ", st$n)) +
  theme_minimal(base_size = 14)

for (ext in c("png", "pdf")) {
  ggsave(file.path(out_dir, paste0("supp_fig_vision_length.", ext)), fig,
         width = 8, height = 6, dpi = 300)
}
message("Saved ", file.path(out_dir, "supp_fig_vision_length.png"))
