# ------------------------------------------------------------------
# Manuscript figure: sample structure (MDS of variance-stabilized counts)
#
# Reads results/figures/manuscript_data/mds_coordinates.csv, written by
# DE_model_comparison.Rmd (MDS section). Run from chapter1_rnaseq/.
# ------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(here)
})

setwd(here::here())

out_dir <- "results/figures/manuscript"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

temperature_colors <- c("12" = "#4C78A8", "15" = "#e6ab02", "18" = "#E45756")
origin_shapes      <- c(W = 16, H = 17, S = 15)

mds <- read_csv("results/figures/manuscript_data/mds_coordinates.csv",
                show_col_types = FALSE) %>%
  mutate(temperature = factor(temperature, levels = c(12, 15, 18)),
         origin      = factor(origin, levels = c("W", "H", "S")))

p <- ggplot(mds, aes(MDS1, MDS2)) +
  stat_ellipse(aes(group = temperature, colour = temperature),
               type = "t", level = 0.95, linetype = 2, linewidth = 0.5) +
  geom_point(aes(colour = temperature, shape = origin), size = 3, alpha = 0.9) +
  scale_colour_manual(values = temperature_colors,
                      labels = c("12°C", "15°C", "18°C"), name = "Temperature") +
  scale_shape_manual(values = origin_shapes,
                     labels = c(W = "Western", H = "Hybrid", S = "Southern"), name = "Origin") +
  labs(x = "MDS1", y = "MDS2") +
  theme_classic(base_size = 12) +
  theme(axis.text = element_text(colour = "grey25"),
        axis.title = element_text(colour = "grey25"),
        legend.text = element_text(colour = "grey25"),
        legend.title = element_text(colour = "grey25"))

for (ext in c("png", "pdf")) {
  ggsave(file.path(out_dir, paste0("fig_sample_structure.", ext)), p,
         width = 6.5, height = 4.8, dpi = 600)
}
