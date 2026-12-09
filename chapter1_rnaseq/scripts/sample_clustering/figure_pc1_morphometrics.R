# ------------------------------------------------------------------
# Supplementary figure: PC1 in relation to body length, weight and
# condition factor, adjusted for temperature and origin (partial residuals
# of PC1 ~ temperature + origin + trait, with the fitted slope).
#
# Same design as the PCA report; shapes and colours as in figure_pca.R.
# Reads results/figures/manuscript_data/pc1_morphometrics_partial_residuals.csv
# and pc1_morphometrics_models.csv, written by PCA.Rmd. Run from chapter1_rnaseq/.
# ------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(here)
})

setwd(here::here())

out_dir <- "results/figures/manuscript"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

temperature_colors <- c("12" = "#4C78A8", "15" = "#e6ab02", "18" = "#E45756")
origin_shapes      <- c("Hybrid" = 16, "South" = 17, "West" = 18)

pr <- read_csv("results/figures/manuscript_data/pc1_morphometrics_partial_residuals.csv",
               show_col_types = FALSE) %>%
  mutate(temperature = factor(temperature, levels = c(12, 15, 18)),
         origin      = factor(origin, levels = c("Hybrid", "South", "West")))
models <- read_csv("results/figures/manuscript_data/pc1_morphometrics_models.csv",
                   show_col_types = FALSE)

format_p <- function(p) if (p < 0.001) "P < 0.001" else paste0("P = ", signif(p, 2))

trait_panel <- function(trait_label, tag) {
  d   <- dplyr::filter(pr, trait == trait_label)
  m   <- dplyr::filter(models, Trait == trait_label)
  est <- m$Estimate
  ggplot(d, aes(trait_value, partial_PC1, colour = temperature, shape = origin)) +
    geom_abline(intercept = -est * mean(d$trait_value), slope = est, colour = "black") +
    geom_point(size = 3) +
    scale_colour_manual(values = temperature_colors, name = "Temperature (°C)") +
    scale_shape_manual(values = origin_shapes, name = "Origin") +
    labs(x = trait_label,
         y = "PC1 (adjusted for temperature and origin)",
         subtitle = paste0("Estimate = ", signif(est, 3), ", ", format_p(m$P)),
         tag = tag) +
    theme_minimal(base_size = 14) +
    theme(plot.tag = element_text(face = "bold", size = 20))
}

fig <- wrap_plots(
  trait_panel("Length (mm)", "A"),
  trait_panel("Weight (g)", "B"),
  trait_panel("Condition factor (K)", "C"),
  ncol = 3, guides = "collect"
)
# One y-axis title for the row (all panels share it)
if (packageVersion("patchwork") >= "1.2.0") {
  fig <- fig + plot_layout(axis_titles = "collect")
}

for (ext in c("png", "pdf")) {
  ggsave(file.path(out_dir, paste0("fig_supp_pc1_morphometrics.", ext)), fig,
         width = 18, height = 6, dpi = 300)
}
message("Saved ", file.path(out_dir, "fig_supp_pc1_morphometrics.png"))
