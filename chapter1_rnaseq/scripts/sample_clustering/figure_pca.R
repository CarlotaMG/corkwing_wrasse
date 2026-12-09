# ------------------------------------------------------------------
# Supplementary figure: principal component analysis of all samples
#
#   Top row:    coloured by temperature (shapes = origin), ellipses per temperature
#   Bottom row: coloured by origin (shapes = temperature), ellipses per origin
#   Columns:    PC1 vs PC2, PC1 vs PC3, PC2 vs PC3 (same axis limits in both rows;
#               x-axis titles and tick labels shown once per column)
#
# Same design as the PCA report (colours, shapes, 95% t-ellipses).
# Reads results/figures/manuscript_data/pca_coordinates.csv and
# pca_variance_explained.csv, written by PCA.Rmd. Run from chapter1_rnaseq/.
# ------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(here)
})

setwd(here::here())

out_dir <- "results/figures/manuscript"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

origin_colors      <- c("West" = "#8da0cb", "Hybrid" = "#66c2a5", "South" = "#fc8d62")
temperature_colors <- c("12" = "#4C78A8", "15" = "#e6ab02", "18" = "#E45756")

pca <- read_csv("results/figures/manuscript_data/pca_coordinates.csv", show_col_types = FALSE) %>%
  mutate(origin      = factor(origin, levels = c("Hybrid", "South", "West")),
         temperature = factor(temperature, levels = c(12, 15, 18)))
pv <- read_csv("results/figures/manuscript_data/pca_variance_explained.csv", show_col_types = FALSE)
percentVar <- setNames(pv$percent_variance, pv$PC)

axis_label <- function(pc) paste0(pc, " (", percentVar[[pc]], "% variance)")
pc_combos  <- list(c("PC1", "PC2"), c("PC1", "PC3"), c("PC2", "PC3"))

pca_panel <- function(combo, color_by) {
  shape_by <- if (color_by == "temperature") "origin" else "temperature"
  palette  <- if (color_by == "temperature") temperature_colors else origin_colors
  shapes   <- if (shape_by == "origin") c("Hybrid" = 16, "South" = 17, "West" = 18)
              else c("12" = 16, "15" = 17, "18" = 18)
  ggplot(pca, aes(.data[[combo[1]]], .data[[combo[2]]],
                  colour = .data[[color_by]], shape = .data[[shape_by]])) +
    geom_point(size = 3) +
    stat_ellipse(aes(group = .data[[color_by]]),
                 type = "t", level = 0.95, linewidth = 0.8, linetype = 2) +
    scale_colour_manual(values = palette,
                        name = if (color_by == "temperature") "Temperature (°C)" else "Origin") +
    scale_shape_manual(values = shapes,
                       name = if (shape_by == "origin") "Origin" else "Temperature (°C)") +
    labs(x = axis_label(combo[1]), y = axis_label(combo[2])) +
    theme_minimal(base_size = 14)
}

# Same axis limits for both rows of a column (covering points and ellipses),
# so the temperature and origin panels can be compared directly
panel_limits <- function(combo) {
  built <- lapply(c("temperature", "origin"), function(cb) ggplot_build(pca_panel(combo, cb)))
  xs <- unlist(lapply(built, function(b) unlist(lapply(b$data, `[[`, "x"))))
  ys <- unlist(lapply(built, function(b) unlist(lapply(b$data, `[[`, "y"))))
  list(x = range(xs, na.rm = TRUE), y = range(ys, na.rm = TRUE))
}
limits <- lapply(pc_combos, panel_limits)

panels <- c(
  lapply(seq_along(pc_combos), function(i)
    pca_panel(pc_combos[[i]], "temperature") +
      coord_cartesian(xlim = limits[[i]]$x, ylim = limits[[i]]$y)),
  lapply(seq_along(pc_combos), function(i)
    pca_panel(pc_combos[[i]], "origin") +
      coord_cartesian(xlim = limits[[i]]$x, ylim = limits[[i]]$y))
)

# One legend per row, to the right of the row (third column)
panels[c(1, 2, 4, 5)] <- lapply(panels[c(1, 2, 4, 5)], function(p) p + theme(legend.position = "none"))
panels[c(3, 6)]       <- lapply(panels[c(3, 6)],       function(p) p + theme(legend.position = "right"))

# Row labels A (temperature, top row) and B (origin, bottom row) are drawn in a
# narrow column of their own to the left of the panels (see below)
row_label <- function(lab) {
  wrap_elements(full = grid::textGrob(lab, x = 0.3, y = 0.98, vjust = 1,
                                      gp = grid::gpar(fontface = "bold", fontsize = 20)))
}

# Each column (same axes in both rows) is combined separately, so that its
# x-axis title and tick labels are shown once (bottom row) and its y-axis title
# once, spanning both rows; titles are never merged across columns.
column <- function(i) {
  top    <- panels[[i]]
  bottom <- panels[[i + 3]]
  if (packageVersion("patchwork") >= "1.2.0") {
    wrap_plots(top, bottom, ncol = 1, guides = "keep") +
      plot_layout(axes = "collect_x", axis_titles = "collect")
  } else {
    # Older patchwork: remove the top-row x axis and bottom-row y title by hand
    wrap_plots(top + theme(axis.title.x = element_blank(), axis.text.x = element_blank()),
               bottom + theme(axis.title.y = element_blank()),
               ncol = 1, guides = "keep")
  }
}

labels <- wrap_plots(row_label("A"), row_label("B"), ncol = 1)
fig <- wrap_plots(c(list(labels), lapply(1:3, column)), ncol = 4,
                  widths = c(0.08, 1, 1, 1))

for (ext in c("png", "pdf")) {
  ggsave(file.path(out_dir, paste0("fig_supp_pca.", ext)), fig,
         width = 18, height = 11, dpi = 300)
}
message("Saved ", file.path(out_dir, "fig_supp_pca.png"))
