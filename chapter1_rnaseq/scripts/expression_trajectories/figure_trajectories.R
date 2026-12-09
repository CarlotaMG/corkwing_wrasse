# ------------------------------------------------------------------
# Manuscript figures: expression trajectories and South-West divergence
#
# 1) PCA trajectories (whole transcriptome and focal gene sets): individual
#    fish (small points) and group centroids connected by temperature
# 2) Mean South-West expression divergence across temperatures (bootstrap 95% CI)
#
# Reads results/figures/manuscript_data/, written by expression_trajectories.Rmd.
# Run from chapter1_rnaseq/.
# ------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(here)
})

setwd(here::here())

data_dir <- "results/figures/manuscript_data"
out_dir  <- "results/figures/manuscript"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

origin_colors      <- c(W = "#8da0cb", H = "#66c2a5", S = "#fc8d62")
origin_labels      <- c(W = "Western", H = "Hybrid", S = "Southern")
temperature_colors <- c("12" = "#4C78A8", "15" = "#e6ab02", "18" = "#E45756")
temperature_shapes <- c("12" = 16, "15" = 17, "18" = 15)

theme_ms <- theme_classic(base_size = 11) +
  theme(axis.text  = element_text(colour = "grey25"),
        axis.title = element_text(colour = "grey25"),
        strip.background = element_blank(),
        strip.text = element_text(colour = "grey20", face = "bold", size = 10),
        legend.text  = element_text(colour = "grey25"),
        legend.title = element_text(colour = "grey25"))

# ---------------- 1) PCA trajectories ----------------
sets_main <- c("Whole transcriptome", "Tier 1", "Tier 2",
               "Interaction genes", "Tier 2b", "Tier 3 misexpressed")

variance <- read_csv(file.path(data_dir, "trajectory_variance.csv"), show_col_types = FALSE)

# Keep only the sets the trajectories report produced (the Tier 3 misexpressed
# set is skipped there when it has fewer than min_set_size genes)
sets_main <- intersect(sets_main, unique(variance$gene_set))

variance <- variance %>%
  filter(gene_set %in% sets_main) %>%
  mutate(gene_set = factor(gene_set, levels = sets_main)) %>%
  arrange(gene_set)

prep <- function(df) {
  df %>%
    filter(gene_set %in% sets_main) %>%
    mutate(gene_set    = factor(gene_set, levels = sets_main),
           origin      = factor(origin, levels = c("W", "H", "S")),
           temperature = factor(temperature, levels = c(12, 15, 18)))
}

samples   <- prep(read_csv(file.path(data_dir, "trajectory_samples.csv"),   show_col_types = FALSE))
centroids <- prep(read_csv(file.path(data_dir, "trajectory_centroids.csv"), show_col_types = FALSE)) %>%
  arrange(gene_set, origin, temperature)

# one panel per gene set: gene set as panel title, variance explained on the axes
traj_panel <- function(set) {
  v <- filter(variance, gene_set == set)
  ggplot() +
    geom_point(data = filter(samples, gene_set == set),
               aes(PC1, PC2, colour = origin, shape = temperature),
               size = 1.4, alpha = 0.45) +
    geom_path(data = filter(centroids, gene_set == set),
              aes(PC1, PC2, colour = origin, group = origin),
              linewidth = 0.9) +
    geom_point(data = filter(centroids, gene_set == set),
               aes(PC1, PC2, fill = temperature),
               shape = 21, size = 2.6, colour = "grey15", stroke = 0.5) +
    scale_colour_manual(values = origin_colors, labels = origin_labels, name = "Origin", drop = FALSE,
                        guide = guide_legend(order = 1)) +
    scale_fill_manual(values = temperature_colors,
                      labels = c("12°C", "15°C", "18°C"), name = "Temperature", drop = FALSE,
                      guide = guide_legend(order = 2)) +
    scale_shape_manual(values = temperature_shapes, labels = c("12°C", "15°C", "18°C"),
                       name = "Individual fish", drop = FALSE,
                       guide = guide_legend(order = 3, override.aes = list(colour = "grey40", alpha = 1, size = 2.2))) +
    labs(title = set,
         x = sprintf("PC1 (%.1f%%)", v$PC1_var),
         y = sprintf("PC2 (%.1f%%)", v$PC2_var)) +
    theme_ms +
    theme(plot.title = element_text(colour = "grey20", face = "bold", size = 10, hjust = 0.5))
}

p_traj <- wrap_plots(map(sets_main, traj_panel), ncol = 3) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom",
        legend.box = "vertical",          # legends in two rows (three do not fit side by side)
        legend.spacing.y = unit(0, "pt"),
        legend.margin = margin(0, 0, 0, 0),
        plot.tag = element_text(face = "bold", size = 13, colour = "#333333"))

for (ext in c("png", "pdf")) {
  ggsave(file.path(out_dir, paste0("fig_trajectories.", ext)), p_traj,
         width = 7.2, height = 6.8, dpi = 600)
}

# ---------------- 2) South-West divergence ----------------
set_colors <- c("Tier 1"              = "#4D4D4D",
                "Tier 2"              = "#8C510A",
                "Interaction genes"   = "#C51B7D",
                "Tier 2b"             = "#01665E",
                "Tier 3 Misexpressed" = "#5E3C99")
divergence <- read_csv(file.path(data_dir, "south_west_divergence_bootstrap.csv"),
                       show_col_types = FALSE) %>%
  filter(Gene_Set %in% names(set_colors)) %>%
  mutate(Gene_Set = factor(Gene_Set, levels = names(set_colors)),
         temperature = factor(temperature, levels = c(12, 15, 18),
                              labels = c("12°C", "15°C", "18°C")))

# Hollow symbol for Tier 3 misexpressed (shape 21 with white fill)
set_fills <- set_colors
set_fills["Tier 3 Misexpressed"] <- "white"
set_shapes <- c("Tier 1" = 21, "Tier 2" = 22, "Interaction genes" = 24,
                "Tier 2b" = 23, "Tier 3 Misexpressed" = 21)
set_labels <- c(names(set_colors)[1:4], "Tier 3 misexpressed")

# Points are plotted exactly at each temperature (no horizontal dodging)
p_div <- ggplot(divergence,
                aes(temperature, Mean_Divergence, colour = Gene_Set,
                    fill = Gene_Set, shape = Gene_Set, group = Gene_Set)) +
  geom_line(linewidth = 0.8) +
  geom_errorbar(aes(ymin = CI_Lower, ymax = CI_Upper),
                width = 0.08, linewidth = 0.5) +
  geom_point(size = 2.6, stroke = 0.9) +
  scale_colour_manual(values = set_colors, labels = set_labels, name = "Gene set") +
  scale_fill_manual(values = set_fills, labels = set_labels, name = "Gene set") +
  scale_shape_manual(values = set_shapes, labels = set_labels, name = "Gene set") +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL,
       y = "Mean |South \u2212 West| expression difference\n(VST, log2 scale)") +
  theme_ms +
  theme(legend.position = "inside",
        legend.position.inside = c(0.02, 0.98),
        legend.justification = c(0, 1))

for (ext in c("png", "pdf")) {
  ggsave(file.path(out_dir, paste0("fig_divergence.", ext)), p_div,
         width = 6.5, height = 4.5, dpi = 600)
}
