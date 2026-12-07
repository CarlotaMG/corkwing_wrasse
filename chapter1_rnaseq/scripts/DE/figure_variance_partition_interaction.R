# ------------------------------------------------------------------
# Supplementary figure: variance partitioning (interaction model)
#
# Companion to Figure 2B (figure_variance_partition.R, additive model).
# Violin plots of the percentage of expression variance explained by origin,
# the origin x temperature interaction, temperature, body length and residuals
# for each gene (variancePartition,
# ~ (1|origin) + (1|temperature) + (1|origin:temperature) + length).
# Same style, colours and size as Figure 2B; the interaction gets its own colour.
#
# Reads results/sample_clustering/model_selection/variance_partition_interaction.csv,
# written by scripts/DE/DE_model_comparison.Rmd. Run from chapter1_rnaseq/.
# ------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(here)
})

setwd(here::here())

in_file <- "results/sample_clustering/model_selection/variance_partition_interaction.csv"
out_dir <- "results/figures/manuscript"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

factor_levels <- c("origin", "origin:temperature", "temperature", "length", "Residuals")
factor_labels <- c("origin", "origin ×\ntemperature", "temperature", "length", "Residuals")
factor_fills  <- c("origin" = "#F8766D", "origin:temperature" = "#C77CFF",
                   "temperature" = "#00BA38", "length" = "#619CFF",
                   "Residuals" = "grey85")   # Figure 2B colours + one for the interaction

vp <- read_csv(in_file, show_col_types = FALSE, name_repair = "minimal") %>%
  pivot_longer(-gene_id, names_to = "factor", values_to = "fraction") %>%
  filter(factor %in% factor_levels) %>%
  mutate(factor = factor(factor, levels = factor_levels),
         percent = 100 * fraction)

stopifnot(nlevels(droplevels(vp$factor)) == length(factor_levels))  # all five factors found

p_vp <- ggplot(vp, aes(factor, percent, fill = factor)) +
  geom_violin(scale = "width", colour = "grey20", linewidth = 0.3) +
  geom_boxplot(width = 0.07, fill = "grey", colour = "grey20", linewidth = 0.3,
               outlier.size = 0.4, outlier.colour = "black") +
  scale_fill_manual(values = factor_fills, guide = "none") +
  scale_x_discrete(labels = factor_labels) +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Variance explained (%)") +
  theme_classic(base_size = 12) +
  theme(axis.text  = element_text(colour = "grey25"),
        axis.title = element_text(colour = "grey25"))

for (ext in c("png", "pdf")) {
  ggsave(file.path(out_dir, paste0("supp_fig_variance_partition_interaction.", ext)), p_vp,
         width = 5.6, height = 4.8, dpi = 600)   # wider than Fig 2B for the extra factor; same height
}

# mean variance explained per factor (for the text)
vp %>% group_by(factor) %>%
  summarise(mean_percent = mean(percent), median_percent = median(percent)) %>%
  write_csv(file.path(out_dir, "supp_fig_variance_partition_interaction_summary.csv"))
