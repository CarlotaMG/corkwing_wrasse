# ------------------------------------------------------------------
# Manuscript figure: variance partitioning (additive model), Figure 2B
#
# Violin plots of the percentage of expression variance explained by origin,
# temperature, body length and residuals for each gene (variancePartition,
# ~ (1|origin) + (1|temperature) + length). No title or legend: factors are
# labelled on the x-axis.
#
# Reads results/sample_clustering/model_selection/variance_partition_additive.csv,
# written by scripts/DE/DE_model_comparison.Rmd. Run from chapter1_rnaseq/.
# ------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(here)
})

setwd(here::here())

in_file <- "results/sample_clustering/model_selection/variance_partition_additive.csv"
out_dir <- "results/figures/manuscript"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

factor_levels <- c("origin", "temperature", "length", "Residuals")
factor_fills  <- c(origin = "#F8766D", temperature = "#00BA38",
                   length = "#619CFF", Residuals = "grey85")   # as in the original plot

vp <- read_csv(in_file, show_col_types = FALSE) %>%
  pivot_longer(-gene_id, names_to = "factor", values_to = "fraction") %>%
  filter(factor %in% factor_levels) %>%
  mutate(factor = factor(factor, levels = factor_levels),
         percent = 100 * fraction)

p_vp <- ggplot(vp, aes(factor, percent, fill = factor)) +
  geom_violin(scale = "width", colour = "grey20", linewidth = 0.3) +
  geom_boxplot(width = 0.07, fill = "grey", colour = "grey20", linewidth = 0.3,
               outlier.size = 0.4, outlier.colour = "black") +
  scale_fill_manual(values = factor_fills, guide = "none") +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Variance explained (%)") +
  theme_classic(base_size = 12) +           # as panel A (figure_sample_structure.R)
  theme(axis.text  = element_text(colour = "grey25"),
        axis.title = element_text(colour = "grey25"))

for (ext in c("png", "pdf")) {
  ggsave(file.path(out_dir, paste0("fig_variance_partition.", ext)), p_vp,
         width = 4.6, height = 4.8, dpi = 600)   # same height as panel A (fig_sample_structure), so text sizes match
}

# mean variance explained per factor (for the text)
vp %>% group_by(factor) %>%
  summarise(mean_percent = mean(percent), median_percent = median(percent)) %>%
  write_csv(file.path(out_dir, "fig_variance_partition_summary.csv"))
