# ------------------------------------------------------------------
# Manuscript figure: hybrid expression inheritance at gene level
#
# Same design and colours as figure_inheritance.R (isoform level):
# (1) fig_inheritance_gene_proportions: proportion of genes in every
#     inheritance category at each temperature, and at 18°C without the
#     12°C-like Southern individual L1158.
# (2) fig_inheritance_gene: number of genes in the dominant, additive and
#     misexpressed categories (total above each bar).
# Neither panel has a legend: in the manuscript figure the classification
# scheme above them uses the same colours ("other" = light grey, explained in
# the caption).
# (3) fig_inheritance_gene_vs_isoform: genes classified as West-dominant,
#     South-dominant or misexpressed at gene level and at isoform level (genes
#     with at least one classified isoform).
#
# Reads results/figures/manuscript_data/tier3_gene_category_counts.csv and
# tier3_gene_vs_isoform_counts.csv, written by Tier3_gene_DE.Rmd.
# Run from chapter1_rnaseq/.
# ------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(here)
})

setwd(here::here())

out_dir <- "results/figures/manuscript"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Colours and order as in figure_inheritance.R
category_colors <- c(
  conserved                 = "#E5F5E0",
  additive                  = "#FEE0D2",
  other                     = "#F0F0F0",
  parent_like_W             = "#8da0cb",
  parent_like_S             = "#fc8d62",
  transgressive_up          = "#E6AB02",
  transgressive_down        = "#FFD92F",
  within_range_misexpressed = "#99FF99"
)
# everything except conserved and other: hybrids differ from at least one parent
rare_categories <- c("additive", names(category_colors)[4:8])

set_levels <- c("12", "15", "18", "18_no1158")
set_labels <- c("12°C", "15°C", "18°C", "18°C\nwithout\nL1158")

all_counts <- read_csv("results/figures/manuscript_data/tier3_gene_category_counts.csv",
                       show_col_types = FALSE) %>%
  mutate(set = as.character(set)) %>%
  dplyr::filter(category %in% names(category_colors)) %>%
  mutate(category = factor(category, levels = names(category_colors)),
         set      = factor(set, levels = set_levels, labels = set_labels))

theme_inh <- theme_classic(base_size = 12) +
  theme(axis.text = element_text(colour = "grey25"),
        axis.title = element_text(colour = "grey25"),
        legend.text = element_text(colour = "grey25"),
        # No x-axis line: it would cover the thin slices at the bottom of the bars
        axis.line.x = element_blank())

# ---- (1) Proportions of all categories ----
p_prop <- ggplot(all_counts, aes(set, n_genes, fill = category)) +
  geom_col(position = "fill", width = 0.65) +
  scale_fill_manual(values = category_colors, guide = "none") +
  scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Proportion of genes") +
  theme_inh

for (ext in c("png", "pdf")) {
  ggsave(file.path(out_dir, paste0("fig_inheritance_gene_proportions.", ext)), p_prop,
         width = 3.8, height = 4.2, dpi = 600)
}

# ---- (2) Counts of parent-like and misexpressed categories ----
counts <- all_counts %>% dplyr::filter(category %in% rare_categories)
totals <- counts %>% group_by(set) %>% summarise(n = sum(n_genes), .groups = "drop")

p <- ggplot(counts, aes(set, n_genes, fill = category)) +
  geom_col(width = 0.65) +
  geom_text(data = totals, aes(set, n, label = scales::comma(n)), inherit.aes = FALSE,
            vjust = -0.4, size = 3.5, colour = "grey25") +
  scale_fill_manual(values = category_colors, guide = "none") +
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "Number of genes") +
  theme_inh

for (ext in c("png", "pdf")) {
  ggsave(file.path(out_dir, paste0("fig_inheritance_gene.", ext)), p,
         width = 3.8, height = 4.2, dpi = 600)
}

# ---- (3) Gene level vs isoform level ----
comparison <- read_csv("results/figures/manuscript_data/tier3_gene_vs_isoform_counts.csv",
                       show_col_types = FALSE) %>%
  pivot_longer(c(`Genes (gene level)`, `Genes (isoform level)`),
               names_to = "level", values_to = "n_genes") %>%
  mutate(level = factor(level, levels = c("Genes (gene level)", "Genes (isoform level)"),
                        labels = c("Gene level", "Isoform level")),
         Category = factor(Category, levels = c("West-dominant", "South-dominant", "Misexpressed")))

comparison_colors <- c("West-dominant" = "#8da0cb", "South-dominant" = "#fc8d62",
                       "Misexpressed" = "#E6AB02")

p_cmp <- ggplot(comparison, aes(Temperature, n_genes, fill = Category)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_text(aes(label = scales::comma(n_genes)), position = position_dodge(width = 0.75),
            vjust = -0.4, size = 3, colour = "grey25") +
  facet_wrap(~ level) +
  scale_fill_manual(values = comparison_colors, name = NULL) +
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "Number of genes") +
  theme_inh +
  theme(strip.background = element_blank(), strip.text = element_text(size = 12),
        legend.position = "top")

for (ext in c("png", "pdf")) {
  ggsave(file.path(out_dir, paste0("fig_inheritance_gene_vs_isoform.", ext)), p_cmp,
         width = 8, height = 4.5, dpi = 600)
}

write_csv(all_counts, file.path(out_dir, "fig_inheritance_gene_counts.csv"))
