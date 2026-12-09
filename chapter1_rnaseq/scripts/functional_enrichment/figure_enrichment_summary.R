# ------------------------------------------------------------------
# Manuscript figure: summary of functional enrichment for the key gene sets
#
# Shows the three most significant GO biological process terms of each
# selected gene set, and how strongly each of these terms is enriched in
# the other sets (dot size = gene ratio, colour = -log10 FDR).
#
# Reads results/functional_enrichment/enrichment_all_sets.csv, written by
# functional_enrichment.Rmd, which must have been rendered first.
# Run from chapter1_rnaseq/.
# ------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(here)
})

setwd(here::here())

out_dir <- "results/figures/manuscript"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Gene sets shown (names as in functional_enrichment.Rmd) and their plot labels
selected_sets <- c(
  "Core shared response (all origins)"     = "Shared response\n(all origins)",
  "West-only 15 vs 12°C"                   = "West-only\n15 vs 12°C",
  "West-only 18 vs 15°C"                   = "West-only\n18 vs 15°C",
  "South-only 15 vs 12°C"                  = "South-only\n15 vs 12°C",
  "S vs W 18°C (robust to L1158)"          = "South vs West\n18°C (robust)",
  "Tier 2"                                 = "Origin-specific\n(Tier 2)",
  "Interaction genes"                      = "Interaction\ngenes"
)
# Hybrid misexpression is not shown: at gene level only 4 genes were misexpressed,
# too few to test for enrichment (see the gene-level Tier 3 report).
n_terms <- 3

enrichment <- read_csv("results/functional_enrichment/enrichment_all_sets.csv",
                       show_col_types = FALSE) %>%
  filter(source == "GO:BP", set %in% names(selected_sets))

# Top terms per set, ordered by gene-set order and significance
top_terms <- enrichment %>%
  group_by(set) %>%
  slice_min(p_value, n = n_terms, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(set_order = match(set, names(selected_sets))) %>%
  arrange(set_order, p_value)

term_order <- unique(top_terms$term_name)

plot_df <- enrichment %>%
  filter(term_name %in% term_order) %>%
  mutate(
    # One-line labels, because the x-axis labels are angled
    set_label = factor(str_replace_all(selected_sets[set], "\n", " "),
                       levels = str_replace_all(selected_sets, "\n", " ")),
    term      = factor(str_trunc(term_name, 55),
                       levels = rev(unique(str_trunc(term_order, 55))))
  )

p <- ggplot(plot_df, aes(set_label, term)) +
  geom_point(aes(size = gene_ratio, colour = -log10(p_value))) +
  # Colour capped at -log10 FDR = 15 so that differences among moderately enriched
  # terms remain visible (the robust South vs West set reaches ~45)
  scale_colour_viridis_c(name = expression(-log[10]~FDR), end = 0.92,
                         limits = c(0, 15), oob = scales::squish,
                         breaks = c(0, 5, 10, 15), labels = c("0", "5", "10", "\u2265 15")) +
  scale_size_continuous(name = "Gene ratio", range = c(1.5, 6)) +
  scale_x_discrete(drop = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(panel.grid.major = element_line(colour = "grey92"),
        axis.text = element_text(colour = "grey25"),
        axis.text.x = element_text(size = 9, angle = 40, hjust = 1, vjust = 1))

for (ext in c("png", "pdf")) {
  ggsave(file.path(out_dir, paste0("fig_enrichment_summary.", ext)), p,
         width = 7.2, height = 6.2, dpi = 600)
}

write_csv(plot_df %>% select(set, term_name, p_value, gene_ratio, intersection_size),
          file.path(out_dir, "fig_enrichment_summary_terms.csv"))

print(top_terms %>% select(set, term_name, p_value), n = Inf)
