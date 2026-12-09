# ------------------------------------------------------------------
# Manuscript figure: temperature responses of each origin
# (pairwise contrasts of the interaction model)
#
# A) Number of differentially expressed genes per temperature contrast and origin
# B) Overlap of the temperature-responsive gene repertoires among origins
#    (genes differentially expressed in at least one temperature contrast)
#
# Reads the gene sets exported by pairwise_contrast.Rmd
# (results/functional_enrichment/de_gene_sets/), so pairwise_contrast.Rmd
# must have been rendered first. Run from chapter1_rnaseq/.
# ------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(here)
})

setwd(here::here())

in_dir  <- "results/functional_enrichment/de_gene_sets"
out_dir <- "results/figures/manuscript"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

read_set <- function(name) readLines(file.path(in_dir, paste0(name, ".tsv")))

origin_colors <- c(W = "#8da0cb", H = "#66c2a5", S = "#fc8d62")
origin_labels <- c(W = "Western", H = "Hybrid", S = "Southern")

# ---------------- A) DE genes per contrast and origin ----------------
contrasts <- tribble(
  ~origin, ~contrast,      ~file,
  "W",     "15 vs 12°C",   "W15_vs_W12",
  "W",     "18 vs 15°C",   "W18_vs_W15",
  "W",     "18 vs 12°C",   "W18_vs_W12",
  "H",     "15 vs 12°C",   "H15_vs_H12",
  "H",     "18 vs 15°C",   "H18_vs_H15",
  "H",     "18 vs 12°C",   "H18_vs_H12",
  "S",     "15 vs 12°C",   "S15_vs_S12",
  "S",     "18 vs 15°C",   "S18_vs_S15",
  "S",     "18 vs 12°C",   "S18_vs_S12"
)

de_counts <- contrasts %>%
  mutate(
    n        = map_int(file, ~ length(read_set(.x))),
    origin   = factor(origin, levels = c("W", "H", "S")),
    contrast = factor(contrast, levels = c("15 vs 12°C", "18 vs 15°C", "18 vs 12°C"))
  )

pA <- ggplot(de_counts, aes(contrast, n, fill = origin)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75,
           colour = "grey30", linewidth = 0.2) +
  geom_text(aes(label = scales::comma(n)),
            position = position_dodge(width = 0.8),
            vjust = -0.4, size = 3.1, colour = "grey30") +
  scale_fill_manual(values = origin_colors, labels = origin_labels, name = NULL) +
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "Differentially expressed genes") +
  theme_classic(base_size = 12) +
  theme(legend.position = "top",
        axis.text = element_text(colour = "grey25"),
        axis.title = element_text(colour = "grey25"))

# ---------------- B) Overlap of temperature-responsive repertoires ----------------
repertoire <- list(
  W = Reduce(union, map(c("W15_vs_W12", "W18_vs_W15", "W18_vs_W12"), read_set)),
  H = Reduce(union, map(c("H15_vs_H12", "H18_vs_H15", "H18_vs_H12"), read_set)),
  S = Reduce(union, map(c("S15_vs_S12", "S18_vs_S15", "S18_vs_S12"), read_set))
)
W <- repertoire$W; H <- repertoire$H; S <- repertoire$S

overlap <- tibble(
  category = c("W + H + S", "W + H", "W + S", "H + S", "W only", "H only", "S only"),
  n = c(
    length(Reduce(intersect, list(W, H, S))),
    length(setdiff(intersect(W, H), S)),
    length(setdiff(intersect(W, S), H)),
    length(setdiff(intersect(H, S), W)),
    length(setdiff(W, union(H, S))),
    length(setdiff(H, union(W, S))),
    length(setdiff(S, union(W, H)))
  ),
  fill = c("grey45", "grey78", "grey78", "grey78",
           origin_colors[["W"]], origin_colors[["H"]], origin_colors[["S"]])
) %>%
  mutate(category = factor(category, levels = rev(category)))

pB <- ggplot(overlap, aes(n, category)) +
  geom_col(aes(fill = fill), width = 0.7, colour = "grey30", linewidth = 0.2) +
  geom_text(aes(label = scales::comma(n)), hjust = -0.15, size = 3.1, colour = "grey30") +
  scale_fill_identity() +
  scale_x_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.15))) +
  labs(x = "Temperature-responsive genes", y = NULL) +
  theme_classic(base_size = 12) +
  theme(axis.text = element_text(colour = "grey25"),
        axis.title = element_text(colour = "grey25"))

# ---------------- Save ----------------
for (ext in c("png", "pdf")) {
  ggsave(file.path(out_dir, paste0("fig_temperature_responses_A.", ext)), pA,
         width = 6, height = 4.2, dpi = 600)
  # Panel B is shorter than A so that the stacked figure fits on one page
  ggsave(file.path(out_dir, paste0("fig_temperature_responses_B.", ext)), pB,
         width = 6, height = 3, dpi = 600)
}

write_csv(de_counts %>% select(origin, contrast, n),
          file.path(out_dir, "fig_temperature_responses_A_counts.csv"))
write_csv(overlap %>% select(category, n),
          file.path(out_dir, "fig_temperature_responses_B_counts.csv"))

print(de_counts); print(overlap)
