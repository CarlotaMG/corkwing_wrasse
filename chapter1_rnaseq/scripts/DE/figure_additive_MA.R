# ------------------------------------------------------------------
# Supplementary figures: differential expression under the additive model
#
#   supp_fig_additive_temperature: MA plots of the three temperature contrasts
#     and their Venn diagram; the centre (genes DE in all three contrasts) is
#     the starting set for Tier 1, and the line below gives Tier 1 after
#     removing genes with an origin x temperature interaction.
#   supp_fig_additive_origin: MA plots of the three origin contrasts and their
#     Venn diagram; the line below splits the South-West genes into Tier 2
#     (no interaction) and Tier 2b (interaction).
#
# MA plots and Venn diagrams use the same style as figure_pairwise_MA.R
# (Figure 3 and the pairwise origin figure). Layout as in the original
# supplementary figures: two MA plots on top, one centred below, Venn on the right.
#
# Reads results/DE/*_additive_model/*_DE_results.csv (Tier_1_2_DE.Rmd) and
# results/DE/interaction_effects/significant_interaction_genes.csv
# (DE_model_comparison.Rmd). Run from chapter1_rnaseq/.
# ------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(here)
})

setwd(here::here())

out_dir <- "results/figures/manuscript"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

alpha    <- 0.05
y_limit  <- 10          # fold changes beyond +/- y_limit are drawn as triangles at the edge
grey_txt <- "#404040"
venn_alpha <- 0.65     # transparency of the Venn circles

# colour a fill has when drawn with venn_alpha on white, so that the labels
# match the circles exactly
on_white <- function(col, alpha = venn_alpha) {
  m <- grDevices::col2rgb(col) / 255
  grDevices::rgb(t(alpha * m + (1 - alpha)))
}

# ---------------- helpers (as in figure_pairwise_MA.R) ----------------
read_contrast <- function(file) {
  read_csv(file, show_col_types = FALSE, name_repair = "unique_quiet") %>%
    dplyr::rename(gene_id = 1) %>%
    filter(!is.na(log2FoldChange), baseMean > 0) %>%
    mutate(sig = !is.na(padj) & padj < alpha,
           out = abs(log2FoldChange) > y_limit,
           y   = pmax(pmin(log2FoldChange, y_limit), -y_limit))
}

ma_plot <- function(df, y_title = TRUE) {
  up   <- sum(df$sig & df$log2FoldChange > 0)
  down <- sum(df$sig & df$log2FoldChange < 0)
  inside <- filter(df, !out)
  edge   <- filter(df, out) %>% mutate(shape = ifelse(log2FoldChange > 0, "up", "down"))
  ggplot() +
    geom_point(data = filter(inside, !sig), aes(baseMean, y), colour = "#bdbdbd", size = 0.22, stroke = 0) +
    geom_point(data = filter(inside, sig),  aes(baseMean, y), colour = "#d7301f", size = 0.3, stroke = 0) +
    geom_point(data = edge, aes(baseMean, y, shape = shape, colour = sig, fill = sig), size = 0.9, stroke = 0.2) +
    scale_shape_manual(values = c(up = 17, down = 25), guide = "none") +
    scale_colour_manual(values = c(`FALSE` = "#bdbdbd", `TRUE` = "#d7301f"), guide = "none") +
    scale_fill_manual(values = c(`FALSE` = "#bdbdbd", `TRUE` = "#d7301f"), guide = "none") +
    geom_hline(yintercept = 0, colour = "#555555", linewidth = 0.3) +
    annotate("text", x = 10^5.85, y = y_limit - 0.6, label = paste0("↑ ", scales::comma(up)),
             hjust = 1, vjust = 1, colour = "#2166ac", fontface = "bold", size = 3.1) +
    annotate("text", x = 10^5.85, y = -y_limit + 0.6, label = paste0("↓ ", scales::comma(down)),
             hjust = 1, vjust = 0, colour = "#2166ac", fontface = "bold", size = 3.1) +
    scale_x_log10(limits = c(0.1, 1e6), breaks = c(1, 100, 1e4),
                  labels = scales::label_math(10^.x, format = log10), expand = c(0, 0)) +
    scale_y_continuous(limits = c(-y_limit - 0.8, y_limit + 0.8), breaks = c(-10, -5, 0, 5, 10),
                       labels = if (y_title) waiver() else NULL, expand = c(0, 0)) +
    labs(x = "mean of normalized counts", y = if (y_title) "log fold change" else NULL) +
    theme_classic(base_size = 9) +
    theme(axis.text = element_text(colour = grey_txt, size = 7.5),
          axis.title = element_text(colour = grey_txt, size = 8),
          axis.ticks = element_line(colour = grey_txt, linewidth = 0.3),
          axis.ticks.length = unit(0.7, "mm"),
          axis.line = element_line(linewidth = 0.35),
          plot.margin = margin(2, 6, 2, 3))
}

# coloured rounded label (as the column headers of the pairwise figures)
label_plot <- function(text, fill) {
  ggplot() +
    geom_label(aes(0, 0, label = text), fill = fill, colour = "#303030", fontface = "bold",
               size = 3.5, linewidth = 0, label.r = unit(1.5, "mm"),
               label.padding = unit(1.2, "mm")) +
    theme_void() + coord_cartesian(clip = "off")
}

ma_block <- function(file, label, fill, y_title = TRUE) {
  wrap_plots(label_plot(label, fill), ma_plot(read_contrast(file), y_title), ncol = 1, heights = c(0.13, 1))
}

# three-set Venn diagram (circles of radius 1; a top left, b top right, c bottom),
# set names as coloured labels outside the circles; bold_centre highlights the
# triple intersection
venn_plot <- function(sets, fills, names, bold_centre = FALSE) {
  A <- sets[[1]]; B <- sets[[2]]; C <- sets[[3]]
  n <- c(a = length(setdiff(A, union(B, C))), b = length(setdiff(B, union(A, C))),
         c = length(setdiff(C, union(A, B))), ab = length(setdiff(intersect(A, B), C)),
         ac = length(setdiff(intersect(A, C), B)), bc = length(setdiff(intersect(B, C), A)),
         abc = length(Reduce(intersect, list(A, B, C))))
  centres <- tibble(set = c("a", "b", "c"), x0 = c(-0.55, 0.55, 0), y0 = c(0.35, 0.35, -0.55))
  theta <- seq(0, 2 * pi, length.out = 200)
  circles <- centres %>% rowwise() %>%
    reframe(set = set, x = x0 + cos(theta), y = y0 + sin(theta))
  lab <- tibble(region = names(n), n = n,
                x = c(-1.0, 1.0, 0, 0, -0.6, 0.6, 0),
                y = c(0.6, 0.6, -1.15, 0.8, -0.24, -0.24, 0.12),
                face = ifelse(bold_centre & names(n) == "abc", "bold", "plain"))
  set_lab <- tibble(x = c(-1.15, 1.15, 0), y = c(1.55, 1.55, -1.82), label = names, fill = on_white(fills))
  ggplot() +
    geom_polygon(data = circles, aes(x, y, group = set, fill = set),
                 colour = "#808080", linewidth = 0.3, alpha = venn_alpha) +
    geom_text(data = lab, aes(x, y, label = scales::comma(n), fontface = face),
              size = 4.2, colour = "#202020") +
    scale_fill_manual(values = setNames(fills, c("a", "b", "c")), guide = "none") +
    ggnewscale_free_label(set_lab) +
    coord_fixed(xlim = c(-1.75, 1.75), ylim = c(-2.0, 1.75), expand = FALSE, clip = "off") +
    theme_void() +
    theme(plot.margin = margin(4, 4, 4, 4))
}

# set-name labels without a second fill scale: one geom_label per set
ggnewscale_free_label <- function(d) {
  lapply(seq_len(nrow(d)), function(i)
    annotate("label", x = d$x[i], y = d$y[i], label = d$label[i], fill = d$fill[i],
             colour = "#303030", fontface = "bold", size = 3.8, linewidth = 0,
             label.r = unit(1.5, "mm"), label.padding = unit(1.2, "mm")))
}

note_plot <- function(text) {
  ggplot() + annotate("text", 0, 0, label = text, size = 3.6, colour = "#303030") +
    theme_void() + coord_cartesian(clip = "off")
}

make_figure <- function(dir, contrasts, labels, fills, note, out_name, bold_centre) {
  files <- file.path(dir, paste0(contrasts, "_DE_results.csv"))
  sets  <- map(files, ~ { d <- read_contrast(.x); d$gene_id[d$sig] })
  # the top-right plot shares the y axis (title and numbers) of the top-left one, as in Figure 3
  ma <- pmap(list(files, labels, on_white(fills), c(TRUE, FALSE, TRUE)), ma_block)
  left <- wrap_plots(
    wrap_plots(ma[[1]], ma[[2]], ncol = 2),
    wrap_plots(plot_spacer(), ma[[3]], plot_spacer(), ncol = 3, widths = c(0.5, 1, 0.5)),
    ncol = 1)
  right <- wrap_plots(venn_plot(sets, fills, labels, bold_centre), note_plot(note),
                      ncol = 1, heights = c(1, 0.08))
  fig <- wrap_plots(left, plot_spacer(), right, ncol = 3, widths = c(1.45, 0.05, 1))
  ggsave(file.path(out_dir, paste0(out_name, ".png")), fig, width = 10, height = 5.6, dpi = 600, bg = "white")
  ggsave(file.path(out_dir, paste0(out_name, ".pdf")), fig, width = 10, height = 5.6, bg = "white")
  sets
}

interaction <- read_csv("results/DE/interaction_effects/significant_interaction_genes.csv",
                        show_col_types = FALSE)[[1]]

# ---------------- temperature contrasts (Tier 1) ----------------
td <- "results/DE/temperature_contrast_additive_model"
tsets <- map(c("15_vs_12", "18_vs_15", "18_vs_12"), ~ {
  d <- read_contrast(file.path(td, paste0(.x, "_DE_results.csv"))); d$gene_id[d$sig] })
centre <- Reduce(intersect, tsets)
note_t <- sprintf("Tier 1 = %s − %s interaction genes = %s",
                  scales::comma(length(centre)), scales::comma(length(intersect(centre, interaction))),
                  scales::comma(length(setdiff(centre, interaction))))
make_figure(td, c("15_vs_12", "18_vs_15", "18_vs_12"),
            labels = c("15 vs 12°C", "18 vs 15°C", "18 vs 12°C"),
            fills  = c("#80b1d3", "#fdb462", "#fccde5"),
            note = note_t, out_name = "supp_fig_additive_temperature", bold_centre = TRUE)

# ---------------- origin contrasts (Tier 2 and Tier 2b) ----------------
od <- "results/DE/origin_contrast_additive_model"
sw <- { d <- read_contrast(file.path(od, "S_vs_W_DE_results.csv")); d$gene_id[d$sig] }
note_o <- sprintf("South vs West (%s) = Tier 2 (%s) + Tier 2b (%s)",
                  scales::comma(length(sw)), scales::comma(length(setdiff(sw, interaction))),
                  scales::comma(length(intersect(sw, interaction))))
make_figure(od, c("H_vs_W", "S_vs_H", "S_vs_W"),
            labels = c("Hybrid vs West", "South vs Hybrid", "South vs West"),
            fills  = c("#5ab4ac", "#F46D43", "#9970ab"),
            note = note_o, out_name = "supp_fig_additive_origin", bold_centre = FALSE)

cat(note_t, "\n", note_o, "\n")
