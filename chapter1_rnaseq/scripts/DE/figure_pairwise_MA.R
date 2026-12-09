# ------------------------------------------------------------------
# Manuscript figures: pairwise differential expression (interaction model)
#
#   fig_pairwise_temperature: temperature contrasts within each origin
#   fig_pairwise_origin:      origin contrasts within each temperature
#
# Each figure has (A) MA plots of the nine contrasts with the number of up- and
# downregulated genes (adjusted P < 0.05), (B) one Venn diagram per row and
# (C) one Venn diagram per column. The temperature figure also has (D) the overlap
# of the full temperature-responsive repertoires of the three origins (genes DE in
# at least one of the origin's temperature contrasts).
#
# Reads the full DESeq2 results written by pairwise_contrast.Rmd
# (results/DE/*_interaction_model/full_results/), which must have been rendered
# first. Run from chapter1_rnaseq/.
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

# ---------------- helpers ----------------
read_contrast <- function(file) {
  read_csv(file, show_col_types = FALSE) %>%
    filter(!is.na(log2FoldChange), baseMean > 0) %>%
    mutate(sig = !is.na(padj) & padj < alpha,
           out = abs(log2FoldChange) > y_limit,
           y   = pmax(pmin(log2FoldChange, y_limit), -y_limit))
}

ma_plot <- function(df, show_x, show_y) {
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
                  labels = if (show_x) scales::label_math(10^.x, format = log10) else NULL,
                  expand = c(0, 0)) +
    scale_y_continuous(limits = c(-y_limit - 0.8, y_limit + 0.8), breaks = c(-10, -5, 0, 5, 10),
                       labels = if (show_y) waiver() else NULL, expand = c(0, 0)) +
    labs(x = NULL, y = NULL) +
    theme_classic(base_size = 9) +
    theme(axis.text = element_text(colour = grey_txt, size = 7.5),
          axis.ticks = element_line(colour = grey_txt, linewidth = 0.3),
          axis.ticks.length = unit(0.7, "mm"),
          axis.line = element_line(linewidth = 0.35),
          plot.margin = margin(2, 3, 2, 3))
}

# three-set Venn diagram drawn with polygons (circles of radius 1)
venn_plot <- function(sets, fills, side_margin = 9, left_margin = side_margin, bottom_margin = 4) {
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
                size = ifelse(nchar(names(n)) == 1, 2.75, 2.5))
  ggplot() +
    geom_polygon(data = circles, aes(x, y, group = set, fill = set),
                 colour = "#808080", linewidth = 0.3, alpha = 0.65) +
    geom_text(data = lab, aes(x, y, label = scales::comma(n), size = size), colour = "#202020") +
    scale_fill_manual(values = setNames(fills, c("a", "b", "c")), guide = "none") +
    scale_size_identity() +
    coord_fixed(xlim = c(-1.58, 1.58), ylim = c(-1.58, 1.38), expand = FALSE) +
    theme_void() +
    theme(plot.margin = margin(4, side_margin, bottom_margin, left_margin))
}

# coloured rounded label (column headers and row labels); label_alpha = 0.65 gives
# the same shading as the Venn circles (alpha 0.65 on white)
label_plot <- function(text, fill, angle = 0, label_alpha = 1) {
  ggplot() +
    geom_label(aes(0, 0, label = text), fill = scales::alpha(fill, label_alpha), colour = "#303030", fontface = "bold",
               size = 3.5, angle = angle, linewidth = 0, label.r = unit(1.5, "mm"),
               label.padding = unit(1.2, "mm")) +
    theme_void() + coord_cartesian(clip = "off")
}

text_plot <- function(text, angle = 0) {
  ggplot() + annotate("text", 0, 0, label = text, angle = angle, size = 3.3, colour = grey_txt) +
    theme_void() + coord_cartesian(clip = "off")
}

blank <- plot_spacer()

# empty cell carrying a panel letter at its top-left corner
tag_cell <- function(letter) {
  ggplot() + theme_void() + labs(tag = letter) +
    theme(plot.tag = element_text(face = "bold", size = 13, colour = "#333333"),
          plot.tag.position = c(0, 1))
}

tag <- function(p, letter) {
  p + labs(tag = letter) +
    theme(plot.tag = element_text(face = "bold", size = 13, colour = "#333333"),
          plot.tag.position = c(0, 1))
}

# ---------------- assemble one figure ----------------
make_figure <- function(files, row_labels, row_fills, col_labels, col_fills, out_name,
                        repertoire = FALSE, label_alpha = 1) {
  # files: 3 x 3 matrix of result files (rows x columns)
  res  <- map(seq_len(9), ~ read_contrast(files[[.x]]))
  sets <- map(res, ~ .x$gene_id[.x$sig])
  idx  <- function(i, j) (i - 1) * 3 + j

  counts <- map2_dfr(res, seq_len(9), ~ tibble(
    row = row_labels[(.y - 1) %/% 3 + 1], column = col_labels[(.y - 1) %% 3 + 1],
    up = sum(.x$sig & .x$log2FoldChange > 0), down = sum(.x$sig & .x$log2FoldChange < 0)))

  ma <- map(seq_len(9), function(k) {
    i <- (k - 1) %/% 3 + 1; j <- (k - 1) %% 3 + 1
    ma_plot(res[[k]], show_x = i == 3, show_y = j == 1)
  })

  venn_rows <- map(1:3, ~ venn_plot(sets[c(idx(.x, 1), idx(.x, 2), idx(.x, 3))], col_fills))
  # with panel D the bottom row is taller (D is height-limited); the extra bottom margin keeps
  # the C Venns at the same size and position
  c_bottom <- if (repertoire) 21 else 4
  venn_cols <- map(1:3, ~ venn_plot(sets[c(idx(1, .x), idx(2, .x), idx(3, .x))], row_fills,
                                    bottom_margin = c_bottom))
  venn_cols[[1]] <- tag(venn_cols[[1]], "C")

  headers <- map2(col_labels, col_fills, ~ label_plot(.x, .y, label_alpha = label_alpha))
  rowlabs <- map2(row_labels, row_fills, ~ label_plot(.x, .y, angle = 90, label_alpha = label_alpha))

  # columns: row label | y title | MA x3 | gap | Venn
  top <- wrap_plots(
    c(list(tag_cell("A"), blank), headers, list(blank, tag_cell("B")),
      list(rowlabs[[1]], blank), ma[1:3], list(blank, venn_rows[[1]]),
      list(rowlabs[[2]], text_plot("log fold change", 90)), ma[4:6], list(blank, venn_rows[[2]]),
      list(rowlabs[[3]], blank), ma[7:9], list(blank, venn_rows[[3]]),
      list(blank, blank, blank, text_plot("mean of normalized counts"), blank, blank, blank)),
    ncol = 7, widths = c(0.12, 0.07, 1, 1, 1, 0.15, 1),
    heights = c(0.12, 1, 1, 1, 0.12)
  )
  # D: overlap of the union of each row's three contrasts (temperature figure only)
  panel_d <- blank
  if (repertoire) {
    rows_union <- map(1:3, ~ Reduce(union, sets[c(idx(.x, 1), idx(.x, 2), idx(.x, 3))]))
    # wrap_elements frees D from patchwork's panel alignment, which otherwise forces all
    # fixed-aspect Venns in the row to the same size
    # (the tag goes on the wrapped cell so that "D" lines up with "C")
    panel_d <- tag(wrap_elements(full = venn_plot(rows_union, row_fills, side_margin = 0, left_margin = 1)), "D")
    write_csv(tibble(region = c("all three origins"), genes = length(Reduce(intersect, rows_union))),
              file.path(out_dir, paste0(out_name, "_repertoire_shared.csv")))
  }
  # bottom row: C Venns under the MA columns, D (if present) right of the gap column
  bottom <- wrap_plots(c(list(blank, blank), venn_cols, list(blank, panel_d)),
                       ncol = 7, widths = c(0.12, 0.07, 1, 1, 1, 0.15, 1))
  # bottom row height for the temperature figure: Venns sit closer to the C/D letters
  # (D is drawn larger because it is wrapped, see above)
  bottom_h <- if (repertoire) 1.02 else 1.2
  fig_h <- 8.7 + (bottom_h - 1.2) * 8.7 / 4.56
  fig <- top / bottom + plot_layout(heights = c(3.36, bottom_h))

  ggsave(file.path(out_dir, paste0(out_name, ".png")), fig, width = 7.2, height = fig_h, dpi = 600, bg = "white")
  write_csv(counts, file.path(out_dir, paste0(out_name, "_counts.csv")))
  print(counts, n = Inf)
}

# ---------------- temperature contrasts within each origin ----------------
td <- "results/DE/temperature_contrast_interaction_model/full_results"
temp_files <- as.list(file.path(td, c(
  "W15_vs_W12.csv", "W18_vs_W15.csv", "W18_vs_W12.csv",
  "H15_vs_H12.csv", "H18_vs_H15.csv", "H18_vs_H12.csv",
  "S15_vs_S12.csv", "S18_vs_S15.csv", "S18_vs_S12.csv")))
make_figure(temp_files,
            row_labels = c("Western", "Hybrid", "Southern"),
            row_fills  = c("#8da0cb", "#66c2a5", "#fc8d62"),
            col_labels = c("15 vs 12°C", "18 vs 15°C", "18 vs 12°C"),
            col_fills  = c("#80b1d3", "#fdb462", "#fccde5"),
            out_name   = "fig_pairwise_temperature",
            repertoire = TRUE,
            label_alpha = 0.65)

# ---------------- origin contrasts within each temperature ----------------
od <- "results/DE/origin_contrast_interaction_model/full_results"
origin_files <- as.list(file.path(od, c(
  "S_vs_W_12.csv", "S_vs_H_12.csv", "H_vs_W_12.csv",
  "S_vs_W_15.csv", "S_vs_H_15.csv", "H_vs_W_15.csv",
  "S_vs_W_18.csv", "S_vs_H_18.csv", "H_vs_W_18.csv")))
make_figure(origin_files,
            row_labels = c("12°C", "15°C", "18°C"),
            row_fills  = c("#4C78A8", "#e6ab02", "#E45756"),
            col_labels = c("South vs West", "South vs Hybrid", "Hybrid vs West"),
            col_fills  = c("#9970ab", "#F46D43", "#5ab4ac"),
            out_name   = "fig_pairwise_origin",
            label_alpha = 0.65)
