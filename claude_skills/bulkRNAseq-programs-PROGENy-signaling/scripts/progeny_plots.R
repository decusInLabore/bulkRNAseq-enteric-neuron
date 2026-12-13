## progeny_plots.R - figures of a PROGENy pathway-activity analysis (skill bulkRNAseq-programs-PROGENy-signaling).
## Pure plotting functions: they take the tables written by progeny_activity.R and return a ggplot or a
## ComplexHeatmap object. Used by the Slurm job (figure files in workdir/<book>/progeny/figures/) and by the book
## chapter (rn_save_plot() into html_local/<book>/report_figures/), so both show the same figure.
## Needs figure_style.R (theme_crick, DE_UP, DE_DOWN, NS_GREY, HEATMAP_DIVERGING, heatmap_samples) to be sourced.
## No fold-change or score cut-off anywhere: significance = padj < padj_cut (BH within each column and method).

suppressPackageStartupMessages({ library(ggplot2) })

PROGENY_PATHWAYS <- c("Androgen", "EGFR", "Estrogen", "Hypoxia", "JAK-STAT", "MAPK", "NFkB", "p53", "PI3K",
                      "TGFb", "TNFa", "Trail", "VEGF", "WNT")

## comparison labels "comp_1 ColPos_vs_ColNeg" in model-table order
prg_comp_labels <- function(comps) setNames(paste(comps, names(comps)), comps)

## Contrast x pathway heatmap of one method's scores; '*' marks padj < padj_cut. comps: named vector
## (names = comparison, values = comparisonID) in model order. Colour scale symmetric around 0.
prg_contrast_heatmap <- function(long, comps, method = "mlm", padj_cut = 0.05, cluster_rows = TRUE) {
  d <- long[long$statistic == method, ]
  sc <- tapply(d$score, list(d$source, d$condition), identity)[, comps, drop = FALSE]
  pa <- tapply(d$padj,  list(d$source, d$condition), identity)[, comps, drop = FALSE]
  colnames(sc) <- colnames(pa) <- prg_comp_labels(comps)[comps]
  lim <- max(abs(sc), na.rm = TRUE)
  ComplexHeatmap::Heatmap(sc, name = paste(method, "score"),
    col = circlize::colorRamp2(c(-lim, 0, lim), HEATMAP_DIVERGING),
    cluster_columns = FALSE, cluster_rows = cluster_rows, border = TRUE,
    rect_gp = grid::gpar(col = "white", lwd = 0.5),
    cell_fun = function(j, i, x, y, w, h, fill) {
      if (is.finite(pa[i, j]) && pa[i, j] < padj_cut) grid::grid.text("*", x, y, vjust = 0.75,
                                                                       gp = grid::gpar(fontsize = 12)) },
    column_names_rot = 90, column_names_gp = grid::gpar(fontsize = 9), row_names_gp = grid::gpar(fontsize = 9),
    heatmap_legend_param = list(direction = "horizontal"))
}

## One comparison: primary-method score per pathway (bars, sorted), coloured by direction when padj < padj_cut,
## grey otherwise; the check method's score as an open diamond on the same axis (both are t-values).
prg_bar <- function(long, comparison_id, comparison_name, primary = "mlm", check = "ulm", padj_cut = 0.05) {
  p <- long[long$statistic == primary & long$condition == comparison_id, ]
  q <- long[long$statistic == check & long$condition == comparison_id, ]
  p$check_score <- q$score[match(p$source, q$source)]
  parts <- strsplit(comparison_name, "_vs_")[[1]]
  hi <- sprintf("higher in %s", parts[1]); lo <- sprintf("lower in %s", parts[1])
  p$class <- factor(ifelse(p$padj < padj_cut, ifelse(p$score > 0, hi, lo), "padj >= cut"),
                    levels = c(hi, lo, "padj >= cut"))
  p$source <- factor(p$source, levels = p$source[order(p$score)])
  cols <- setNames(c(DE_UP, DE_DOWN, NS_GREY), levels(p$class))
  ggplot(p, aes(score, source)) +
    geom_col(aes(fill = class), width = 0.75) +
    geom_point(aes(x = check_score, shape = check), size = 2.2, colour = "black", fill = NA) +
    geom_vline(xintercept = 0, colour = "black", linewidth = 0.4) +
    scale_fill_manual(values = cols, drop = FALSE, name = sprintf("%s, padj < %s", primary, padj_cut),
                      labels = c(hi, lo, sprintf("padj >= %s", padj_cut))) +
    scale_shape_manual(values = setNames(23, check), name = NULL, labels = sprintf("%s score", check)) +
    labs(title = sprintf("%s %s", comparison_id, comparison_name),
         subtitle = sprintf("PROGENy pathway activity, %s (bars) and %s (diamonds); colour: padj < %s",
                            primary, check, padj_cut),
         x = "inferred activity score (t-value)", y = NULL) +
    theme_crick()
}

## Sample x pathway heatmap (house helper, row z per pathway within the samples given).
## wide: pathways x samples (one method's scores); cols: sample_colors() table; samples: subset in design order.
prg_sample_heatmap <- function(wide, cols, samples, method = "mlm", ...) {
  m <- as.matrix(wide[, samples, drop = FALSE])
  heatmap_samples(m, cols, z_rows = TRUE, split_by_group = TRUE,
                  name = sprintf("row z (%s score)", method), cluster_columns = FALSE, ...)
}

## Footprint genes of one pathway in one comparison: PROGENy weight vs DESeq2 Wald statistic.
## Points coloured by the sign of weight x stat (pushes the score up / down); top contributors labelled.
prg_footprint_scatter <- function(fp, comparison_id, comparison_name, pathway, n_labels = 12,
                                  score = NA, padj = NA) {
  d <- fp[fp$comparison == comparison_id & fp$pathway == pathway, ]
  d$effect <- factor(ifelse(d$contribution > 0, "raises score", "lowers score"),
                     levels = c("raises score", "lowers score"))
  lab <- head(d[order(-abs(d$contribution)), ], n_labels)
  ggplot(d, aes(weight, stat, colour = effect)) +
    geom_hline(yintercept = 0, colour = "#666666", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "#666666", linewidth = 0.3) +
    geom_point(size = 1.3, alpha = 0.8) +
    ggrepel::geom_text_repel(data = lab, aes(label = gene), colour = "black", size = 3, max.overlaps = Inf,
                             min.segment.length = 0, segment.size = 0.3) +
    scale_colour_manual(values = c("raises score" = DE_UP, "lowers score" = DE_DOWN), name = "weight x stat") +
    labs(title = sprintf("%s footprint in %s %s", pathway, comparison_id, comparison_name),
         subtitle = sprintf("%d footprint genes in the input; mlm score %.2f, padj %.2g", nrow(d), score, padj),
         x = sprintf("PROGENy weight (%s)", pathway), y = "DESeq2 Wald statistic") +
    theme_crick()
}
