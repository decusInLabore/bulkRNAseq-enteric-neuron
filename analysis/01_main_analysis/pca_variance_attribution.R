## ---------------------------------------------------------------------------------------------
## Which experimental factor drives which principal component.
##
## Two readings of the same question, both regressing the component SCORES on the design:
##
##   independent  one model per component holding every factor at once, each factor's p-value
##                taken from drop1(F test) - i.e. the variance a factor explains that no other
##                factor could have explained. Confounded factors cancel each other out here.
##
##   dependent    one model per factor per component, fitted on its own. A factor that is
##                confounded with another still lights up, which is what makes this the
##                "dependent-tolerant" view: it answers "is this factor associated with the
##                component at all", not "is it associated over and above the rest".
##
## Read the two together. A factor strong in the dependent panel and absent from the independent
## one is confounded with something else in the design, not independently informative.
## ---------------------------------------------------------------------------------------------

pca_variance_attribution <- function(scores, design, factors, n_components = 10,
                                     score_sample_col = "sample_id",
                                     design_sample_col = "sample.id",
                                     mode = c("independent", "dependent")) {
  mode <- match.arg(mode)
  idx <- match(scores[[score_sample_col]], design[[design_sample_col]])
  if (anyNA(idx)) stop("samples in the PCA scores are missing from the design table")

  D <- design[idx, intersect(factors, names(design)), drop = FALSE]
  ## a factor with one observed level carries no information and would break the fit
  keep <- vapply(D, function(v) length(unique(v[!is.na(v) & v != ""])) > 1, logical(1))
  D <- D[, keep, drop = FALSE]
  if (!ncol(D)) stop("no design factor varies across these samples")
  D[] <- lapply(D, factor)

  pcs <- intersect(sprintf("PC%d", seq_len(n_components)), names(scores))
  out <- expand.grid(PC = pcs, factor = names(D), stringsAsFactors = FALSE)
  out$p <- NA_real_

  for (pc in pcs) {
    y <- scores[[pc]]
    if (mode == "independent") {
      fit <- stats::lm(y ~ ., data = D)
      dr  <- stats::drop1(fit, test = "F")
      for (f in names(D)) if (f %in% rownames(dr))
        out$p[out$PC == pc & out$factor == f] <- dr[f, "Pr(>F)"]
    } else {
      for (f in names(D)) {
        fit <- stats::lm(y ~ D[[f]])
        fs  <- summary(fit)$fstatistic
        ## overall F test of the one-factor model, so multi-level factors are handled
        if (!is.null(fs))
          out$p[out$PC == pc & out$factor == f] <-
            stats::pf(fs[1L], fs[2L], fs[3L], lower.tail = FALSE)
      }
    }
  }
  out$neg_log10_p <- -log10(pmax(out$p, .Machine$double.xmin))
  out$component   <- as.integer(sub("PC", "", out$PC))
  out$mode        <- mode
  out[order(out$component, out$factor), c("mode", "PC", "component", "factor", "p", "neg_log10_p")]
}

## Raster of the result, styled as in the reference reports: a continuous grey-to-red fill on
## -log10(p), square cells (coord_fixed), the component number on the x axis and the design factor
## on the y axis. The frame and the title treatment come from the project theme_crick(), so the
## panel sits beside the other figures of the book; the fill constants live here rather than in a
## chapter, which keeps hex values out of the report source.
VAR_TILE_LOW  <- "#E5E5E5"          # reference uses grey90

plot_variance_attribution <- function(att, title, subtitle = NULL) {
  att$component <- as.integer(att$component)
  ggplot2::ggplot(att, ggplot2::aes(component, factor, fill = neg_log10_p)) +
    ggplot2::geom_raster() +
    ggplot2::scale_fill_gradient(low = VAR_TILE_LOW, high = DE_UP,
                                 name = expression(-log[10] ~ italic(p)), na.value = "white") +
    ggplot2::scale_x_continuous(breaks = sort(unique(att$component)),
                                labels = sort(unique(att$component)), expand = c(0, 0)) +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    ggplot2::coord_fixed() +
    ggplot2::labs(title = title, subtitle = subtitle, x = "principal component", y = NULL) +
    theme_crick() +
    ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
                   axis.text = ggplot2::element_text(size = 8))
}
