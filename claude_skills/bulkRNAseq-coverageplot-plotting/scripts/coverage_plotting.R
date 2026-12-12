## coverage_plotting.R - IGV-style read-coverage figures (skill bulkRNAseq-coverageplot-plotting).
## General: no project values. Input is one <gene>.coverage.rds written by run_coverage_preprocessing.R.
##
## Design (after the lab's wiggleplotr template, re-implemented in ggplot2 + patchwork):
##   * one coverage track per sample group, in the group colour, shared y axis;
##   * replicate agreement is drawn explicitly: at every position the replicate values are sorted, and the band
##     between the k-th and (k+1)-th highest replicate is filled with opacity k/n - dark where all n replicates
##     reach that coverage, light where only one does (the template got this from overlapping alpha 0.5 areas);
##   * the Ensembl transcript track underneath (exon boxes, intron line, "<transcript_name> <ENST> >" labels);
##   * view = "locus" (genomic scale) or "exons" (introns compressed to a fixed width, exons at full scale).

suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(GenomicRanges) })

## ---- coordinates ----------------------------------------------------------------------------------
## exon view: exonic blocks (+ pad) at 1 bp = 1 unit, every intron gap squeezed to `gap` units.
cov_xmap <- function(obj, view = c("locus", "exons"), pad = 30, gap = NULL) {
  view <- match.arg(view); L <- obj$locus
  if (view == "locus") {
    blocks <- data.frame(gstart = start(L), gend = end(L))
    return(list(view = view, blocks = blocks, f = function(x) x, lim = c(start(L), end(L))))
  }
  e <- obj$exons; strand(e) <- "*"
  b <- reduce(e + pad); b <- pintersect(b, GRanges(seqnames(L)[1], ranges(L))[rep(1, length(b))])
  b <- as.data.frame(b)[, c("start", "end")]; names(b) <- c("gstart", "gend")
  if (is.null(gap)) gap <- max(60, round(0.03 * sum(b$gend - b$gstart + 1)))
  w <- b$gend - b$gstart
  b$cstart <- c(0, cumsum(w + gap)[-nrow(b)]); b$cend <- b$cstart + w
  gx <- as.vector(rbind(b$gstart, b$gend)); cx <- as.vector(rbind(b$cstart, b$cend))
  list(view = view, blocks = b, gap = gap, f = stats::approxfun(gx, cx, rule = 2), lim = range(cx))
}

## windows over the shown blocks; ~n windows in total
cov_windows <- function(xm, n = 1500) {
  b <- xm$blocks; tot <- sum(b$gend - b$gstart + 1); w <- max(1, ceiling(tot / n))
  do.call(rbind, lapply(seq_len(nrow(b)), function(i) {
    s <- seq(b$gstart[i], b$gend[i], by = w)
    data.frame(block = i, start = s, end = pmin(s + w - 1, b$gend[i]))
  }))
}

## mean normalised coverage per window (windows x samples); coverage / DESeq2 size factor
cov_window_matrix <- function(obj, samples, win) {
  off <- start(obj$locus) - 1
  m <- vapply(samples, function(s) {
    v <- IRanges::Views(obj$coverage[[s]], start = win$start - off, end = win$end - off)
    IRanges::viewMeans(v) / obj$size_factors[[s]]
  }, numeric(nrow(win)))
  matrix(m, nrow = nrow(win), dimnames = list(NULL, samples))
}

## replicate bands: for group g with n samples, band k spans [v(k+1), v(k)] of the sorted values, alpha = k/n
cov_band_data <- function(mat, win, xm, groups) {
  x <- xm$f((win$start + win$end) / 2)
  out <- list()
  for (g in unique(groups)) {
    s <- names(groups)[groups == g]; n <- length(s)
    srt <- t(apply(mat[, s, drop = FALSE], 1, sort, decreasing = TRUE)); if (n == 1) srt <- t(srt)
    srt <- cbind(srt, 0)
    for (k in seq_len(n))
      out[[length(out) + 1]] <- data.frame(group = g, block = win$block, x = x, ymin = srt[, k + 1], ymax = srt[, k],
                                           k = k, n = n, alpha = k / n)
  }
  d <- do.call(rbind, out); d$group <- factor(d$group, levels = unique(groups)); d
}

## ---- transcript track -----------------------------------------------------------------------------
## transcript order: the reference transcript first (if given), then protein-coding, CCDS, by name.
## (Ensembl GTFs before release ~108 carry no "Ensembl_canonical" tag, so the reference is set explicitly.)
cov_tx_order <- function(ex, reference = NULL) {
  tg <- vapply(ex$tag, paste, "", collapse = ",")
  t <- data.frame(id = ex$transcript_id, name = ex$transcript_name, biotype = ex$transcript_biotype,
                  ccds = grepl("CCDS", tg), canonical = grepl("Ensembl_canonical", tg))
  t <- t[!duplicated(t$id), ]
  t$reference <- if (is.null(reference)) t$canonical else t$id == reference
  t[order(!t$reference, t$biotype != "protein_coding", !t$ccds, t$name), ]
}
cov_tx_track <- function(obj, xm, highlight = NULL, text_size = 2.4, reference = NULL) {
  ex <- obj$exons; to <- cov_tx_order(ex, reference); arrow <- if (as.character(strand(obj$gene)) == "+") ">" else "<"
  to$y <- rev(seq_len(nrow(to)))
  to$y[to$reference] <- to$y[to$reference] + 0.6   # room for the exon numbers under the reference transcript
  e <- as.data.frame(ex); e$y <- to$y[match(e$transcript_id, to$id)]
  e$x0 <- xm$f(e$start); e$x1 <- xm$f(e$end)
  e$pc <- e$transcript_biotype == "protein_coding"
  ln <- do.call(rbind, lapply(split(e, e$transcript_id), function(d) data.frame(y = d$y[1], x0 = min(d$x0), x1 = max(d$x1))))
  lab <- merge(ln, to, by.x = "y", by.y = "y")
  lab$label <- sprintf("%s  %s  %s%s", lab$name, lab$id, arrow, ifelse(lab$reference, "  (reference; exon numbers)", ""))
  rn <- e[e$transcript_id %in% to$id[to$reference], ]
  rn$xm <- (rn$x0 + rn$x1) / 2
  p <- ggplot() +
    geom_segment(data = ln, aes(x = x0, xend = x1, y = y, yend = y), colour = "#4D4D4D", linewidth = 0.3) +
    geom_rect(data = e, aes(xmin = x0, xmax = pmax(x1, x0 + diff(xm$lim) / 1500), ymin = y - ifelse(pc, 0.3, 0.18),
                            ymax = y + ifelse(pc, 0.3, 0.18)), fill = "#333333", colour = NA) +
    geom_text(data = lab, aes(x = x0, y = y + 0.45, label = label), hjust = 0, vjust = 0, size = text_size, colour = "#333333") +
    geom_text(data = rn, aes(x = xm, y = y - 0.42, label = exon_number), vjust = 1, size = text_size * 0.95, colour = "#3264B9") +
    scale_y_continuous(NULL, breaks = NULL, limits = c(0.25, max(to$y) + 0.9), expand = c(0, 0)) +
    theme_crick(9) + theme(panel.grid = element_blank(), axis.ticks.y = element_blank())
  p <- p + cov_highlight_layer(highlight, xm) + cov_x_scale(obj, xm)
  p
}

## ---- shared pieces ---------------------------------------------------------------------------------
## highlight: data.frame(start, end, label) in genomic coordinates
cov_highlight_layer <- function(highlight, xm) {
  if (is.null(highlight) || !nrow(highlight)) return(list())
  h <- highlight; h$x0 <- xm$f(h$start); h$x1 <- xm$f(h$end)
  list(geom_rect(data = h, aes(xmin = x0, xmax = x1), ymin = -Inf, ymax = Inf, inherit.aes = FALSE,
                 fill = "#FAE618", alpha = 0.25, colour = NA))
}
cov_x_scale <- function(obj, xm, label = TRUE) {
  chr <- as.character(seqnames(obj$locus))
  if (xm$view == "locus") {
    return(scale_x_continuous(if (label) sprintf("chr%s position (Mb, GRCm39)", chr) else NULL,
                              labels = function(b) sprintf("%.3f", b / 1e6), expand = c(0.005, 0)))
  }
  b <- xm$blocks; keep <- seq(1, nrow(b), by = max(1, ceiling(nrow(b) / 14)))
  scale_x_continuous(if (label) sprintf("chr%s, exonic regions at full scale; introns compressed to %d bp-units (dotted lines)", chr, xm$gap) else NULL,
                     breaks = b$cstart[keep], labels = sprintf("%.3f", b$gstart[keep] / 1e6), expand = c(0.005, 0))
}
cov_gap_lines <- function(xm) {
  if (xm$view != "exons" || nrow(xm$blocks) < 2) return(list())
  b <- xm$blocks; x <- (b$cend[-nrow(b)] + b$cstart[-1]) / 2
  list(geom_vline(xintercept = x, linetype = "dotted", colour = "#9A9A9A", linewidth = 0.3))
}

## ---- figures ---------------------------------------------------------------------------------------
## group tracks + transcript track. groups: named character (sample -> group), in display order.
## group_cols: named colours. n_win: resolution. Returns a patchwork object.
cov_plot_gene <- function(obj, groups, group_cols, view = c("locus", "exons"), highlight = NULL, n_win = 1500, reference = NULL,
                          title = NULL, subtitle = NULL, ylab = "coverage (fragments per base / DESeq2 size factor)") {
  view <- match.arg(view); xm <- cov_xmap(obj, view); win <- cov_windows(xm, n_win)
  mat <- cov_window_matrix(obj, names(groups), win)
  bd <- cov_band_data(mat, win, xm, groups)
  nlab <- table(factor(groups, levels = unique(groups)))
  levels(bd$group) <- sprintf("%s (n = %d)", levels(bd$group), nlab[levels(bd$group)])
  cols <- setNames(group_cols[unique(groups)], levels(bd$group))
  p1 <- ggplot(bd, aes(x = x, ymin = ymin, ymax = ymax, fill = group, alpha = alpha, group = interaction(k, block))) +
    cov_highlight_layer(highlight, xm) + cov_gap_lines(xm) +
    geom_ribbon(colour = NA, outline.type = "full") +
    scale_alpha_identity() + scale_fill_manual(values = cols, guide = "none") +
    facet_grid(group ~ ., switch = "y") +
    scale_y_continuous(ylab, expand = expansion(mult = c(0, 0.05))) +
    cov_x_scale(obj, xm, label = FALSE) +
    labs(title = title, subtitle = subtitle) +
    theme_crick(9) + theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1),
                           axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.spacing.y = unit(2, "pt"))
  p2 <- cov_tx_track(obj, xm, highlight, reference = reference)
  ntx <- length(unique(obj$exons$transcript_id))
  p1 / p2 + plot_layout(heights = c(4, max(1, 0.32 * ntx)))
}

## one track per sample (exon review); samples ordered by group, coloured by sample colour
cov_plot_samples <- function(obj, groups, sample_cols, view = "exons", highlight = NULL, n_win = 1500, title = NULL, reference = NULL) {
  xm <- cov_xmap(obj, view); win <- cov_windows(xm, n_win)
  mat <- cov_window_matrix(obj, names(groups), win)
  x <- xm$f((win$start + win$end) / 2)
  d <- do.call(rbind, lapply(colnames(mat), function(s) data.frame(sample = s, block = win$block, x = x, y = mat[, s])))
  d$sample <- factor(d$sample, levels = names(groups))
  p1 <- ggplot(d, aes(x = x, ymin = 0, ymax = y, fill = sample, group = block)) +
    cov_highlight_layer(highlight, xm) + cov_gap_lines(xm) +
    geom_ribbon(colour = NA) + scale_fill_manual(values = sample_cols, guide = "none") +
    facet_grid(sample ~ ., switch = "y", scales = "free_y") +
    scale_y_continuous(NULL, n.breaks = 2, expand = expansion(mult = c(0, 0.08))) +
    cov_x_scale(obj, xm, label = FALSE) + labs(title = title) +
    theme_crick(8) + theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1),
                           axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.spacing.y = unit(1, "pt"))
  p2 <- cov_tx_track(obj, xm, highlight, reference = reference)
  ntx <- length(unique(obj$exons$transcript_id))
  p1 / p2 + plot_layout(heights = c(length(groups) * 0.45, max(1, 0.32 * ntx)))
}

## per exon-bin summary for exon review: normalised fragments per bin, group means and KO/control ratios
cov_bin_summary <- function(bin_counts, gene, groups) {
  b <- bin_counts[bin_counts$gene == gene, ]
  b$group <- groups[b$sample]
  agg <- aggregate(normalised ~ bin_id + start + end + width + n_transcripts + group, data = b, FUN = mean)
  w <- reshape(agg, idvar = c("bin_id", "start", "end", "width", "n_transcripts"), timevar = "group", direction = "wide")
  names(w) <- sub("^normalised\\.", "mean_", names(w)); w[order(w$start), ]
}

## ---- gene focus and reference transcript ----------------------------------------------------------------
## Some Ensembl gene records are inflated by one read-through / extended transcript (e.g. a 2.96 Mb
## "protein_coding" model in a ~0.1 Mb gene). cov_focus() drops transcripts whose genomic span exceeds
## max_fold x the median span of the gene's CCDS transcripts (all protein-coding if none has CCDS), then trims
## the locus (+ flank) and the coverage Rle to the remaining transcripts. Dropped ids are kept in obj$dropped_tx
## for the legend. Exon-bin / junction tables are not affected.
cov_focus <- function(obj, max_fold = 3, min_flank = 1000, flank_fraction = 0.05) {
  e <- obj$exons
  tg <- vapply(e$tag, paste, "", collapse = ",")
  sp <- tapply(seq_along(e), e$transcript_id, function(i) max(end(e[i])) - min(start(e[i])) + 1)
  ccds <- unique(e$transcript_id[grepl("CCDS", tg)])
  ref <- if (length(ccds)) ccds else unique(e$transcript_id[e$transcript_biotype == "protein_coding"])
  if (!length(ref)) ref <- names(sp)
  lim <- max_fold * stats::median(sp[ref])
  drop <- names(sp)[sp > lim]
  obj$dropped_tx <- drop
  if (!length(drop)) return(obj)
  keep <- e[!e$transcript_id %in% drop]
  g0 <- range(keep); strand(g0) <- strand(obj$gene)
  fl <- max(min_flank, round(flank_fraction * width(g0)))
  nl <- GRanges(seqnames(g0), IRanges(max(start(obj$locus), start(g0) - fl), min(end(obj$locus), end(g0) + fl)), strand = strand(g0))
  a <- start(nl) - start(obj$locus) + 1; b <- end(nl) - start(obj$locus) + 1
  obj$coverage <- lapply(obj$coverage, function(r) S4Vectors::window(r, a, b))
  obj$exons <- keep; obj$locus <- nl
  obj
}

## reference transcript for exon numbers: given id, else CCDS protein-coding with most exons (then longest)
cov_reference_transcript <- function(obj, given = NULL) {
  if (!is.null(given) && given %in% obj$exons$transcript_id) return(given)
  e <- obj$exons; tg <- vapply(e$tag, paste, "", collapse = ",")
  t <- data.frame(id = e$transcript_id, pc = e$transcript_biotype == "protein_coding", ccds = grepl("CCDS", tg), w = width(e))
  a <- do.call(rbind, lapply(split(t, t$id), function(d) data.frame(id = d$id[1], pc = d$pc[1], ccds = any(d$ccds), n = nrow(d), len = sum(d$w))))
  a <- a[order(-a$pc, -a$ccds, -a$n, -a$len), ]
  a$id[1]
}
