## tf_activity_helpers.R - transcription-factor activity from signed regulons (CollecTRI primary, DoRothEA A-C
## robustness check) with decoupleR on bulk RNA-seq results (skill bulkRNAseq-programs-CollecTRI-DoRothEA).
## Builds on decoupler_helpers.R (dcp_* functions of bulkRNAseq-programs-decoupler); source that first.
##
##   1. regulons   - tf_is_uniprot(), tf_read_uniprot_map(), tf_translate_uniprot(), tf_prepare_regulon()
##   2. annotate   - tf_annotate_long() (resource, level, comparison label, significance, direction)
##   3. robustness - tf_agreement() (CollecTRI vs DoRothEA per input column)
##   4. own mRNA   - tf_read_de(), tf_own_expression() (contrast level), tf_own_expression_samples() (sample level)
##   5. targets    - tf_target_table() (regulon targets of one TF in one comparison: mor, Wald stat, ...)
##   6. figures    - tf_barplot(), tf_contrast_heatmap(), tf_sample_heatmap(), tf_target_scatter(), tf_resource_scatter()
##   7. links      - tf_gene_url()
##
## Nothing here hard-codes a project, a path, an organism or a threshold; callers pass them in.

suppressPackageStartupMessages({ library(dplyr) })
if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a) || (length(a) == 1 && is.na(a))) b else a

## ---- 1. regulons -----------------------------------------------------------------------------------------

## UniProt accession pattern (UniProt documentation), optional isoform suffix
.TF_UNIPROT_RE <- "^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})(-[0-9]+)?$"

#' TRUE for identifiers that look like UniProt accessions and are NOT a gene symbol of the annotation
#' (a symbol that happens to match the pattern stays a symbol).
tf_is_uniprot <- function(x, annotation_symbols = character()) {
  grepl(.TF_UNIPROT_RE, x) & !(x %in% annotation_symbols)
}

#' Ensembl UniProt cross-reference table (<release>.uniprot.tsv.gz of the SAME Ensembl release as the counts)
#' -> one row per accession: gene_name (if unique), n_gene_names, status mapped / ambiguous / no_symbol.
#' annotation: data.frame(gene_id, gene_name) of the counts (Ensembl gene ids; a version suffix is removed).
tf_read_uniprot_map <- function(file, annotation) {
  x <- data.table::fread(file, sep = "\t", select = c("gene_stable_id", "xref", "db_name"), showProgress = FALSE)
  x <- as.data.frame(x[grepl("^Uniprot", x$db_name), ])
  x$accession <- sub("[-.][0-9]+$", "", x$xref)
  annotation$gene_id <- sub("\\.[0-9]+$", "", annotation$gene_id)
  x$gene_name <- annotation$gene_name[match(x$gene_stable_id, annotation$gene_id)]
  x <- unique(x[, c("accession", "gene_stable_id", "gene_name", "db_name")])
  x %>% group_by(accession) %>%
    summarise(db_name = paste(sort(unique(db_name)), collapse = ";"),
              gene_ids = paste(sort(unique(gene_stable_id)), collapse = ";"),
              n_gene_names = n_distinct(gene_name[!is.na(gene_name) & nzchar(gene_name)]),
              gene_name = if (n_gene_names == 1) unique(gene_name[!is.na(gene_name) & nzchar(gene_name)]) else NA_character_,
              .groups = "drop") %>%
    mutate(status = ifelse(n_gene_names == 1, "mapped", ifelse(n_gene_names > 1, "ambiguous", "no_symbol"))) %>%
    as.data.frame()
}

#' Translate UniProt accessions in the source and target columns of a raw regulon into gene symbols with the
#' Ensembl map (unique mappings only). Edges whose source or target is still an accession afterwards
#' (ambiguous / not in the release) are dropped - they cannot be matched to the gene universe or named.
#' Returns list(d = translated table, log = one-row data.frame, translations = per accession and column).
tf_translate_uniprot <- function(d, map, annotation_symbols) {
  tr <- list(); n_edges0 <- nrow(d)
  for (col in c("source", "target")) {
    acc <- tf_is_uniprot(d[[col]], annotation_symbols)
    u <- unique(d[[col]][acc])
    hit <- map[match(sub("-[0-9]+$", "", u), map$accession), ]
    st <- ifelse(is.na(hit$status), "not_in_release", hit$status)
    tr[[col]] <- data.frame(column = rep(col, length(u)), accession = u, status = st, gene_name = hit$gene_name,
                            n_edges = as.integer(table(d[[col]][acc])[u]), stringsAsFactors = FALSE)
    ok <- u[st == "mapped"]
    j <- which(acc & d[[col]] %in% ok)
    d[[col]][j] <- hit$gene_name[match(d[[col]][j], u)]
  }
  still <- tf_is_uniprot(d$source, annotation_symbols) | tf_is_uniprot(d$target, annotation_symbols)
  trs <- do.call(rbind, tr); rownames(trs) <- NULL
  cnt <- function(col, s) sum(trs$column == col & trs$status %in% s)
  log <- data.frame(edges_in = n_edges0,
                    source_accessions = sum(trs$column == "source"), source_mapped = cnt("source", "mapped"),
                    source_ambiguous = cnt("source", "ambiguous"),
                    source_unmapped = cnt("source", c("no_symbol", "not_in_release")),
                    target_accessions = sum(trs$column == "target"), target_mapped = cnt("target", "mapped"),
                    target_ambiguous = cnt("target", "ambiguous"),
                    target_unmapped = cnt("target", c("no_symbol", "not_in_release")),
                    edges_translated = sum(trs$n_edges[trs$status == "mapped"]),
                    edges_dropped_unmapped = sum(still), edges_out = sum(!still))
  list(d = d[!still, , drop = FALSE], log = log, translations = trs)
}

#' Raw cached regulon -> cleaned decoupleR network (source, target, mor, likelihood).
#' Accession translation first (if a map is given), then dcp_clean_network() (missing values, duplicated
#' pairs collapsed, sign conflicts dropped - the translation can create new duplicates, so the order matters).
tf_prepare_regulon <- function(raw, map = NULL, annotation_symbols = character(), weight_col = "mor") {
  tl <- NULL
  if (!is.null(map)) { tl <- tf_translate_uniprot(raw, map, annotation_symbols); raw <- tl$d }
  cl <- dcp_clean_network(raw, weight_col)
  list(net = cl$net, clean_log = cl$log, translate_log = tl$log, translations = tl$translations)
}

## ---- 2. annotate ------------------------------------------------------------------------------------------

#' Add resource, level, comparison label, significance and direction to a dcp_run() long table.
tf_annotate_long <- function(long, resource, level, labels = NULL, padj_cut = 0.05) {
  long$resource <- resource; long$level <- level
  long$label <- if (is.null(labels)) long$condition else unname(labels[long$condition])
  long$significant <- !is.na(long$padj) & long$padj < padj_cut
  long$direction <- ifelse(!long$significant, "n.s.", ifelse(long$score > 0, "higher", "lower"))
  long
}

## ---- 3. robustness ----------------------------------------------------------------------------------------

#' CollecTRI (a) vs DoRothEA (b) per input column (comparison or sample) on the TFs scored by both:
#' Spearman correlation of scores, sign agreement, and concordance of the significant calls.
tf_merge_resources <- function(a, b, cc, statistic = "ulm") {
  a <- a[a$statistic == statistic & a$condition == cc, c("source", "score", "padj")]
  b <- b[b$statistic == statistic & b$condition == cc, c("source", "score", "padj")]
  merge(a, b, by = "source", suffixes = c("_a", "_b"))
}
tf_agreement <- function(a, b, padj_cut = 0.05, statistic = "ulm") {
  do.call(rbind, lapply(unique(a$condition), function(cc) {
    m <- tf_merge_resources(a, b, cc, statistic)
    sa <- m$padj_a < padj_cut; sb <- m$padj_b < padj_cut; same <- sign(m$score_a) == sign(m$score_b)
    ct <- if (nrow(m) >= 3) suppressWarnings(stats::cor.test(m$score_a, m$score_b, method = "spearman", exact = FALSE)) else NULL
    data.frame(condition = cc, n_shared_tfs = nrow(m),
               spearman_rho = if (is.null(ct)) NA_real_ else unname(ct$estimate),
               spearman_p = if (is.null(ct)) NA_real_ else ct$p.value,
               frac_same_sign = mean(same),
               n_sig_collectri_shared = sum(sa), n_sig_dorothea_shared = sum(sb),
               both_sig_same_direction = sum(sa & sb & same), both_sig_opposite = sum(sa & sb & !same),
               sig_collectri_only = sum(sa & !sb), sig_dorothea_only = sum(sb & !sa),
               frac_collectri_sig_confirmed = if (sum(sa)) sum(sa & sb & same) / sum(sa) else NA_real_,
               stringsAsFactors = FALSE)
  }))
}

## ---- 4. own mRNA of the TF ----------------------------------------------------------------------------------

#' DE tables of the comparisons, one row per symbol (highest baseMean kept, as in dcp_stat_matrix()).
tf_read_de <- function(dge_dir, project_id, comparison_ids) {
  setNames(lapply(comparison_ids, function(cid) {
    de <- utils::read.delim(file.path(dge_dir, sprintf("%s.%s.dge.tsv", project_id, cid)), stringsAsFactors = FALSE,
                            quote = "", na.strings = c("", "NA"))
    de <- de[!is.na(de$gene_name) & nzchar(de$gene_name) & is.finite(de$stat), ]
    de <- de[order(de$gene_name, -de$baseMean), ]
    de[!duplicated(de$gene_name), ]
  }), comparison_ids)
}

#' Own-mRNA check of every scored TF in every comparison. Inferred activity is NOT the TF's expression; this
#' table says, per TF and comparison, whether the TF gene is in the annotation, expressed (tested in the DE fit)
#' and how its own mRNA changed, and flags significant TF scores whose TF gene is not expressed or whose own mRNA
#' changed significantly in the opposite direction (possible - feedback, post-translational control, a
#' paralogue sharing targets - but worth a look before a TF is named in the text).
tf_own_expression <- function(long, de_list, annotation_symbols, padj_cut = 0.05) {
  do.call(rbind, lapply(names(de_list), function(cid) {
    l <- long[long$condition == cid, ]; de <- de_list[[cid]]
    i <- match(l$source, de$gene_name)
    own_sig <- !is.na(i) & !is.na(de$padj[i]) & de$padj[i] < padj_cut
    own_dir <- ifelse(is.na(i), NA_character_, ifelse(!own_sig, "n.s.", ifelse(de$log2FC[i] > 0, "up", "down")))
    expr <- ifelse(!(l$source %in% annotation_symbols), "not a gene symbol (complex / name)",
                   ifelse(is.na(i), "not expressed (not in DE fit)", "expressed"))
    conc <- ifelse(!l$significant | is.na(own_dir) | own_dir == "n.s.", NA_character_,
                   ifelse((l$score > 0) == (own_dir == "up"), "same", "opposite"))
    data.frame(condition = cid, source = l$source, score = l$score, padj = l$padj, significant = l$significant,
               tf_expression = expr, tf_baseMean = de$baseMean[i], tf_log2FC = de$log2FC[i], tf_stat = de$stat[i],
               tf_padj = de$padj[i], tf_own_change = own_dir, activity_vs_own_mRNA = conc,
               flag_not_expressed = l$significant & expr != "expressed",
               flag_opposite_own_change = !is.na(conc) & conc == "opposite", stringsAsFactors = FALSE)
  }))
}

#' Sample level: Spearman correlation across samples between the TF's sample scores and its own gene-centred
#' VST (BH over TFs). A strong positive rho: activity and own mRNA track together; none / negative: the
#' footprint is not explained by the TF's own transcript level.
tf_own_expression_samples <- function(score_wide, vst_centred) {
  s <- colnames(score_wide)
  out <- data.frame(source = rownames(score_wide), tf_expressed = rownames(score_wide) %in% rownames(vst_centred),
                    spearman_rho_score_vs_own_vst = NA_real_, spearman_p = NA_real_, stringsAsFactors = FALSE)
  for (k in which(out$tf_expressed)) {
    tf <- out$source[k]
    ct <- suppressWarnings(stats::cor.test(score_wide[tf, s], vst_centred[tf, s], method = "spearman", exact = FALSE))
    out$spearman_rho_score_vs_own_vst[k] <- unname(ct$estimate); out$spearman_p[k] <- ct$p.value
  }
  out$spearman_padj <- stats::p.adjust(out$spearman_p, "BH")
  out
}

## ---- 5. targets ----------------------------------------------------------------------------------------------

#' Regulon targets of TF `tf` among the tested genes of comparison `cid`: mode of regulation (mor), DE statistics
#' and the contribution mor x stat (positive = the target moves as an active TF predicts).
tf_target_table <- function(net, de_list, tf, cid) {
  n <- net[net$source == tf, c("target", "mor")]; de <- de_list[[cid]]
  n <- n[n$target %in% de$gene_name, , drop = FALSE]
  if (!nrow(n)) return(NULL)
  i <- match(n$target, de$gene_name)
  data.frame(source = tf, condition = cid, target = n$target, mor = n$mor, baseMean = de$baseMean[i],
             log2FC = de$log2FC[i], stat = de$stat[i], pvalue = de$pvalue[i], padj = de$padj[i],
             contribution = n$mor * de$stat[i], stringsAsFactors = FALSE)
}

## ---- 6. figures ----------------------------------------------------------------------------------------------
## Colours: DE_UP / DE_DOWN / NS_GREY / HEATMAP_DIVERGING, theme_crick() and heatmap_samples() from the house
## figure_style.R (general-figure-and-sample-styles-skill); source it before these functions are called.

.tf_cols <- function() c(higher = if (exists("DE_UP")) DE_UP else "#B2182B",
                        lower = if (exists("DE_DOWN")) DE_DOWN else "#2166AC",
                        `n.s.` = if (exists("NS_GREY")) NS_GREY else "#BDBDBD")

#' Top-n TFs of one comparison by |score| (ulm), coloured by direction where padj < cut, grey otherwise.
tf_barplot <- function(long_one, n = 25, title = "", subtitle = NULL, padj_cut = 0.05, num = "A", ref = "B") {
  d <- long_one[order(-abs(long_one$score)), ][seq_len(min(n, nrow(long_one))), ]
  d$source <- factor(d$source, levels = d$source[order(d$score)])
  d$direction <- factor(d$direction, levels = c("higher", "lower", "n.s."))
  labs <- c(higher = sprintf("higher in %s", num), lower = sprintf("lower in %s", num), `n.s.` = "n.s.")
  ggplot2::ggplot(d, ggplot2::aes(score, source, fill = direction)) + ggplot2::geom_col(width = 0.75) +
    ggplot2::geom_vline(xintercept = 0, colour = "black", linewidth = 0.3) +
    ggplot2::scale_fill_manual(values = .tf_cols(), labels = labs, name = NULL, drop = FALSE,
                               guide = ggplot2::guide_legend(override.aes = list(fill = unname(.tf_cols())))) +
    ggplot2::labs(title = title, subtitle = subtitle %||% sprintf("top %d TFs by |score|; colour: padj < %s", n, padj_cut),
                  x = sprintf("inferred TF activity score (%s vs %s)", num, ref), y = NULL) +
    theme_crick() + ggplot2::theme(axis.text.y = ggplot2::element_text(size = 8))
}

#' Comparisons x TFs heatmap of scores (rows = TFs, clustered; columns = comparisons in model order),
#' '*' marks padj < cut. Colour scale symmetric around 0, capped at the 99th percentile of |score|.
tf_contrast_heatmap <- function(score, padj, padj_cut = 0.05, name = "TF score", column_labels = NULL, ...) {
  lim <- unname(stats::quantile(abs(score), 0.99, na.rm = TRUE))
  fs <- if (nrow(score) > 150) 4 else if (nrow(score) > 80) 5.5 else 7
  m <- score; m[is.na(m)] <- 0
  ComplexHeatmap::Heatmap(m, name = name, col = circlize::colorRamp2(c(-lim, 0, lim), HEATMAP_DIVERGING),
    cluster_columns = FALSE, column_labels = column_labels %||% colnames(m), border = TRUE,
    rect_gp = grid::gpar(col = NA), row_names_gp = grid::gpar(fontsize = fs), column_names_gp = grid::gpar(fontsize = 8),
    cell_fun = function(j, i, x, y, w, h, fill) if (!is.na(padj[i, j]) && padj[i, j] < padj_cut)
      grid::grid.text("*", x, y, vjust = 0.75, gp = grid::gpar(fontsize = fs + 1)),
    heatmap_legend_param = list(direction = "horizontal"), ...)
}

#' Sample heatmap of TF scores (rows z-scored within the samples given - own z-scaling and clustering per subset).
tf_sample_heatmap <- function(score_wide, tfs, samples, colour_df, name = "row z (TF score)", ...) {
  ## heatmap_samples() sets row_names_gp itself (fontsize 8) - do not pass it again
  heatmap_samples(score_wide[tfs, samples, drop = FALSE], colour_df, z_rows = TRUE, name = name, ...)
}

#' Regulon view of one TF in one comparison - what ulm fits. y: Wald statistic; x: weight in the ulm model:
#' repressed targets (mor -1, jittered), all non-target genes of the comparison (weight 0, violin + box; pass
#' `background` = their statistics), activated targets (mor +1, jittered). The line is the least-squares fit of
#' stat on weight over ALL genes (= the ulm model; its slope's t-value is the ulm score). Without `background` only the
#' targets are drawn and no line is fitted (a target-only line is NOT the ulm fit: a regulon whose activated AND
#' repressed targets are both lower than the background still gets a negative ulm score).
#' Targets coloured by their own padj < cut and direction; top targets by |mor x stat| labelled.
tf_target_scatter <- function(tt, background = NULL, title = "", subtitle = NULL, padj_cut = 0.05, n_labels = 10) {
  tt$dir <- factor(ifelse(!is.na(tt$padj) & tt$padj < padj_cut, ifelse(tt$stat > 0, "higher", "lower"), "n.s."),
                   levels = c("higher", "lower", "n.s."))
  set.seed(1); tt$xj <- tt$mor + stats::runif(nrow(tt), -0.25, 0.25)
  lab <- utils::head(tt[order(-abs(tt$contribution)), ], n_labels)
  p <- ggplot2::ggplot(tt, ggplot2::aes(xj, stat)) + ggplot2::geom_hline(yintercept = 0, colour = "black", linewidth = 0.3)
  if (!is.null(background)) {
    bg <- data.frame(x = 0, stat = background[is.finite(background)])
    fit <- stats::lm(stat ~ w, data.frame(w = c(tt$mor, rep(0, nrow(bg))), stat = c(tt$stat, bg$stat)))
    cf <- stats::coef(fit)
    p <- p + ggplot2::geom_violin(data = bg, ggplot2::aes(x, stat), inherit.aes = FALSE, width = 0.5, fill = "#EBEBEB",
                                  colour = "#9E9E9E", linewidth = 0.3, scale = "width") +
      ggplot2::geom_boxplot(data = bg, ggplot2::aes(x, stat), inherit.aes = FALSE, width = 0.12, outlier.shape = NA,
                            colour = "#616161", fill = NA, linewidth = 0.3) +
      ggplot2::annotate("segment", x = -1, xend = 1, y = cf[1] - cf[2], yend = cf[1] + cf[2], colour = "#333333", linewidth = 0.7)
  }
  p + ggplot2::geom_point(ggplot2::aes(colour = dir), size = 1.6, alpha = 0.85) +
    ggrepel::geom_text_repel(data = lab, ggplot2::aes(label = target), size = 3, max.overlaps = Inf,
                             min.segment.length = 0, segment.size = 0.3) +
    ggplot2::scale_colour_manual(values = .tf_cols(), name = sprintf("target padj < %s", padj_cut), drop = FALSE) +
    ggplot2::scale_x_continuous(breaks = c(-1, 0, 1), labels = c("repressed\ntargets (-1)", "non-targets\n(0)", "activated\ntargets (+1)"),
                                limits = c(-1.5, 1.5)) +
    ggplot2::labs(title = title, subtitle = subtitle, x = NULL, y = "DESeq2 Wald statistic") + theme_crick()
}

#' CollecTRI vs DoRothEA scores of the shared TFs in one input column (m from tf_merge_resources()).
tf_resource_scatter <- function(m, title = "", subtitle = NULL, padj_cut = 0.05, n_labels = 12) {
  sa <- m$padj_a < padj_cut; sb <- m$padj_b < padj_cut; same <- sign(m$score_a) == sign(m$score_b)
  m$call <- factor(ifelse(sa & sb & same, "both, same direction", ifelse(sa & sb, "both, opposite",
                   ifelse(sa, "CollecTRI only", ifelse(sb, "DoRothEA only", "neither")))),
                   levels = c("both, same direction", "both, opposite", "CollecTRI only", "DoRothEA only", "neither"))
  cols <- c(`both, same direction` = "#3264B9", `both, opposite` = "#E7298A", `CollecTRI only` = "#D95F02",
            `DoRothEA only` = "#1B9E77", neither = "#BDBDBD")
  lab <- utils::head(m[order(-(abs(m$score_a) + abs(m$score_b))), ], n_labels)
  ggplot2::ggplot(m, ggplot2::aes(score_a, score_b, colour = call)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.3) +
    ggplot2::geom_point(size = 1.6, alpha = 0.85) +
    ggrepel::geom_text_repel(data = lab, ggplot2::aes(label = source), size = 3, colour = "black", max.overlaps = Inf,
                             min.segment.length = 0, segment.size = 0.3) +
    ggplot2::scale_colour_manual(values = cols, name = sprintf("padj < %s", padj_cut), drop = FALSE) +
    ggplot2::labs(title = title, subtitle = subtitle, x = "CollecTRI score (ulm)", y = "DoRothEA A-C score (ulm)") +
    theme_crick()
}

## ---- 7. links ----------------------------------------------------------------------------------------------

#' bioLOGIC gene view of a TF gene (NA for sources that are not a gene symbol of the annotation, e.g. complexes).
tf_gene_url <- function(symbol, viewer, viewer_name, annotation_symbols) {
  enc <- vapply(symbol, utils::URLencode, "", reserved = TRUE, USE.NAMES = FALSE)
  ifelse(symbol %in% annotation_symbols, sprintf("%s/%s/gene-view?gene=%s", viewer, viewer_name, enc), NA_character_)
}
