## coverage_chapter.R - the parts every gene chapter of the GSE140291 coverage book shares.
## Needs _common.R, report_helpers.R and R/coverage_plotting.R loaded first.
## A chapter = the genes of coverage_settings.yaml with `chapter: <id>`; for each gene: a gene table,
## exon view / whole-locus view / per-sample view in JS-free drop-downs and per-exon-bin tables.

## genes of one chapter, focused (read-through transcript models dropped) with their reference transcript
chapter_prep <- function(chapter_id) {
  genes <- Filter(function(g) identical(g$chapter, chapter_id), cov_cfg$genes)
  prep <- lapply(genes, function(g) {
    obj <- cov_focus(read_gene_coverage(g$symbol))
    ref <- cov_reference_transcript(obj, g$reference_transcript)
    list(g = g, obj = obj, ref = ref)
  })
  setNames(prep, vapply(genes, `[[`, "", "symbol"))
}

## reads in the locus per group (mean of the replicates, normalised by the size factor)
chapter_gene_table <- function(prep, base, chapter_title) {
  fr <- read_work("fragment_counts.tsv")
  tab <- do.call(rbind, lapply(prep, function(p) {
    o <- p$obj; f <- fr[fr$gene == p$g$symbol, ]
    gm <- tapply(f$n_used_normalised[match(names(groups), f$sample)], factor(groups, levels = sample_groups), mean)
    data.frame(gene = p$g$symbol, role = p$g$role, note = p$g$note,
               locus = sprintf("chr%s:%s-%s (%s)", as.character(seqnames(o$locus)), format(start(o$locus), big.mark = ","),
                               format(end(o$locus), big.mark = ","), as.character(strand(o$gene))),
               transcripts_shown = length(unique(o$exons$transcript_id)),
               transcripts_not_shown = if (length(o$dropped_tx)) paste(o$dropped_tx, collapse = ", ") else "",
               reference_transcript = sprintf("%s (%s)", unique(o$exons$transcript_name[o$exons$transcript_id == p$ref]), p$ref),
               median_reads_per_sample = stats::median(f$n_used),
               median_fraction_gene_strand = round(stats::median(f$fraction_gene_strand), 3),
               t(setNames(round(as.numeric(gm), 1), paste0("mean_norm_reads_", names(gm)))),
               check.names = FALSE)
  }))
  rownames(tab) <- NULL
  rn_table(tab, base, paste0(
    "<b>Genes of this chapter (", chapter_title, ").</b> Role, reason for inclusion, the genomic region shown (GRCm39, ",
    "gene +/- max(1 kb, 5% of the gene length); strand of the gene), the number of Ensembl release-105 transcripts drawn, ",
    "transcripts not drawn because their span is more than three times that of the gene's CCDS transcripts (read-through ",
    "models), the reference transcript whose exon numbers are printed, the median number of ", LIB_UNIT, "s per sample in the ",
    "locus, the median fraction of those on the gene's strand (about 0.5 is expected for an unstranded library), and the ",
    "mean size-factor-normalised ", LIB_UNIT, " count in the locus per group (", grp_txt, "). Locus counts include intronic ",
    "reads (nuclear RNA) and are not the gene-level RSEM counts of the main analysis."))
}

ntx <- function(p) length(unique(p$obj$exons$transcript_id))

legend_core <- function(p, view_txt) {
  o <- p$obj
  sprintf(paste0("<b><i>%s</i> - %s</b> (%s). %s Groups: %s. Coverage = %ss per base divided by the all-sample DESeq2 size ",
                 "factor; shading = number of replicates of the group reaching each level (darkest: all replicates). %s ",
                 "Exon numbers (blue): %s. %s No statistical test is made in this figure (visual inspection).%s"),
          p$g$symbol, view_txt, p$g$role, p$g$note, grp_txt, LIB_UNIT, STRAND_TXT, p$ref, COLOUR_NOTE,
          if (length(o$dropped_tx)) sprintf(" Not drawn (read-through models): %s.", paste(o$dropped_tx, collapse = ", ")) else "")
}

## one drop-down of group figures (view = "exons" or "locus") or of per-sample figures (view = "samples")
chapter_dropdown <- function(prep, view, chapter_id) {
  items <- lapply(prep, function(p) {
    sym <- p$g$symbol
    if (view == "samples") {
      base <- sprintf("%s_%s_per_sample", chapter_id, tolower(sym))
      fig <- cov_plot_samples(p$obj, groups, sample_cols, view = "exons", reference = p$ref,
                              title = sprintf("%s - exons, per sample", sym))
      rn_save_plot(fig, base, width = 12, height = 16 + 0.25 * ntx(p))
      txt <- paste0(sprintf("<b><i>%s</i> - exon view, one track per sample</b>, ordered by group (%s), in the sample colours of the main analysis. ", sym, grp_txt),
                    sprintf("Each track has its own y axis (%ss per base / DESeq2 size factor), so the shape of the coverage can be compared between samples ", LIB_UNIT),
                    sprintf("independently of the expression level. %s Exon numbers: %s. %s", STRAND_TXT, p$ref, COLOUR_NOTE))
      return(list(label = sym, base = base, text = txt))
    }
    base <- sprintf("%s_%s_%s", chapter_id, tolower(sym), view)
    vt <- if (view == "exons") "exons (introns compressed)" else "whole locus"
    fig <- cov_plot_gene(p$obj, groups, group_cols, view = view, reference = p$ref, ylab = YLAB,
                         title = sprintf("%s - %s", sym, vt), subtitle = p$g$note)
    rn_save_plot(fig, base, width = 12, height = 8.5 + 0.25 * ntx(p))
    list(label = sym, base = base, text = legend_core(p, if (view == "exons")
      "exon view: exonic regions (+30 bp) at full scale, every intron compressed to the same gap (dotted lines); tick labels = genomic Mb of the block start"
      else "whole locus at genomic scale"))
  })
  prompt <- switch(view, exons = "Select gene (exon view):", locus = "Select gene (whole locus):", samples = "Select gene (per sample):")
  rn_dropdown_figures(sprintf("%s_%s", chapter_id, view), unname(items), prompt = prompt)
}

## per exon-bin coverage tables (mean normalised reads per bin and group), one per gene
chapter_bin_tables <- function(prep, chapter_id) {
  bc <- read_work("exon_bin_counts.tsv")
  items <- lapply(prep, function(p) {
    sym <- p$g$symbol
    s <- cov_bin_summary(bc, sym, groups)
    keep <- c("bin_id", "start", "end", "width", "n_transcripts", paste0("mean_", sample_groups))
    s <- s[, intersect(keep, names(s))]
    s$transcripts <- bc$transcripts[match(paste(sym, s$bin_id), paste(bc$gene, bc$bin_id))]
    rownames(s) <- NULL
    list(label = sym, df = s, base = sprintf("%s_%s_exon_bins", chapter_id, tolower(sym)), text = paste0(
      sprintf("<b>Exon-bin %s counts of <i>%s</i></b>. Bins are the disjoint pieces of all annotated exons (Ensembl release-105, ", LIB_UNIT, sym),
      "drawn and not drawn transcripts); each bin lists the transcripts containing it. Columns mean_<group> = mean over the replicates of ",
      sprintf("the %ss overlapping the bin with at least one aligned base, divided by the DESeq2 size factor (groups: %s). ", LIB_UNIT, grp_txt),
      "Bin counts depend on bin width; compare a bin between groups, not bins within a group. ", STRAND_TXT))
  })
  rn_dropdown_tables(sprintf("%s_bins", chapter_id), unname(items), prompt = "Select gene (exon bins):")
}
