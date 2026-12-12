## knockout_estimate.R - per-sample knockout level of an exon-deletion allele from read coverage
## (skill bulkRNAseq-coverageplot-knockout-efficiency). General: allele and exon numbers come from the settings.
##
## For each sample:
##   exon ratio      R_e = mean coverage over the deleted exons / mean coverage over the retained exons
##   junction ratio  R_j = reads splicing into the first deleted exon / reads of a retained junction
##   KO fraction     1 - R / mean(R of the control (Cre-negative) samples of the same stratum)
## Both ratios are within-sample, so library size and the size factor cancel. The KO fraction is the share of
## the gene's transcripts in the TISSUE that lack the deleted exons; in a cell-type-specific knockout it is a
## lower bound for the recombined fraction in the target cells (transcripts from other cell types dilute it).

suppressPackageStartupMessages({ library(GenomicRanges) })

## exons of one transcript, by exon number
ko_exons <- function(obj, transcript_id, numbers) {
  e <- obj$exons[obj$exons$transcript_id == transcript_id]
  e <- e[as.integer(e$exon_number) %in% numbers]
  if (length(e) != length(numbers)) stop(transcript_id, ": exon(s) ", paste(setdiff(numbers, as.integer(e$exon_number)), collapse = ","), " not found")
  e[order(as.integer(e$exon_number))]
}

## mean per-base coverage (raw fragments per base) over a set of exons, per sample
ko_mean_coverage <- function(obj, exons, samples = names(obj$coverage)) {
  off <- start(obj$locus) - 1; ex <- reduce(exons)
  vapply(samples, function(s) {
    v <- IRanges::Views(obj$coverage[[s]], start = start(ex) - off, end = end(ex) - off)
    sum(IRanges::viewSums(v)) / sum(width(ex))
  }, 0)
}

## reads (fragments) over the intron between exon a and exon b of the transcript
ko_junction <- function(junctions, obj, transcript_id, a, b, samples) {
  e <- ko_exons(obj, transcript_id, c(a, b)); st <- as.character(strand(e))[1]
  i_start <- if (st == "+") end(e)[1] + 1 else end(e)[2] + 1
  i_end   <- if (st == "+") start(e)[2] - 1 else start(e)[1] - 1
  j <- junctions[junctions$gene == obj$symbol & junctions$intron_start == i_start & junctions$intron_end == i_end, ]
  setNames(vapply(samples, function(s) sum(j$count[j$sample == s]), 0), samples)
}

## KO fraction relative to the controls of the same stratum
ko_fraction <- function(ratio, is_control, stratum) {
  ref <- tapply(ratio[is_control], stratum[is_control], mean)
  1 - ratio / ref[as.character(stratum)]
}

## everything for one gene. ko: list(reference_transcript, retained_exons, deleted_exons, junction_retained,
## junction_deleted). design: data.frame with sample.id, control flag column `is_control`, `stratum`.
ko_table <- function(obj, junctions, ko, design) {
  s <- design$sample.id
  ret <- ko_exons(obj, ko$reference_transcript, unlist(ko$retained_exons))
  del <- ko_exons(obj, ko$reference_transcript, unlist(ko$deleted_exons))
  cr <- ko_mean_coverage(obj, ret, s); cd <- ko_mean_coverage(obj, del, s)
  jr <- ko_junction(junctions, obj, ko$reference_transcript, ko$junction_retained[[1]], ko$junction_retained[[2]], s)
  jd <- ko_junction(junctions, obj, ko$reference_transcript, ko$junction_deleted[[1]], ko$junction_deleted[[2]], s)
  d <- data.frame(sample = s, group = design$sample.group, stratum = design$stratum, control = design$is_control,
                  size_factor = obj$size_factors[s],
                  cov_retained = cr, cov_deleted = cd,
                  cov_retained_norm = cr / obj$size_factors[s], cov_deleted_norm = cd / obj$size_factors[s],
                  exon_ratio = cd / cr,
                  junction_retained = jr, junction_deleted = jd, junction_ratio = jd / jr,
                  stringsAsFactors = FALSE, row.names = NULL)
  d$ko_fraction_exon     <- ko_fraction(d$exon_ratio, d$control, d$stratum)
  d$ko_fraction_junction <- ko_fraction(d$junction_ratio, d$control, d$stratum)
  d
}

## negative control: a gene that is not targeted, split into "retained" = first half and "deleted" = second
## half of the exons of its reference transcript (CCDS protein-coding transcript with most exons, unless given)
ko_control_spec <- function(obj, transcript_id = NULL) {
  e <- obj$exons
  if (is.null(transcript_id)) {
    t <- unique(data.frame(id = e$transcript_id, bt = e$transcript_biotype,
                           ccds = grepl("CCDS", vapply(e$tag, paste, "", collapse = ","))))
    n <- table(e$transcript_id); t$n <- as.integer(n[t$id])
    t <- t[order(-(t$bt == "protein_coding"), -t$ccds, -t$n), ]; transcript_id <- t$id[1]
  }
  nx <- sum(e$transcript_id == transcript_id); h <- floor(nx / 2)
  list(reference_transcript = transcript_id, retained_exons = seq_len(h), deleted_exons = (h + 1):nx,
       junction_retained = c(h - 1, h), junction_deleted = c(h, h + 1))
}

## ---- genotype check ---------------------------------------------------------------------------------
## Classify every sample as recombined or not from the data alone, and flag samples whose data contradict the
## genotype label. Two readouts, each split at the geometric midpoint of the medians of the labelled groups:
##   transgene reads (normalised): recombined if above the cut-off
##   exon ratio:                   recombined if below the cut-off
## A sample is flagged only when BOTH readouts agree with each other and disagree with its label; samples
## where the readouts disagree with each other are reported as "ambiguous". Never relabel silently: the
## design labels stay, the chapter shows the estimate both ways and asks the lab to check the records.
ko_genotype_check <- function(d, transgene_col = "egfp_reads_norm", ratio_col = "exon_ratio") {
  gm <- function(a, b) exp((log(a) + log(b)) / 2)
  tg <- pmax(d[[transgene_col]], 0.5)          # floor so log() works for zero counts
  cut_tg <- gm(median(tg[d$control]), median(tg[!d$control]))
  cut_r  <- gm(median(d[[ratio_col]][d$control]), median(d[[ratio_col]][!d$control]))
  rec_tg <- tg > cut_tg; rec_r <- d[[ratio_col]] < cut_r
  d$recombined_by_transgene <- rec_tg; d$recombined_by_exon_ratio <- rec_r
  d$genotype_check <- ifelse(rec_tg != rec_r, "ambiguous",
                      ifelse(rec_tg == !d$control, "consistent", "contradicts label"))
  d$control_by_data <- ifelse(d$genotype_check == "contradicts label", !d$control, d$control)
  attr(d, "cutoffs") <- c(transgene = cut_tg, exon_ratio = cut_r)
  d
}
