## coverage_functions.R - size-factor normalised read coverage from bulk RNA-seq BAMs
## (skill bulkRNAseq-coverageplot-preprocessing). General: no project values in here.
##
## Paired-end libraries: the unit of counting is the FRAGMENT (read pair); the aligned blocks of both mates
## are merged (reduce), so a base covered by both mates counts once; the gene strand is selected with
## strandMode (1 forward-stranded, 2 reverse-stranded).
## Single-end libraries (GSE140291 adaptation): the unit is the aligned READ; for an UNSTRANDED library no
## strand filter is applied (reads from both strands are counted). Introns (CIGAR N) are never covered.
## Coverage, exon-bin counts and junction counts are raw here and divided by the DESeq2 size factor downstream.

suppressPackageStartupMessages({
  library(GenomicRanges); library(GenomicAlignments); library(Rsamtools); library(rtracklayer)
  library(data.table)
})

## ---- size factors -----------------------------------------------------------------------------
## (a) recovered from the main analysis: DESeq2 normalised counts = raw / size factor, so
##     sf = median over expressed genes (raw >= 10) of raw / normalised.
cov_size_factors <- function(raw_file, norm_file, samples) {
  raw  <- data.table::fread(raw_file,  data.table = FALSE)
  nrm  <- data.table::fread(norm_file, data.table = FALSE)
  raw  <- raw[match(nrm$gene_id, raw$gene_id), ]
  stopifnot(all(samples %in% colnames(raw)), all(samples %in% colnames(nrm)))
  sf <- vapply(samples, function(s) {
    r <- as.numeric(raw[[s]]); n <- as.numeric(nrm[[s]])
    ok <- is.finite(r) & is.finite(n) & n > 0 & r >= 10
    stats::median(r[ok] / n[ok])
  }, numeric(1))
  data.frame(sample = samples, size_factor = unname(sf), source = "recovered from main-analysis normalised counts",
             stringsAsFactors = FALSE)
}

## (b) computed here: DESeq2::estimateSizeFactors (median of ratios) on the rounded raw counts of all samples.
cov_size_factors_deseq2 <- function(raw_file, design, samples, group_col = "sample.group") {
  raw <- data.table::fread(raw_file, data.table = FALSE)
  stopifnot(all(samples %in% colnames(raw)))
  m <- round(as.matrix(raw[, samples]))
  storage.mode(m) <- "integer"
  rownames(m) <- raw$gene_id
  cd <- data.frame(condition = factor(design[[group_col]][match(samples, design$sample.id)]), row.names = samples)
  dds <- DESeq2::DESeqDataSetFromMatrix(m, cd, design = ~ condition)
  dds <- DESeq2::estimateSizeFactors(dds)
  data.frame(sample = samples, size_factor = unname(DESeq2::sizeFactors(dds)[samples]),
             source = sprintf("DESeq2 %s estimateSizeFactors (median of ratios), rounded counts, all %d samples, design ~ condition (%s)",
                              as.character(utils::packageVersion("DESeq2")), length(samples), group_col),
             stringsAsFactors = FALSE)
}

## ---- gene models ------------------------------------------------------------------------------
## Exons of every transcript of the requested genes, read from the GTF (grep first: the full GTF is large).
cov_gene_models <- function(gtf, symbols) {
  pat <- sprintf('gene_name "(%s)";', paste(symbols, collapse = "|"))
  tmp <- tempfile(fileext = ".gtf")
  system2("grep", c("-E", shQuote(pat), shQuote(gtf)), stdout = tmp)
  g <- rtracklayer::import(tmp, format = "gtf"); unlink(tmp)
  g <- g[g$gene_name %in% symbols]
  genes <- g[g$type == "gene"]
  ex <- g[g$type == "exon"]
  keep <- intersect(c("gene_id", "gene_name", "gene_biotype", "transcript_id", "transcript_name",
                      "transcript_biotype", "exon_number", "exon_id", "tag"), colnames(mcols(ex)))
  mcols(ex) <- mcols(ex)[, keep]
  list(genes = genes, exons = ex)
}

## locus = gene +/- flank
cov_locus <- function(gene_gr, min_bp = 1000, fraction = 0.05) {
  fl <- max(min_bp, round(fraction * width(gene_gr)))
  GRanges(seqnames(gene_gr), IRanges(max(1, start(gene_gr) - fl), end(gene_gr) + fl), strand = strand(gene_gr))
}

## exon bins: disjoint pieces of all annotated exons, each labelled with the transcripts that contain it
cov_exon_bins <- function(exons) {
  e <- exons; strand(e) <- "*"
  bins <- disjoin(e)
  hits <- findOverlaps(bins, e, type = "within")
  tx <- tapply(e$transcript_id[subjectHits(hits)], queryHits(hits), function(x) paste(sort(unique(x)), collapse = ","))
  bins$transcripts <- NA_character_; bins$transcripts[as.integer(names(tx))] <- tx
  bins$n_transcripts <- lengths(strsplit(bins$transcripts, ","))
  bins$n_transcripts_gene <- length(unique(e$transcript_id))
  bins$bin_id <- sprintf("bin%02d", seq_along(bins))
  bins
}

## ---- reads / fragments ------------------------------------------------------------------------
## Paired-end: read pairs in the locus on the gene strand (strand_mode 2: reverse-stranded, read 1 antisense).
## Single-end: aligned reads in the locus; unstranded -> no strand filter (n_used = all reads), the number of
## reads on the gene strand is still reported (about 0.5 of the locus reads expected for an unstranded library).
cov_read_fragments <- function(bam, locus, gene_strand, strand_mode = 2L, paired = TRUE, stranded = TRUE) {
  loc <- locus; strand(loc) <- "*"
  if (paired) {
    flag <- Rsamtools::scanBamFlag(isPaired = TRUE, isProperPair = TRUE, isUnmappedQuery = FALSE,
                                   hasUnmappedMate = FALSE, isSecondaryAlignment = FALSE,
                                   isNotPassingQualityControls = FALSE, isSupplementaryAlignment = FALSE)
    gp <- GenomicAlignments::readGAlignmentPairs(bam, param = Rsamtools::ScanBamParam(which = loc, flag = flag),
                                                 strandMode = strand_mode)
  } else {
    flag <- Rsamtools::scanBamFlag(isUnmappedQuery = FALSE, isSecondaryAlignment = FALSE,
                                   isNotPassingQualityControls = FALSE, isSupplementaryAlignment = FALSE)
    gp <- GenomicAlignments::readGAlignments(bam, param = Rsamtools::ScanBamParam(which = loc, flag = flag))
  }
  n_all <- length(gp)
  on_strand <- as.character(strand(gp)) == gene_strand
  n_gene_strand <- sum(on_strand)
  if (stranded) gp <- gp[on_strand]
  list(pairs = gp, n_locus = n_all, n_gene_strand = n_gene_strand, n_used = length(gp))
}

## per-unit merged aligned blocks (GRangesList, one element per fragment or read)
cov_fragment_blocks <- function(gp) {
  GenomicRanges::reduce(GenomicAlignments::grglist(gp, drop.D.ranges = TRUE))
}

## per-base coverage over the locus (Rle of length width(locus))
cov_locus_coverage <- function(blocks, locus) {
  r <- ranges(unlist(blocks, use.names = FALSE))
  cv <- IRanges::coverage(r, width = end(locus))
  S4Vectors::window(cv, start(locus), end(locus))
}

## exon-bin counts: a fragment / read counts once per bin it overlaps with an aligned base
cov_bin_counts <- function(blocks, bins) {
  b <- blocks; b <- endoapply(b, function(x) { strand(x) <- "*"; x })
  GenomicRanges::countOverlaps(bins, b)
}

## splice junctions from CIGAR N, once per fragment / read (a junction seen in both mates counts once)
cov_junction_counts <- function(gp) {
  jx <- GenomicAlignments::junctions(gp)
  if (is(gp, "GAlignmentPairs")) jx <- unique(jx)
  u <- unlist(jx, use.names = FALSE)
  if (!length(u)) return(data.frame(chr = character(), intron_start = integer(), intron_end = integer(), count = integer()))
  d <- data.table::data.table(chr = as.character(seqnames(u)), intron_start = start(u), intron_end = end(u))
  as.data.frame(d[, .(count = .N), by = .(chr, intron_start, intron_end)])
}

## everything for one gene and one BAM
cov_gene_sample <- function(bam, locus, gene_strand, bins, strand_mode = 2L, paired = TRUE, stranded = TRUE) {
  fr <- cov_read_fragments(bam, locus, gene_strand, strand_mode, paired, stranded)
  bl <- cov_fragment_blocks(fr$pairs)
  list(coverage = cov_locus_coverage(bl, locus),
       bin_counts = cov_bin_counts(bl, bins),
       junctions = cov_junction_counts(fr$pairs),
       n_locus = fr$n_locus, n_gene_strand = fr$n_gene_strand, n_used = fr$n_used)
}
