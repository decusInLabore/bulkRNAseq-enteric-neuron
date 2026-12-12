## coverage_functions.R - strand-specific, size-factor normalised read coverage from paired-end BAMs
## (skill bulkRNAseq-coverageplot-preprocessing). General: no project values in here.
##
## Unit of counting is the FRAGMENT (read pair). Per fragment the aligned blocks of both mates are merged
## (reduce), so a base covered by both mates counts once; introns (CIGAR N) and the unsequenced insert
## between mates are not covered. Coverage, exon-bin counts and junction counts are raw here and divided
## by the DESeq2 size factor downstream.

suppressPackageStartupMessages({
  library(GenomicRanges); library(GenomicAlignments); library(Rsamtools); library(rtracklayer)
  library(data.table)
})

## ---- size factors -----------------------------------------------------------------------------
## DESeq2 normalised counts = raw / size factor, so sf = median over expressed genes of raw / normalised.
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
  data.frame(sample = samples, size_factor = unname(sf), stringsAsFactors = FALSE)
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

## ---- fragments --------------------------------------------------------------------------------
## Read pairs in the locus on the gene strand. strand_mode 2: reverse-stranded libraries (read 1 antisense).
cov_read_fragments <- function(bam, locus, gene_strand, strand_mode = 2L) {
  flag <- Rsamtools::scanBamFlag(isPaired = TRUE, isProperPair = TRUE, isUnmappedQuery = FALSE,
                                 hasUnmappedMate = FALSE, isSecondaryAlignment = FALSE,
                                 isNotPassingQualityControls = FALSE, isSupplementaryAlignment = FALSE)
  loc <- locus; strand(loc) <- "*"
  gp <- GenomicAlignments::readGAlignmentPairs(bam, param = Rsamtools::ScanBamParam(which = loc, flag = flag),
                                               strandMode = strand_mode)
  n_all <- length(gp)
  gp <- gp[as.character(strand(gp)) == gene_strand]
  list(pairs = gp, n_pairs_locus = n_all, n_pairs_sense = length(gp))
}

## per-fragment merged aligned blocks (GRangesList, one element per fragment)
cov_fragment_blocks <- function(gp) {
  b <- GenomicRanges::reduce(GenomicAlignments::grglist(gp, drop.D.ranges = TRUE))
  b
}

## per-base coverage over the locus (Rle of length width(locus))
cov_locus_coverage <- function(blocks, locus) {
  r <- ranges(unlist(blocks, use.names = FALSE))
  cv <- IRanges::coverage(r, width = end(locus))
  S4Vectors::window(cv, start(locus), end(locus))
}

## exon-bin fragment counts: a fragment counts once per bin it overlaps with an aligned base
cov_bin_counts <- function(blocks, bins) {
  b <- blocks; b <- endoapply(b, function(x) { strand(x) <- "*"; x })
  GenomicRanges::countOverlaps(bins, b)
}

## splice junctions from CIGAR N, once per fragment (a junction seen in both mates counts once)
cov_junction_counts <- function(gp) {
  jx <- unique(GenomicAlignments::junctions(gp))
  u <- unlist(jx, use.names = FALSE)
  if (!length(u)) return(data.frame(chr = character(), intron_start = integer(), intron_end = integer(), count = integer()))
  d <- data.table::data.table(chr = as.character(seqnames(u)), intron_start = start(u), intron_end = end(u))
  as.data.frame(d[, .(count = .N), by = .(chr, intron_start, intron_end)])
}

## everything for one gene and one BAM
cov_gene_sample <- function(bam, locus, gene_strand, bins, strand_mode = 2L) {
  fr <- cov_read_fragments(bam, locus, gene_strand, strand_mode)
  bl <- cov_fragment_blocks(fr$pairs)
  list(coverage = cov_locus_coverage(bl, locus),
       bin_counts = cov_bin_counts(bl, bins),
       junctions = cov_junction_counts(fr$pairs),
       n_pairs_locus = fr$n_pairs_locus, n_pairs_sense = fr$n_pairs_sense)
}
