## run_coverage_preprocessing.R - per-gene coverage, exon-bin and junction counts for the coverage book
## (skill bulkRNAseq-coverageplot-preprocessing). Run from the module folder inside the container:
##   Rscript R/run_coverage_preprocessing.R [GENE ...]      (no argument = all genes in coverage_settings.yaml)
## Writes to workdir/02_coverage_plots/:
##   size_factors.tsv, gene_models.rds, coverage/<gene>.coverage.rds,
##   exon_bin_counts.tsv, junction_counts.tsv, fragment_counts.tsv, run_info.json
## GSE140291: single-end, unstranded library -> counting unit = aligned read, no strand filter
## (library block of coverage_settings.yaml).

suppressPackageStartupMessages({ library(yaml); library(jsonlite); library(parallel) })
source("R/coverage_functions.R")

PROJECT <- sub("/scripts/[^/]+/analysis/.*$", "", normalizePath("."))       # <project>/scripts/<repo>/analysis/<module>
REPO    <- sub("^(.*/scripts/[^/]+)/analysis/.*$", "\\1", normalizePath("."))
cfg     <- yaml::read_yaml("coverage_settings.yaml")
OUT     <- file.path(PROJECT, "workdir", cfg$module); dir.create(file.path(OUT, "coverage"), recursive = TRUE, showWarnings = FALSE)
design  <- read.delim(file.path(REPO, "design", "design.table.txt"), stringsAsFactors = FALSE)
samples <- design$sample.id
bams    <- setNames(file.path(PROJECT, cfg$bam_dir, paste0(samples, cfg$bam_suffix)), samples)
stopifnot(all(file.exists(bams)), all(file.exists(paste0(bams, ".bai"))))
ncores  <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))
paired   <- isTRUE(cfg$library$paired)
stranded <- !identical(cfg$library$strandedness, "unstranded")
smode    <- if (is.null(cfg$library$strand_mode)) 0L else as.integer(cfg$library$strand_mode)
unit     <- if (paired) "fragment" else "read"

args    <- commandArgs(trailingOnly = TRUE)
symbols <- vapply(cfg$genes, `[[`, "", "symbol")
if (length(args)) symbols <- intersect(symbols, args)
cat("genes:", paste(symbols, collapse = ", "), "| samples:", length(samples), "| cores:", ncores,
    "| paired:", paired, "| stranded:", stranded, "| unit:", unit, "\n")

## size factors (all samples, once): the DE track's size_factors.tsv if present, else recovered from its
## normalised counts, else DESeq2 here
main_sf   <- if (is.null(cfg$normalisation$main_size_factors)) "" else file.path(PROJECT, cfg$normalisation$main_size_factors)
norm_file <- file.path(PROJECT, cfg$normalisation$normalised_counts)
sf <- if (nzchar(main_sf) && file.exists(main_sf)) {
  m <- read.delim(main_sf, stringsAsFactors = FALSE)
  data.frame(sample = samples, size_factor = m$size_factor[match(samples, m$sample_id)],
             source = paste("DESeq2 size factors of the main analysis,", cfg$normalisation$main_size_factors), stringsAsFactors = FALSE)
} else if (file.exists(norm_file)) {
  cov_size_factors(file.path(PROJECT, cfg$normalisation$raw_counts), norm_file, samples)
} else {
  cov_size_factors_deseq2(file.path(PROJECT, cfg$normalisation$raw_counts), design, samples)
}
write.table(sf, file.path(OUT, "size_factors.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(sf)
sfv <- setNames(sf$size_factor, sf$sample)

gm <- cov_gene_models(cfg$gtf, symbols)
saveRDS(gm, file.path(OUT, "gene_models.rds"))

bins_all <- list(); jx_all <- list(); fr_all <- list()
for (sym in symbols) {
  gene <- gm$genes[gm$genes$gene_name == sym]
  if (length(gene) != 1) stop(sym, ": ", length(gene), " gene records in the GTF")
  exons <- gm$exons[gm$exons$gene_name == sym]
  locus <- cov_locus(gene, cfg$flank$min_bp, cfg$flank$fraction)
  bins  <- cov_exon_bins(exons)
  gs    <- as.character(strand(gene))
  t0 <- Sys.time()
  res <- parallel::mclapply(samples, function(s) cov_gene_sample(bams[[s]], locus, gs, bins, smode, paired, stranded),
                            mc.cores = ncores)
  names(res) <- samples
  bad <- vapply(res, inherits, TRUE, "try-error"); if (any(bad)) { print(res[[which(bad)[1]]]); stop(sym, ": failed for ", paste(samples[bad], collapse = ", ")) }
  saveRDS(list(symbol = sym, gene_id = gene$gene_id, gene = gene, locus = locus, exons = exons, bins = bins,
               size_factors = sfv, coverage = lapply(res, `[[`, "coverage"), unit = unit, stranded = stranded,
               settings = cfg[c("library", "filters", "normalisation", "flank")]),
          file.path(OUT, "coverage", paste0(sym, ".coverage.rds")))
  bd <- as.data.frame(bins)[, c("seqnames", "start", "end", "width", "bin_id", "transcripts", "n_transcripts", "n_transcripts_gene")]
  for (s in samples) {
    bins_all[[length(bins_all) + 1]] <- data.frame(gene = sym, bd, sample = s, count = res[[s]]$bin_counts,
                                                   normalised = res[[s]]$bin_counts / sfv[[s]])
    j <- res[[s]]$junctions
    if (nrow(j)) jx_all[[length(jx_all) + 1]] <- data.frame(gene = sym, j, sample = s, normalised = j$count / sfv[[s]])
    fr_all[[length(fr_all) + 1]] <- data.frame(gene = sym, sample = s, unit = unit, n_locus = res[[s]]$n_locus,
                                               n_gene_strand = res[[s]]$n_gene_strand, n_used = res[[s]]$n_used,
                                               fraction_gene_strand = res[[s]]$n_gene_strand / max(1, res[[s]]$n_locus),
                                               n_used_normalised = res[[s]]$n_used / sfv[[s]])
  }
  cat(sprintf("%-10s %s:%d-%d(%s) bins=%d tx=%d %ss used (median)=%d gene-strand fraction (median)=%.3f  [%.1f s]\n", sym,
              as.character(seqnames(locus)), start(locus), end(locus), gs, length(bins), length(unique(exons$transcript_id)), unit,
              as.integer(median(vapply(res, `[[`, 0L, "n_used"))),
              median(vapply(res, function(r) r$n_gene_strand / max(1, r$n_locus), 0)),
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
w <- function(x, f) write.table(do.call(rbind, x), file.path(OUT, f), sep = "\t", quote = FALSE, row.names = FALSE)
w(bins_all, "exon_bin_counts.tsv"); w(jx_all, "junction_counts.tsv"); w(fr_all, "fragment_counts.tsv")
writeLines(jsonlite::toJSON(list(date = format(Sys.time()), genes = symbols, samples = samples, unit = unit,
                                 paired = paired, stranded = stranded, size_factor_source = unique(sf$source),
                                 R = R.version.string, Rsamtools = as.character(packageVersion("Rsamtools")),
                                 GenomicAlignments = as.character(packageVersion("GenomicAlignments")),
                                 rtracklayer = as.character(packageVersion("rtracklayer")),
                                 DESeq2 = as.character(packageVersion("DESeq2")),
                                 image = Sys.getenv("SINGULARITY_CONTAINER"), slurm_job = Sys.getenv("SLURM_JOB_ID")),
                            auto_unbox = TRUE, pretty = TRUE),
           file.path(OUT, "run_info.json"))
cat("COVERAGE OK\n")
