## count_transgene_reads.R - reads from a transgene that is absent from the reference genome (e.g. an eGFP
## reporter of a conditional allele), counted among the unmapped reads of each BAM
## (skill bulkRNAseq-coverageplot-knockout-efficiency). Run from the module folder inside the container.
## A read counts once if it contains any k-mer of the transgene sequence on either strand (exact match,
## Aho-Corasick via Biostrings::PDict). Output: workdir/<module>/transgene_reads.tsv
suppressPackageStartupMessages({ library(yaml); library(Rsamtools); library(Biostrings); library(parallel) })
PROJECT <- sub("/scripts/[^/]+/analysis/.*$", "", normalizePath("."))       # <project>/scripts/<repo>/analysis/<module>
REPO    <- sub("^(.*/scripts/[^/]+)/analysis/.*$", "\\1", normalizePath("."))
cfg <- yaml::read_yaml("coverage_settings.yaml"); tg <- cfg$transgene
OUT <- file.path(PROJECT, "workdir", cfg$module)
design <- read.delim(file.path(REPO, "design", "design.table.txt"), stringsAsFactors = FALSE)
samples <- design$sample.id
bams <- setNames(file.path(PROJECT, cfg$bam_dir, paste0(samples, cfg$bam_suffix)), samples)
sf <- read.delim(file.path(OUT, "size_factors.tsv")); sfv <- setNames(sf$size_factor, sf$sample)

s <- readDNAStringSet(tg$fasta)[[1]]; k <- as.integer(tg$k)
km <- as.character(Views(s, start = seq_len(length(s) - k + 1), width = k))
km <- unique(c(km, as.character(reverseComplement(DNAStringSet(km)))))
pd <- PDict(DNAStringSet(km))
cat(tg$name, ":", length(s), "bp,", length(km), "distinct", k, "-mers (both strands)\n")

count_one <- function(bam) {
  bf <- BamFile(bam, yieldSize = 2e6); open(bf); on.exit(close(bf))
  p <- ScanBamParam(flag = scanBamFlag(isUnmappedQuery = TRUE), what = "seq")
  n <- 0; hit <- 0
  repeat {
    x <- scanBam(bf, param = p)[[1]]$seq
    if (!length(x)) break
    n <- n + length(x); hit <- hit + sum(vcountPDict(pd, x, collapse = 2) > 0)
  }
  c(unmapped_reads = n, transgene_reads = hit)
}
ncores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))
res <- mclapply(samples, function(x) count_one(bams[[x]]), mc.cores = min(ncores, 8))
bad <- vapply(res, inherits, TRUE, "try-error"); if (any(bad)) { print(res[[which(bad)[1]]]); stop("failed: ", paste(samples[bad], collapse = ", ")) }
d <- data.frame(sample = samples, transgene = tg$name, do.call(rbind, res), size_factor = sfv[samples])
d$transgene_reads_normalised <- d$transgene_reads / d$size_factor
write.table(d, file.path(OUT, "transgene_reads.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(d); cat("TRANSGENE OK\n")
