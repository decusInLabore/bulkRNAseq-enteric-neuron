#!/usr/bin/env Rscript
## fetch_resources.R - fetch (once) and cache the decoupleR prior-knowledge resources, write the provenance
## record and the target-coverage report against the expressed gene universe (skill bulkRNAseq-programs-decoupler).
##
## Runs inside the project container as a Slurm job (runner: run_fetch_resources.sh). Environment:
##   DCP_PROJECT      project folder (required)
##   DCP_PROJECT_ID   project id, prefix of the DE tables (required)
##   DCP_REPO         repo folder under <project>/scripts/ (required)
##   DCP_BOOK         this analysis book, e.g. 04_pathway_tf_activity (required)
##   DCP_DE_BOOK      book holding dge/ and vst.tsv (default 01_main_analysis)
##   DCP_MODE         fetch | cache | refresh (default fetch; analysis runs use cache)
##   DCP_ORGANISM     default mouse;  DCP_PROGENY_TOP default 500;  DCP_DOROTHEA_LEVELS default ABC (letters; no commas - singularity --env splits on commas)
##   DCP_MINSIZE      default 5
##   DCP_COUNTS       annotation source for "symbol exists in the annotation" (default <project>/data/rsem.count.txt)
##   DCP_HELPERS      path to decoupler_helpers.R (default: next to this script)
## Writes under <project>/workdir/<book>/resources/ (kept) and <book>/omnipath_cache/ (raw downloads, removed
## by cleanup_omnipath_cache.sh after the module is complete).

env <- function(k, d = NULL) { v <- Sys.getenv(k, ""); if (nzchar(v)) v else if (is.null(d)) stop("set ", k) else d }
PROJECT <- env("DCP_PROJECT"); PROJECT_ID <- env("DCP_PROJECT_ID"); REPO <- env("DCP_REPO"); BOOK <- env("DCP_BOOK")
DE_BOOK <- env("DCP_DE_BOOK", "01_main_analysis"); MODE <- env("DCP_MODE", "fetch")
ORG <- env("DCP_ORGANISM", "mouse"); TOP <- as.integer(env("DCP_PROGENY_TOP", "500"))
LEVELS <- strsplit(gsub("[^A-E]", "", env("DCP_DOROTHEA_LEVELS", "ABC")), "")[[1]]; MINSIZE <- as.integer(env("DCP_MINSIZE", "5"))
COUNTS <- env("DCP_COUNTS", file.path(PROJECT, "data", "rsem.count.txt"))
self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
HELPERS <- env("DCP_HELPERS", file.path(dirname(normalizePath(self)), "decoupler_helpers.R"))

suppressPackageStartupMessages({ library(decoupleR); library(OmnipathR); library(data.table); library(jsonlite) })
source(HELPERS)

DESIGN  <- file.path(PROJECT, "scripts", REPO, "design")
DE_WORK <- file.path(PROJECT, "workdir", DE_BOOK)
RES     <- file.path(PROJECT, "workdir", BOOK, "resources")          # KEPT: resource TSVs + provenance used by the book
OPC     <- file.path(PROJECT, "workdir", BOOK, "omnipath_cache")     # raw downloads; removed by cleanup_omnipath_cache.sh
for (d in c(RES, file.path(OPC, c("cache", "log")))) dir.create(d, recursive = TRUE, showWarnings = FALSE)

## every OmnipathR download, its cache index and its log go to <book>/omnipath_cache/ - never ~ or the cwd
## (the runner also points XDG_* and R_USER_* cache / config / data dirs there)
setwd(OPC)
options(omnipathr.cachedir = file.path(OPC, "cache"), omnipathr.logdir = file.path(OPC, "log"))
OmnipathR::omnipath_set_cachedir(file.path(OPC, "cache"))
cat("OmnipathR cache:", getOption("omnipathr.cachedir"), "\n")
stopifnot(startsWith(normalizePath(getOption("omnipathr.cachedir")), normalizePath(OPC)))

cat(sprintf("decoupleR %s | OmnipathR %s | mode %s | organism %s\n", packageVersion("decoupleR"),
            packageVersion("OmnipathR"), MODE, ORG))

## ---- 1. resources ----
specs <- dcp_resource_specs(organism = ORG, progeny_top = TOP, dorothea_levels = LEVELS, split_complexes = FALSE)
resources <- dcp_get_resources(RES, specs, mode = MODE)
cat("fetched in this run:", paste(attr(resources, "fetched"), collapse = ", "), "\n")

## ---- 2. gene universe and inputs ----
dfModel <- read.delim(file.path(DESIGN, "model.table.txt"), stringsAsFactors = FALSE)
comps <- dfModel$comparisonID[dfModel$type == "DGE" & dfModel$test == "Wald"]
dfDesign <- read.delim(file.path(DESIGN, "design.table.txt"), stringsAsFactors = FALSE)
annot <- unique(fread(COUNTS, select = "gene_name")$gene_name); annot <- annot[!is.na(annot) & nzchar(annot)]
vst <- dcp_vst_centred(file.path(DE_WORK, "vst.tsv"), dfDesign$sample.id)
stat <- dcp_stat_matrix(file.path(DE_WORK, "dge"), PROJECT_ID, comps)
universe <- rownames(vst$mat)                       # expressed genes of the DE fit (count filter of the DE book)
input_log <- rbind(transform(stat$log, n_stat_not_finite = n_stat_not_finite),
                   transform(vst$log, n_stat_not_finite = NA)[, names(stat$log)])
fwrite(input_log, file.path(RES, "input_gene_log.tsv"), sep = "\t")

## ---- 3. clean networks, coverage ----
clean <- lapply(names(specs), function(nm) dcp_clean_network(resources[[nm]], specs[[nm]]$weight_col))
names(clean) <- names(specs)
cov_all <- list(); cov_cmp <- list(); summ <- list()
for (nm in names(specs)) {
  cv <- dcp_coverage(clean[[nm]]$net, universe, annot, MINSIZE)
  cv$resource <- nm
  cov_all[[nm]] <- cv
  ## per input column: sources passing minsize among that column's finite genes
  per <- sapply(colnames(stat$mat), function(j) {
    g <- rownames(stat$mat)[is.finite(stat$mat[, j])]
    sum(dcp_coverage(clean[[nm]]$net, g, NULL, MINSIZE)$passes_minsize) })
  cov_cmp[[nm]] <- data.frame(resource = nm, input = names(per), n_genes = colSums(is.finite(stat$mat))[names(per)],
                              n_sources_passing_minsize = unname(per))
  summ[[nm]] <- list(
    clean_log = as.list(clean[[nm]]$log),
    n_sources = nrow(cv),
    n_sources_passing_minsize_universe = sum(cv$passes_minsize),
    n_sources_dropped_minsize_universe = sum(!cv$passes_minsize),
    n_edges = nrow(clean[[nm]]$net),
    n_edges_target_in_universe = sum(clean[[nm]]$net$target %in% universe),
    n_unique_targets = length(unique(clean[[nm]]$net$target)),
    n_unique_targets_in_annotation = sum(unique(clean[[nm]]$net$target) %in% annot),
    n_unique_targets_in_universe = sum(unique(clean[[nm]]$net$target) %in% universe),
    median_frac_targets_in_universe = median(cv$frac_in_universe),
    sources_passing_per_comparison_range = range(cov_cmp[[nm]]$n_sources_passing_minsize))
  cat(sprintf("%-10s sources %d | pass minsize %d in universe (%d dropped) | edges %d (%d target expressed) | unique targets %d, in annotation %d, expressed %d\n",
              nm, nrow(cv), sum(cv$passes_minsize), sum(!cv$passes_minsize), nrow(clean[[nm]]$net),
              summ[[nm]]$n_edges_target_in_universe, summ[[nm]]$n_unique_targets,
              summ[[nm]]$n_unique_targets_in_annotation, summ[[nm]]$n_unique_targets_in_universe))
}
cov_all <- do.call(rbind, cov_all); cov_cmp <- do.call(rbind, cov_cmp)
fwrite(cov_all[, c("resource", setdiff(names(cov_all), "resource"))], file.path(RES, "resource_coverage.tsv"), sep = "\t")
fwrite(cov_all[!cov_all$passes_minsize, c("resource", "source", "n_targets", "n_in_annotation", "n_in_universe")],
       file.path(RES, "sources_dropped_minsize.tsv"), sep = "\t")
fwrite(cov_cmp, file.path(RES, "resource_coverage_by_comparison.tsv"), sep = "\t")

## ---- 4. provenance (raw cached files) + coverage summary ----
dcp_write_provenance(RES, specs, resources, extra = list(
  coverage = list(minsize = MINSIZE, universe = "gene_name of <DE book>/vst.tsv (count-filtered genes of the DE fit), empty symbols removed, duplicated symbols collapsed to the most expressed gene_id",
                  universe_file = file.path("workdir", DE_BOOK, "vst.tsv"),
                  n_universe_symbols = length(universe), n_annotation_symbols = length(annot),
                  annotation_file = sub(paste0("^", PROJECT, "/"), "", COUNTS),
                  comparisons = comps, by_resource = summ)))
cat("provenance:", file.path(RES, "resource_provenance.json"), "\n")

## ---- 5. smoke test of the activity wrapper (not a result; nothing written) ----
sm <- dcp_run(stat$mat[, comps[1], drop = FALSE], clean$collectri$net, "ulm", MINSIZE)
cat(sprintf("smoke test ulm CollecTRI on %s: %d sources scored, %d padj < 0.05\n", comps[1], nrow(sm), sum(sm$padj < 0.05)))
sm2 <- dcp_run(stat$mat[, comps[1], drop = FALSE], clean$progeny$net, "mlm", MINSIZE)
cat(sprintf("smoke test mlm PROGENy on %s: %d pathways scored\n", comps[1], nrow(sm2)))
cat("FETCH OK\n")
