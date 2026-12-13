## decoupler_helpers.R - shared infrastructure for pathway (PROGENy) and transcription-factor (CollecTRI /
## DoRothEA) activity inference with decoupleR on bulk RNA-seq results (skill bulkRNAseq-programs-decoupler).
##
## Four parts, used by the fetch job, the activity jobs and the report book alike:
##   1. resources  - dcp_resource_specs(), dcp_get_resources(), dcp_write_provenance(), dcp_clean_network()
##   2. inputs     - dcp_stat_matrix() (DESeq2 Wald statistic, genes x comparisons),
##                   dcp_vst_centred() (VST, gene-centred, genes x samples)
##   3. coverage   - dcp_coverage() (targets per source in the annotation / the expressed universe, minsize)
##   4. activity   - dcp_run() (ulm / mlm column by column, BH within each input column, long table)
##
## Nothing here hard-codes a project, a path or an organism; the callers pass them in.

suppressPackageStartupMessages({ library(dplyr) })

`%||%` <- function(a, b) if (is.null(a) || (length(a) == 1 && is.na(a))) b else a

## ---- 1. resources ------------------------------------------------------------------------------

#' Specification of the three prior-knowledge resources.
#' `weight_col` is the signed edge weight used as `.mor` (PROGENy: `weight`; CollecTRI / DoRothEA: `mor`).
dcp_resource_specs <- function(organism = "mouse", progeny_top = 500, dorothea_levels = c("A", "B", "C"),
                               split_complexes = FALSE) {
  lv <- paste(dorothea_levels, collapse = "")
  list(
    progeny = list(
      file = sprintf("progeny_%s_top%d.tsv", organism, progeny_top), weight_col = "weight",
      call = sprintf("decoupleR::get_progeny(organism = '%s', top = %d)", organism, progeny_top),
      fetch = function() decoupleR::get_progeny(organism = organism, top = progeny_top)),
    collectri = list(
      file = sprintf("collectri_%s.tsv", organism), weight_col = "mor",
      call = sprintf("decoupleR::get_collectri(organism = '%s', split_complexes = %s)", organism, split_complexes),
      fetch = function() decoupleR::get_collectri(organism = organism, split_complexes = split_complexes)),
    dorothea = list(
      file = sprintf("dorothea_%s_%s.tsv", organism, lv), weight_col = "mor",
      call = sprintf("decoupleR::get_dorothea(organism = '%s', levels = c(%s))", organism,
                     paste(sprintf("'%s'", dorothea_levels), collapse = ", ")),
      fetch = function() decoupleR::get_dorothea(organism = organism, levels = dorothea_levels))
  )
}

.dcp_read_tsv <- function(p) {
  d <- utils::read.delim(p, stringsAsFactors = FALSE, check.names = FALSE, quote = "", na.strings = "")
  for (cc in intersect(c("source", "target"), names(d))) d[[cc]] <- as.character(d[[cc]])
  d
}

#' Load the resources from the cache, fetching only what is allowed.
#' mode = "cache"   : read the cached TSVs only; stop if one is missing (every analysis run)
#'        "fetch"   : fetch the resources that are not cached yet, read the others (the one fetch job)
#'        "refresh" : move the cached TSVs to resources/archive_<timestamp>/ and fetch all again
#' Returns list(<name> = data.frame) with attribute "fetched" (names fetched in this call).
dcp_get_resources <- function(res_dir, specs = dcp_resource_specs(), mode = c("cache", "fetch", "refresh")) {
  mode <- match.arg(mode)
  dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
  if (mode == "refresh") {
    old <- file.path(res_dir, vapply(specs, `[[`, "", "file"))
    old <- old[file.exists(old)]
    if (length(old)) {
      arch <- file.path(res_dir, paste0("archive_", format(Sys.time(), "%Y%m%d_%H%M%S")))
      dir.create(arch)
      file.rename(old, file.path(arch, basename(old)))
      pj <- file.path(res_dir, "resource_provenance.json")
      if (file.exists(pj)) file.rename(pj, file.path(arch, basename(pj)))
      message("refresh: previous cache moved to ", arch)
    }
  }
  out <- list(); fetched <- character()
  for (nm in names(specs)) {
    p <- file.path(res_dir, specs[[nm]]$file)
    if (file.exists(p)) {
      out[[nm]] <- .dcp_read_tsv(p)
      message(sprintf("%-10s read from cache %s (%d edges)", nm, p, nrow(out[[nm]])))
    } else if (mode == "cache") {
      stop("resource cache missing: ", p,
           "\n  run the fetch job once (mode 'fetch'); analysis runs never fetch from OmniPath")
    } else {
      message(sprintf("%-10s fetching: %s", nm, specs[[nm]]$call))
      d <- as.data.frame(specs[[nm]]$fetch(), stringsAsFactors = FALSE)
      if (!nrow(d)) stop("empty resource returned for ", nm, " - OmniPath unreachable or changed?")
      utils::write.table(d, p, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
      out[[nm]] <- .dcp_read_tsv(p)            # re-read: the analysis always sees the cached file
      fetched <- c(fetched, nm)
    }
  }
  attr(out, "fetched") <- fetched
  out
}

.dcp_sign_tab <- function(w) {
  w <- suppressWarnings(as.numeric(w))
  list(positive = sum(w > 0, na.rm = TRUE), negative = sum(w < 0, na.rm = TRUE),
       zero = sum(w == 0, na.rm = TRUE), missing = sum(is.na(w)))
}

#' Summary of one raw resource table (for the provenance record).
dcp_resource_summary <- function(d, weight_col) {
  s <- list(columns = names(d), n_edges = nrow(d), n_sources = length(unique(d$source)),
            n_targets = length(unique(d$target)),
            n_duplicated_source_target = sum(duplicated(d[, c("source", "target")])),
            sign_distribution = .dcp_sign_tab(d[[weight_col]]))
  if ("confidence" %in% names(d)) s$edges_by_confidence <- as.list(table(d$confidence))
  if (weight_col == "weight") s$weight_range <- range(as.numeric(d[[weight_col]]), na.rm = TRUE)
  ## complexes (CollecTRI split_complexes = FALSE keeps e.g. AP1, NFKB as one source)
  s$n_sources_not_symbol_like <- sum(!grepl("^[A-Z][a-z0-9]", unique(d$source)))
  s
}

## Slurm job id: singularity --cleanenv drops SLURM_JOB_ID, so the runners pass it on as DCP_SLURM_JOB
.dcp_slurm_job <- function() {
  v <- c(Sys.getenv("SLURM_JOB_ID"), Sys.getenv("DCP_SLURM_JOB")); v <- v[nzchar(v)]
  if (length(v)) v[1] else NA_character_
}

#' Write (or update) resources/resource_provenance.json. Fetch entries of resources not fetched in this call
#' are kept from the existing record, so the record always describes the cached files.
dcp_write_provenance <- function(res_dir, specs, resources, extra = list()) {
  pj <- file.path(res_dir, "resource_provenance.json")
  old <- if (file.exists(pj)) jsonlite::read_json(pj) else list()
  pv <- function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_)
  now <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  rec <- list(
    written = now, written_by_slurm_job = .dcp_slurm_job(),
    software = list(R = R.version.string, Bioconductor = tryCatch(as.character(BiocManager::version()),
                                                                     error = function(e) NA_character_),
                    decoupleR = pv("decoupleR"), OmnipathR = pv("OmnipathR")),
    omnipath_server = tryCatch(getOption("omnipathr.url") %||% OmnipathR:::omnipath_url(""),
                               error = function(e) getOption("omnipathr.url") %||% NA_character_),
    resources = list())
  fetched <- attr(resources, "fetched") %||% character()
  for (nm in names(specs)) {
    p <- file.path(res_dir, specs[[nm]]$file)
    e <- dcp_resource_summary(resources[[nm]], specs[[nm]]$weight_col)
    e$file <- specs[[nm]]$file
    e$md5 <- unname(tools::md5sum(p))
    e$call <- specs[[nm]]$call
    e$weight_col <- specs[[nm]]$weight_col
    if (nm %in% fetched) {
      e$fetched_at <- now
      e$fetched_with <- list(decoupleR = pv("decoupleR"), OmnipathR = pv("OmnipathR"),
                             slurm_job = .dcp_slurm_job())
    } else {
      e$fetched_at <- old$resources[[nm]]$fetched_at %||% NA_character_
      e$fetched_with <- old$resources[[nm]]$fetched_with %||% NA
      if (!is.null(old$resources[[nm]]$md5) && !identical(old$resources[[nm]]$md5, e$md5))
        warning("cached ", nm, " differs from the md5 in the provenance record")
    }
    rec$resources[[nm]] <- e
  }
  rec <- c(rec, extra)
  jsonlite::write_json(rec, pj, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null", na = "null")
  invisible(rec)
}

#' Clean a network for decoupleR: drop empty / NA source, target or weight, then collapse duplicated
#' source-target pairs (orthology mapping human -> mouse creates them). Same sign: mean weight kept.
#' Conflicting signs: the edge is dropped (an edge cannot be both activating and repressing).
#' Returns list(net = data.frame(source, target, mor, likelihood), log = named integer vector).
dcp_clean_network <- function(d, weight_col) {
  n0 <- nrow(d)
  w <- suppressWarnings(as.numeric(d[[weight_col]]))
  keep <- !is.na(d$source) & nzchar(d$source) & !is.na(d$target) & nzchar(d$target) & is.finite(w)
  d <- data.frame(source = d$source[keep], target = d$target[keep], mor = w[keep], stringsAsFactors = FALSE)
  g <- d %>% group_by(source, target) %>%
    summarise(n = n(), conflict = length(unique(sign(mor))) > 1, mor = mean(mor), .groups = "drop")
  net <- g %>% filter(!conflict) %>% transmute(source, target, mor, likelihood = 1) %>% as.data.frame()
  list(net = net,
       log = c(edges_in = n0, dropped_missing = sum(!keep),
               duplicated_pairs_collapsed = sum(g$n > 1 & !g$conflict),
               duplicated_pairs_sign_conflict_dropped = sum(g$conflict),
               edges_out = nrow(net), sources_out = length(unique(net$source))))
}

## ---- 2. inputs ---------------------------------------------------------------------------------

#' Collapse duplicated gene symbols: drop empty symbols, keep per symbol the row with the highest
#' expression `expr` (never the highest statistic - that would select on the result).
.dcp_collapse_symbols <- function(df, expr) {
  n0 <- nrow(df)
  df <- df[!is.na(df$gene_name) & nzchar(df$gene_name), , drop = FALSE]
  n_nosym <- n0 - nrow(df)
  df <- df[order(df$gene_name, -df[[expr]]), , drop = FALSE]
  dup <- duplicated(df$gene_name)
  list(df = df[!dup, , drop = FALSE], n_no_symbol = n_nosym, n_dup_dropped = sum(dup))
}

#' DESeq2 Wald statistic matrix, genes (symbols) x comparisons. A gene not tested in a comparison is NA there
#' (per-comparison fits have their own gene sets). One DE table per comparison:
#' <dge_dir>/<project_id>.<comparisonID>.dge.tsv with gene_id, gene_name, baseMean, stat.
dcp_stat_matrix <- function(dge_dir, project_id, comparison_ids, stat_col = "stat") {
  cols <- list(); log <- list()
  for (cid in comparison_ids) {
    p <- file.path(dge_dir, sprintf("%s.%s.dge.tsv", project_id, cid))
    de <- utils::read.delim(p, stringsAsFactors = FALSE, quote = "", na.strings = c("", "NA"))
    n_rows <- nrow(de)
    de <- de[is.finite(de[[stat_col]]), , drop = FALSE]
    n_nonfinite <- n_rows - nrow(de)
    cs <- .dcp_collapse_symbols(de, "baseMean")
    cols[[cid]] <- stats::setNames(cs$df[[stat_col]], cs$df$gene_name)
    log[[cid]] <- data.frame(input = cid, n_rows = n_rows, n_stat_not_finite = n_nonfinite,
                             n_no_symbol = cs$n_no_symbol, n_duplicate_symbol_dropped = cs$n_dup_dropped,
                             n_genes = nrow(cs$df))
  }
  genes <- sort(unique(unlist(lapply(cols, names))))
  mat <- sapply(cols, function(v) unname(v[genes]))
  mat <- matrix(mat, nrow = length(genes), dimnames = list(genes, names(cols)))
  list(mat = mat, log = do.call(rbind, log))
}

#' VST matrix, gene-centred per gene (row mean subtracted), genes (symbols) x samples.
#' `vst_file`: gene_id, gene_name, one column per sample. `samples` fixes the column order (design order).
dcp_vst_centred <- function(vst_file, samples) {
  v <- utils::read.delim(vst_file, stringsAsFactors = FALSE, check.names = FALSE, quote = "",
                         na.strings = c("", "NA"))
  miss <- setdiff(samples, names(v)); if (length(miss)) stop("samples missing in VST: ", paste(miss, collapse = ", "))
  v$.mean <- rowMeans(as.matrix(v[, samples]))
  cs <- .dcp_collapse_symbols(v, ".mean")
  m <- as.matrix(cs$df[, samples]); rownames(m) <- cs$df$gene_name
  m <- m - rowMeans(m)
  list(mat = m, log = data.frame(input = "vst", n_rows = nrow(v), n_no_symbol = cs$n_no_symbol,
                                 n_duplicate_symbol_dropped = cs$n_dup_dropped, n_genes = nrow(m)))
}

## ---- 3. coverage -------------------------------------------------------------------------------

#' Targets per source: total, present in the annotation (any gene_name of the counts), present in the
#' expressed universe; `passes_minsize` = n_in_universe >= minsize (decoupleR drops the others itself).
dcp_coverage <- function(net, universe, annotation = NULL, minsize = 5) {
  net %>% group_by(source) %>%
    summarise(n_targets = n_distinct(target),
              n_in_annotation = if (is.null(annotation)) NA_integer_ else sum(unique(target) %in% annotation),
              n_in_universe = sum(unique(target) %in% universe),
              n_pos = sum(mor > 0), n_neg = sum(mor < 0), .groups = "drop") %>%
    mutate(frac_in_universe = round(n_in_universe / n_targets, 4),
           passes_minsize = n_in_universe >= minsize) %>%
    arrange(desc(n_in_universe), source) %>% as.data.frame()
}

## ---- 4. activity -------------------------------------------------------------------------------

.dcp_call <- function(fun, mat, net, minsize) {
  f <- getExportedValue("decoupleR", fun)
  a <- list(mat = mat, network = net, minsize = as.integer(minsize))
  ## .source/.target/.mor are tidy-eval arguments whose defaults (source, target, mor) match the cleaned net;
  ## older decoupleR versions also require a likelihood column, which dcp_clean_network() provides.
  do.call(f, a)
}

#' Activity inference column by column (each column uses only its own finite genes, so NA genes of a
#' per-comparison fit never enter as zeros), BH within each input column and method.
#' methods: "ulm" (univariate linear model) and/or "mlm" (multivariate linear model).
#' Returns a long data.frame: statistic, source, condition, score, p_value, padj, n_genes_input,
#' n_targets_used (targets of the source among the column's genes).
dcp_run <- function(mat, net, methods = "ulm", minsize = 5) {
  res <- list()
  for (j in colnames(mat)) {
    x <- mat[is.finite(mat[, j]), j, drop = FALSE]
    nt <- net[net$target %in% rownames(x), ] %>% count(source, name = "n_targets_used")
    for (m in methods) {
      r <- as.data.frame(.dcp_call(paste0("run_", m), x, net, minsize))
      r$padj <- stats::p.adjust(r$p_value, method = "BH")      # BH within this input column and method
      r$n_genes_input <- nrow(x)
      r <- merge(r, nt, by = "source", all.x = TRUE)
      res[[paste(j, m)]] <- r
    }
  }
  out <- do.call(rbind, res); rownames(out) <- NULL
  out[order(out$statistic, match(out$condition, colnames(mat)), out$p_value),
      c("statistic", "source", "condition", "score", "p_value", "padj", "n_genes_input", "n_targets_used")]
}

#' Wide score matrix (sources x conditions) from the long table of one statistic.
dcp_wide <- function(long, statistic = "ulm", value = "score") {
  d <- long[long$statistic == statistic, ]
  m <- tapply(d[[value]], list(d$source, d$condition), identity)
  m[, unique(d$condition), drop = FALSE]
}
