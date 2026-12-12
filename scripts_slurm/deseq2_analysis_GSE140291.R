#!/usr/bin/env Rscript
## deseq2_analysis_GSE140291.R - differential expression, variance stabilisation and PCA.
## Project copy of claude_skills/bulkRNAseq-main-deseq2-analysis/scripts/deseq2_analysis.R, adapted so that
## every column of model.table.txt drives the fit (core rule 3): model, reducedModel, normalizeAllSamplesTogether,
## betaPrior. betaPrior = TRUE -> fold change taken from results() (already shrunken; no lfcShrink on top, rule 4).
## Runs inside the project apptainer image on a compute node; writes every table the report reads.
suppressPackageStartupMessages({
  library(DESeq2); library(jsonlite); library(matrixStats)
})

PROJECT    <- Sys.getenv("RN_PROJECT")
stopifnot(nzchar(PROJECT), dir.exists(PROJECT))
PROJECT_ID <- "GSE140291"
REPO_NAME  <- "bulkRNAseq-enteric-neuron"
DESIGN     <- file.path(PROJECT, "scripts", REPO_NAME, "design")
WORK       <- file.path(PROJECT, "workdir", "01_main_analysis")
dir.create(file.path(WORK, "dge"),  recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(WORK, "gsea"), recursive = TRUE, showWarnings = FALSE)

settings <- jsonlite::read_json(file.path(DESIGN, paste0(PROJECT_ID, ".analysis.settings.json")),
                                simplifyVector = TRUE)
rd_txt <- function(f) {               # design/model tables: all character, "" = not in this contrast
  d <- read.delim(f, stringsAsFactors = FALSE, colClasses = "character", check.names = FALSE, na.strings = character(0))
  names(d) <- trimws(gsub("\r", "", names(d)))
  d[] <- lapply(d, function(x) trimws(gsub("\r", "", x)))
  d
}
dfDesign <- rd_txt(file.path(DESIGN, "design.table.txt"))
dfModel  <- rd_txt(file.path(DESIGN, "model.table.txt"))
padj_cut <- as.numeric(settings$thresholds$padj)
n_top    <- as.integer(settings$exploratory$n_top_variable_genes)
lfc_cut  <- suppressWarnings(as.numeric(settings$thresholds$log2fc_for_highlighting))   # "none" -> NA
stopifnot(is.finite(padj_cut), is.finite(n_top))
cat(sprintf("padj cut %.3g | log2FC cut-off: %s | n top variable genes %d\n", padj_cut,
            ifelse(is.na(lfc_cut), "none", lfc_cut), n_top))
as_flag <- function(x) toupper(x) %in% c("TRUE", "T", "1")

## ---------------------------------------------------------------- counts ----
raw <- read.delim(file.path(PROJECT, "data", "rsem.count.txt"), stringsAsFactors = FALSE, check.names = FALSE)
names(raw) <- trimws(gsub("\r", "", names(raw)))
stopifnot(identical(colnames(raw)[1:2], c("gene_id", "gene_name")))
stopifnot(identical(colnames(raw)[-(1:2)], dfDesign$sample.id))   # design order, never positional
stopifnot(!anyDuplicated(raw$gene_id))
annot  <- raw[, 1:2]
counts <- as.matrix(raw[, -(1:2)]); rownames(counts) <- raw$gene_id
stopifnot(is.numeric(counts), !anyNA(counts))
counts <- round(counts)                      # RSEM expected counts are not integers
storage.mode(counts) <- "integer"

count_cut_off <- 10
keep   <- rowSums(counts) >= count_cut_off
counts <- counts[keep, ]; annot <- annot[keep, ]
cat(sprintf("genes: %d kept of %d (rowSums >= %d)\n", nrow(counts), length(keep), count_cut_off))

colData <- data.frame(row.names = dfDesign$sample.id, dfDesign, check.names = FALSE, stringsAsFactors = FALSE)

## ------------------------------------------------- all-sample normalisation ----
dds_all <- DESeqDataSetFromMatrix(counts, colData, design = ~ sample.group)
dds_all <- estimateSizeFactors(dds_all)
sf_all  <- sizeFactors(dds_all)
norm_counts <- counts(dds_all, normalized = TRUE)
vsd <- vst(dds_all, blind = TRUE)
vst_mat <- assay(vsd)
write.table(data.frame(sample_id = names(sf_all), size_factor = sf_all),
            file.path(WORK, "size_factors.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(data.frame(gene_id = rownames(norm_counts), annot[, "gene_name", drop = FALSE],
                       norm_counts, check.names = FALSE),
            file.path(WORK, "normalised_counts.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(data.frame(gene_id = rownames(vst_mat), annot[, "gene_name", drop = FALSE],
                       vst_mat, check.names = FALSE),
            file.path(WORK, "vst.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

rv    <- rowVars(vst_mat)
cv    <- apply(norm_counts, 1, function(x) if (mean(x) > 0) sd(x) / mean(x) else NA_real_)
ord   <- order(rv, decreasing = TRUE)
top_genes <- rownames(vst_mat)[head(ord, n_top)]
dfVar <- data.frame(gene_id = rownames(vst_mat), gene_name = annot$gene_name,
                    avgCountsPerGenePerSample = rowMeans(counts),
                    DEseq2RV = rv, CoVar = cv,
                    CoVarOrder = rank(-rv, ties.method = "first"),
                    aboveCutOff = rownames(vst_mat) %in% top_genes, check.names = FALSE)
write.table(dfVar, file.path(WORK, "gene_variability.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

## --------------------------------------------------------------------- PCA ----
pca  <- prcomp(t(vst_mat[top_genes, ]), center = TRUE, scale. = FALSE)
pvar <- (pca$sdev^2) / sum(pca$sdev^2)
stopifnot(identical(rownames(pca$x), dfDesign$sample.id))
fcols <- grep("^f_", names(dfDesign), value = TRUE)
dfPCA <- data.frame(sample_id = rownames(pca$x), sample_group = dfDesign$sample.group,
                    dataseries = dfDesign$dataseries, dfDesign[, fcols, drop = FALSE], pca$x, check.names = FALSE)
write.table(dfPCA, file.path(WORK, "pca_samples.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(data.frame(PC = paste0("PC", seq_along(pvar)), percent_variance = 100 * pvar),
            file.path(WORK, "pca_variance.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(data.frame(gene_id = rownames(pca$rotation),
                       gene_name = annot$gene_name[match(rownames(pca$rotation), rownames(counts))],
                       pca$rotation[, 1:min(5, ncol(pca$rotation))], check.names = FALSE),
            file.path(WORK, "pca_loadings.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("PCA on top %d variable genes: PC1 %.1f%%, PC2 %.1f%%, PC3 %.1f%%\n", n_top,
            100 * pvar[1], 100 * pvar[2], 100 * pvar[3]))

## per-gene regression of expression on each PC score, vectorised (viewer columns contrast_P_*)
n_pc <- min(5, ncol(pca$x))
pc_cols <- list()
Y <- vst_mat
for (k in seq_len(n_pc)) {
  x  <- pca$x[colnames(Y), k]
  xc <- x - mean(x); Sxx <- sum(xc^2)
  slope <- as.vector(Y %*% xc) / Sxx
  ybar  <- rowMeans(Y)
  inter <- ybar - slope * mean(x)
  fitted_ss <- slope^2 * Sxx
  total_ss  <- rowSums((Y - ybar)^2)
  resid_ss  <- pmax(total_ss - fitted_ss, 0)
  df        <- ncol(Y) - 2
  se        <- sqrt(resid_ss / df / Sxx)
  tval      <- slope / se
  pval      <- 2 * pt(abs(tval), df, lower.tail = FALSE)
  padj      <- p.adjust(pval, method = "BH")
  r2        <- ifelse(total_ss > 0, fitted_ss / total_ss, NA_real_)
  pc_cols[[sprintf("contrast_P_PCA_estimatePCA%d", k)]] <- slope
  pc_cols[[sprintf("intercept_PCA%d", k)]]              <- inter
  pc_cols[[sprintf("r2_PCA%d", k)]]                     <- r2
  pc_cols[[sprintf("p_value_PCA%d", k)]]                <- pval
  pc_cols[[sprintf("contrast_P_padj_PCA%d", k)]]        <- padj
  pc_cols[[sprintf("contrast_P_lg10p_PCA%d", k)]]       <- -log10(pmax(padj, .Machine$double.xmin))
}
write.table(data.frame(gene_id = rownames(vst_mat), gene_name = annot$gene_name, as.data.frame(pc_cols), check.names = FALSE),
            file.path(WORK, "pca_gene_regression.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

## ------------------------------------------------------- Wald per comparison ----
shrink_type_post <- if (requireNamespace("apeglm", quietly = TRUE)) "apeglm" else "normal"
covariates_of <- function(f) setdiff(all.vars(f), "condition")

wide <- data.frame(gene_id = rownames(counts), gene_name = annot$gene_name,
                   stringsAsFactors = FALSE, check.names = FALSE)
dge_rows <- dfModel[dfModel$type == "DGE", ]
stopifnot(all(dge_rows$comparisonID %in% names(dfDesign)))
summary_rows <- list()

for (i in seq_len(nrow(dge_rows))) {
  cmpID <- dge_rows$comparisonID[i]; cmp <- dge_rows$comparison[i]
  n     <- as.integer(sub("^comp_", "", cmpID))
  form  <- as.formula(dge_rows$model[i])
  bp    <- as_flag(dge_rows$betaPrior[i])
  normAll <- as_flag(dge_rows$normalizeAllSamplesTogether[i])
  covs  <- covariates_of(form)
  if (length(covs) && bp) stop(cmpID, ": a covariate in the model requires betaPrior = FALSE (core rule 5)")
  tags  <- dfDesign[[cmpID]]
  sel   <- which(nzchar(tags))
  num   <- unique(tags[grepl("^1_", tags)]); ref <- unique(tags[grepl("^2_", tags)])
  stopifnot(length(num) == 1, length(ref) == 1, all(tags[sel] %in% c(num, ref)))
  cd    <- colData[sel, , drop = FALSE]
  cd$condition <- factor(tags[sel], levels = c(ref, num))     # reference first: positive logFC = "1_" group
  for (cv_ in covs) cd[[cv_]] <- factor(cd[[cv_]])
  dds <- DESeqDataSetFromMatrix(counts[, sel], cd, design = form)
  if (normAll) sizeFactors(dds) <- sf_all[colnames(dds)]
  dds <- dds[rowSums(counts(dds)) >= count_cut_off, ]
  dds <- DESeq(dds, betaPrior = bp, quiet = TRUE)
  res <- results(dds, contrast = c("condition", num, ref), alpha = padj_cut, addMLE = bp)
  if (bp) {
    route <- "betaPrior=TRUE (DESeq2 prior; LFC from results(), no lfcShrink)"
    lfc <- res$log2FoldChange; lfcse <- res$lfcSE; lfc_mle <- res$lfcMLE
  } else {
    coef <- grep("^condition_", resultsNames(dds), value = TRUE)
    stopifnot(length(coef) == 1)
    shr <- lfcShrink(dds, coef = coef, type = shrink_type_post, quiet = TRUE)
    route <- sprintf("betaPrior=FALSE + lfcShrink(type='%s')", shrink_type_post)
    lfc <- shr$log2FoldChange; lfcse <- shr$lfcSE; lfc_mle <- res$log2FoldChange
  }
  stopifnot(identical(rownames(res), rownames(dds)))
  out <- data.frame(gene_id = rownames(res),
                    gene_name = annot$gene_name[match(rownames(res), rownames(counts))],
                    baseMean = res$baseMean, log2FC = lfc, log2FoldChange = lfc,
                    lfcSE = lfcse, log2FC_MLE = lfc_mle, stat = res$stat, pvalue = res$pvalue, padj = res$padj,
                    contrast = cmpID, comparison = cmp, stringsAsFactors = FALSE)
  out <- out[order(out$padj, out$pvalue, na.last = TRUE), ]
  write.table(out, file.path(WORK, "dge", sprintf("%s.%s.dge.tsv", PROJECT_ID, cmpID)),
              sep = "\t", row.names = FALSE, quote = FALSE)

  rnk <- out[!is.na(out$log2FoldChange) & !is.na(out$gene_name) & nzchar(out$gene_name), c("gene_name", "log2FoldChange")]
  rnk <- rnk[order(-rnk$log2FoldChange), ]
  rnk <- rnk[!duplicated(rnk$gene_name), ]
  write.table(rnk, file.path(WORK, "gsea", sprintf("contrast_%d_logFC_%s.rnk", n, cmp)),
              sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)

  m <- match(wide$gene_id, out$gene_id)
  wide[[sprintf("contrast_%d_lg2BaseMean_%s", n, cmp)]] <- log2(out$baseMean[m] + 1)
  wide[[sprintf("contrast_%d_logFC_%s",       n, cmp)]] <- out$log2FoldChange[m]
  wide[[sprintf("contrast_%d_stat_%s",        n, cmp)]] <- out$stat[m]
  wide[[sprintf("contrast_%d_padj_%s",        n, cmp)]] <- out$padj[m]
  wide[[sprintf("contrast_%d_lg10p_%s",       n, cmp)]] <- -log10(pmax(out$padj[m], .Machine$double.xmin))

  sig <- sum(out$padj < padj_cut, na.rm = TRUE)
  summary_rows[[cmpID]] <- data.frame(comparisonID = cmpID, comparison = cmp, test = "Wald",
      model = dge_rows$model[i], reducedModel = "", betaPrior = bp, normalizeAllSamplesTogether = normAll,
      shrinkage_route = route,
      numerator = sub("^1_", "", num), reference = sub("^2_", "", ref),
      n_numerator = sum(tags == num), n_reference = sum(tags == ref),
      genes_in_fit = nrow(out), genes_tested = sum(!is.na(out$padj)), significant = sig,
      up = sum(out$padj < padj_cut & out$log2FoldChange > 0, na.rm = TRUE),
      down = sum(out$padj < padj_cut & out$log2FoldChange < 0, na.rm = TRUE),
      padj_cut = padj_cut, log2FC_cut = "none", stringsAsFactors = FALSE)
  cat(sprintf("%-7s %-30s n=%d vs %d  tested %6d  sig %5d (up %d / down %d)  [%s]\n", cmpID, cmp,
              sum(tags == num), sum(tags == ref), sum(!is.na(out$padj)), sig,
              summary_rows[[cmpID]]$up, summary_rows[[cmpID]]$down, route))
}

## ------------------------------------------------------------------- LRT ----
lrt_rows <- dfModel[dfModel$type == "LRT", ]
stopifnot(all(lrt_rows$comparisonID %in% names(dfDesign)))
for (i in seq_len(nrow(lrt_rows))) {
  lrtID <- lrt_rows$comparisonID[i]
  full  <- as.formula(lrt_rows$model[i]); red <- as.formula(lrt_rows$reducedModel[i])
  normAll <- as_flag(lrt_rows$normalizeAllSamplesTogether[i])
  tags  <- dfDesign[[lrtID]]
  sel   <- which(nzchar(tags))
  cd    <- colData[sel, , drop = FALSE]
  cd$condition <- factor(tags[sel])
  for (cv_ in setdiff(all.vars(full), "condition")) cd[[cv_]] <- factor(cd[[cv_]])
  dds <- DESeqDataSetFromMatrix(counts[, sel], cd, design = full)
  if (normAll) sizeFactors(dds) <- sf_all[colnames(dds)]
  dds <- dds[rowSums(counts(dds)) >= count_cut_off, ]
  dds <- DESeq(dds, test = "LRT", reduced = red, quiet = TRUE)
  res <- results(dds, alpha = padj_cut)
  out <- data.frame(gene_id = rownames(res),
                    gene_name = annot$gene_name[match(rownames(res), rownames(counts))],
                    baseMean = res$baseMean, stat = res$stat, pvalue = res$pvalue, padj = res$padj,
                    model = lrtID, stringsAsFactors = FALSE)
  out <- out[order(out$padj, out$pvalue, na.last = TRUE), ]
  ## the task names per-test tables <comp>.dge.tsv; the module names LRT tables <LRT>.lrt.tsv - write both names
  for (suffix in c("lrt", "dge"))
    write.table(out, file.path(WORK, "dge", sprintf("%s.%s.%s.tsv", PROJECT_ID, lrtID, suffix)),
                sep = "\t", row.names = FALSE, quote = FALSE)
  m <- match(wide$gene_id, out$gene_id)
  wide[[sprintf("contrast_L_lg2BaseMean_%s", lrtID)]] <- log2(out$baseMean[m] + 1)
  wide[[sprintf("contrast_L_padj_%s",        lrtID)]] <- out$padj[m]
  wide[[sprintf("contrast_L_lg10p_%s",       lrtID)]] <- -log10(pmax(out$padj[m], .Machine$double.xmin))
  sig <- sum(out$padj < padj_cut, na.rm = TRUE)
  lv  <- table(cd$condition)
  summary_rows[[lrtID]] <- data.frame(comparisonID = lrtID, comparison = lrtID, test = "LRT",
      model = lrt_rows$model[i], reducedModel = lrt_rows$reducedModel[i], betaPrior = NA,
      normalizeAllSamplesTogether = normAll, shrinkage_route = "none (LRT)",
      numerator = paste(names(lv), collapse = "/"), reference = "",
      n_numerator = paste(as.integer(lv), collapse = "/"), n_reference = "",
      genes_in_fit = nrow(out), genes_tested = sum(!is.na(out$padj)), significant = sig,
      up = NA, down = NA, padj_cut = padj_cut, log2FC_cut = "none", stringsAsFactors = FALSE)
  cat(sprintf("%-14s %s vs %s  levels %s  tested %6d  significant %d\n", lrtID, deparse(full), deparse(red),
              paste(sprintf("%s(%d)", names(lv), lv), collapse = ","), sum(!is.na(out$padj)), sig))
}

## ------------------------------------------------------- assemble wide table ----
m <- match(wide$gene_id, rownames(norm_counts))
for (s in dfDesign$sample.id) {
  wide[[paste0("norm_counts_", s)]] <- norm_counts[m, s]
  wide[[paste0("DEseq2NormalizedReadCounts_", s)]] <- norm_counts[m, s]
  wide[[paste0("lg2_avg_", s)]] <- log2(norm_counts[m, s] + 1)
}
mv <- match(wide$gene_id, dfVar$gene_id)
for (cc in c("avgCountsPerGenePerSample", "CoVar", "CoVarOrder", "DEseq2RV", "aboveCutOff"))
  wide[[cc]] <- dfVar[[cc]][mv]
mp <- match(wide$gene_id, rownames(vst_mat))
for (nm in names(pc_cols)) wide[[nm]] <- pc_cols[[nm]][mp]
wide$logFC_cut_off <- lfc_cut                  # NA: no log2FC cut-off in this project (padj only)
wide$count_cut_off <- count_cut_off
wide$row_id    <- seq_len(nrow(wide))
wide$row_names <- seq_len(nrow(wide))

lg10p_cols <- grep("_lg10p_", colnames(wide), value = TRUE)
neg <- lg10p_cols[vapply(lg10p_cols, function(cc) any(wide[[cc]] < 0, na.rm = TRUE), TRUE)]
if (length(neg)) stop("lg10p columns must be >= 0 (unsigned -log10 padj); negative values in: ", paste(neg, collapse = ", "))

## --------------------------------------------- check against the viewer contract (before writing) ----
expected <- c(unlist(lapply(seq_len(nrow(dge_rows)), function(i) {
                n <- as.integer(sub("^comp_", "", dge_rows$comparisonID[i])); cmp <- dge_rows$comparison[i]
                sprintf(c("contrast_%d_lg2BaseMean_%s", "contrast_%d_logFC_%s", "contrast_%d_stat_%s",
                          "contrast_%d_padj_%s", "contrast_%d_lg10p_%s"), n, cmp) })),
              unlist(lapply(lrt_rows$comparisonID, function(l)
                sprintf(c("contrast_L_lg2BaseMean_%s", "contrast_L_padj_%s", "contrast_L_lg10p_%s"), l))),
              paste0("norm_counts_", dfDesign$sample.id),
              paste0("DEseq2NormalizedReadCounts_", dfDesign$sample.id),
              paste0("lg2_avg_", dfDesign$sample.id), names(pc_cols),
              c("row_id", "gene_id", "gene_name", "CoVar", "CoVarOrder", "aboveCutOff", "DEseq2RV",
                "avgCountsPerGenePerSample", "logFC_cut_off", "count_cut_off", "row_names"))
missing <- setdiff(expected, colnames(wide))
if (length(missing)) stop("viewer column contract violated, missing: ", paste(missing, collapse = ", "))
if (anyDuplicated(colnames(wide))) stop("duplicated column names in the wide table")
if (any(grepl("[^A-Za-z0-9_]", colnames(wide)))) stop("non [A-Za-z0-9_] characters in wide-table column names")
cat(sprintf("wide table: %d genes x %d columns; viewer column contract satisfied (%d expected columns present)\n",
            nrow(wide), ncol(wide), length(expected)))

write.table(wide, file.path(WORK, paste0(PROJECT_ID, ".gene.table.tsv")),
            sep = "\t", row.names = FALSE, quote = FALSE)
dge_summary <- do.call(rbind, summary_rows)
write.table(dge_summary, file.path(WORK, "dge_summary.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
writeLines(expected, file.path(WORK, "viewer_contract_expected_columns.txt"))

params <- list(date = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), de_engine = "DESeq2",
               DESeq2_version = as.character(packageVersion("DESeq2")),
               counts_file = file.path(PROJECT, "data", "rsem.count.txt"),
               counts_rounding = "round() of RSEM expected counts",
               shrinkage = "per comparison, see dge_summary.tsv shrinkage_route (model table betaPrior)",
               shrinkage_type_if_betaPrior_FALSE = shrink_type_post,
               count_cut_off = count_cut_off, count_filter = "rowSums(counts) >= 10, all samples, then again per fit",
               padj = padj_cut, log2fc_cut_off = "none",
               n_top_variable_genes = n_top, pca = "prcomp on vst(blind=TRUE) of the top variable genes, centred, not scaled",
               n_genes_in = length(keep), n_genes_kept = nrow(counts),
               per_comparison_normalisation = !any(as_flag(dfModel$normalizeAllSamplesTogether)),
               lrt = "DESeq(test='LRT', reduced = model table reducedModel) on the samples of each LRT_ column",
               pca_percent_variance = setNames(as.list(round(100 * pvar[1:10], 3)), paste0("PC", 1:10)),
               viewer_contract_columns = length(expected))
jsonlite::write_json(params, file.path(WORK, "deseq2_parameters.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
writeLines(capture.output(sessionInfo()), file.path(WORK, "deseq2_sessionInfo.txt"))
cat("DONE\n")
