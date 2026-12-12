#!/usr/bin/env Rscript
## deseq2_analysis_GSE140291.R - differential expression, variance stabilisation and PCA.
## Runs inside the project apptainer image on a compute node; writes every table the report reads.
## DESeq2 is called directly (no doDGE / doLRT helpers), following the DESeq2 vignette.
suppressPackageStartupMessages({
  library(DESeq2); library(jsonlite); library(matrixStats)
})

PROJECT    <- Sys.getenv("RN_PROJECT")
PROJECT_ID <- "GSE140291"
REPO_NAME  <- "bulkRNAseq-enteric-neuron"   # repo folder under <project>/scripts/
DESIGN     <- file.path(PROJECT, "scripts", REPO_NAME, "design")
WORK       <- file.path(PROJECT, "workdir", "01_main_analysis")
dir.create(file.path(WORK, "dge"),  recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(WORK, "gsea"), recursive = TRUE, showWarnings = FALSE)

settings <- jsonlite::read_json(file.path(DESIGN, paste0(PROJECT_ID, ".analysis.settings.json")),
                                simplifyVector = TRUE)
dfDesign <- read.delim(file.path(DESIGN, "design.table.txt"), stringsAsFactors = FALSE)
dfModel  <- read.delim(file.path(DESIGN, "model.table.txt"),  stringsAsFactors = FALSE)
padj_cut <- as.numeric(settings$thresholds$padj)
n_top    <- as.integer(settings$exploratory$n_top_variable_genes)

## ---------------------------------------------------------------- counts ----
raw <- read.delim(file.path(PROJECT, "data", "rsem.count.txt"), stringsAsFactors = FALSE,
                  check.names = FALSE)
stopifnot(identical(colnames(raw)[1:2], c("gene_id", "gene_name")))
stopifnot(identical(colnames(raw)[-(1:2)], dfDesign$sample.id))   # design order, never positional
annot  <- raw[, 1:2]
counts <- as.matrix(raw[, -(1:2)]); rownames(counts) <- raw$gene_id
counts <- round(counts)                      # RSEM expected counts are not integers
storage.mode(counts) <- "integer"

## pre-filter as in the DESeq2 vignette: drop genes with almost no information
count_cut_off <- 10
keep   <- rowSums(counts) >= count_cut_off
counts <- counts[keep, ]; annot <- annot[keep, ]
cat(sprintf("genes: %d kept of %d (rowSums >= %d)\n", nrow(counts), length(keep), count_cut_off))

colData <- data.frame(row.names = dfDesign$sample.id, dfDesign, check.names = FALSE)

## ------------------------------------------------- all-sample normalisation ----
## one object over all samples: normalised counts, variance stabilisation, PCA, variability
dds_all <- DESeqDataSetFromMatrix(counts, colData, design = ~ sample.group)
dds_all <- estimateSizeFactors(dds_all)
norm_counts <- counts(dds_all, normalized = TRUE)
vsd <- vst(dds_all, blind = TRUE)
vst_mat <- assay(vsd)

write.table(data.frame(gene_id = rownames(norm_counts), annot[, "gene_name", drop = FALSE],
                       norm_counts, check.names = FALSE),
            file.path(WORK, "normalised_counts.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(data.frame(gene_id = rownames(vst_mat), annot[, "gene_name", drop = FALSE],
                       vst_mat, check.names = FALSE),
            file.path(WORK, "vst.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

## coefficient of variation, and the most variable genes used by PCA and the heatmaps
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
dfPCA <- data.frame(sample_id = rownames(pca$x), sample_group = dfDesign$sample.group,
                    dataseries = dfDesign$dataseries, pca$x, check.names = FALSE)
write.table(dfPCA, file.path(WORK, "pca_samples.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(data.frame(PC = paste0("PC", seq_along(pvar)), percent_variance = 100 * pvar),
            file.path(WORK, "pca_variance.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(data.frame(gene_id = rownames(pca$rotation), pca$rotation[, 1:min(5, ncol(pca$rotation))],
                       check.names = FALSE),
            file.path(WORK, "pca_loadings.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

## per-gene regression of expression on each PC score, vectorised (viewer columns contrast_P_*)
n_pc <- min(5, ncol(pca$x))
pc_cols <- list()
Y <- vst_mat                                  # genes x samples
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
  pc_cols[[sprintf("contrast_P_lg10p_PCA%d", k)]]       <- -log10(pmax(padj, .Machine$double.xmin))   # unsigned
}

## ------------------------------------------------------- Wald per comparison ----
## Each comparison is fitted on its own samples, as the model table declares
## (normalizeAllSamplesTogether = FALSE): subset, set the reference level, fit, shrink.
shrink_type <- if (requireNamespace("apeglm", quietly = TRUE)) "apeglm" else "normal"
cat("lfcShrink type:", shrink_type, "\n")

wide <- data.frame(gene_id = rownames(counts), gene_name = annot$gene_name,
                   stringsAsFactors = FALSE, check.names = FALSE)
dge_rows <- dfModel[dfModel$type == "DGE", ]
summary_rows <- list()

for (i in seq_len(nrow(dge_rows))) {
  cmpID <- dge_rows$comparisonID[i]; cmp <- dge_rows$comparison[i]
  n     <- as.integer(sub("^comp_", "", cmpID))
  tags  <- dfDesign[[cmpID]]
  sel   <- which(nzchar(tags))
  num   <- unique(tags[grepl("^1_", tags)]); ref <- unique(tags[grepl("^2_", tags)])
  stopifnot(length(num) == 1, length(ref) == 1)
  cd    <- colData[sel, , drop = FALSE]
  cd$condition <- factor(tags[sel], levels = c(ref, num))     # reference first: positive logFC = "1_" group
  dds <- DESeqDataSetFromMatrix(counts[, sel], cd, design = ~ condition)
  dds <- dds[rowSums(counts(dds)) >= count_cut_off, ]
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, contrast = c("condition", num, ref), alpha = padj_cut)
  shr <- lfcShrink(dds, coef = resultsNames(dds)[2], type = shrink_type, quiet = TRUE)

  out <- data.frame(gene_id = rownames(res),
                    gene_name = annot$gene_name[match(rownames(res), rownames(counts))],
                    baseMean = res$baseMean, log2FoldChange = shr$log2FoldChange,
                    lfcSE = shr$lfcSE, stat = res$stat, pvalue = res$pvalue, padj = res$padj,
                    comparison = cmp, stringsAsFactors = FALSE)
  write.table(out, file.path(WORK, "dge", sprintf("%s.%s.dge.tsv", PROJECT_ID, cmpID)),
              sep = "\t", row.names = FALSE, quote = FALSE)

  ## ranked list for GSEA: shrunken logFC, ties broken by the Wald statistic
  rnk <- out[!is.na(out$log2FoldChange) & nzchar(out$gene_name), c("gene_name", "log2FoldChange")]
  rnk <- rnk[order(-rnk$log2FoldChange), ]
  rnk <- rnk[!duplicated(rnk$gene_name), ]
  write.table(rnk, file.path(WORK, "gsea", sprintf("contrast_%d_logFC_%s.rnk", n, cmp)),
              sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)

  m <- match(wide$gene_id, out$gene_id)
  wide[[sprintf("contrast_%d_lg2BaseMean_%s", n, cmp)]] <- log2(out$baseMean[m] + 1)
  wide[[sprintf("contrast_%d_logFC_%s",       n, cmp)]] <- out$log2FoldChange[m]
  wide[[sprintf("contrast_%d_stat_%s",        n, cmp)]] <- out$stat[m]
  wide[[sprintf("contrast_%d_padj_%s",        n, cmp)]] <- out$padj[m]
  wide[[sprintf("contrast_%d_lg10p_%s",       n, cmp)]] <-
      -log10(pmax(out$padj[m], .Machine$double.xmin))   # unsigned: the viewer's volcano y axis (house definition)

  sig <- sum(out$padj < padj_cut, na.rm = TRUE)
  summary_rows[[cmpID]] <- data.frame(comparisonID = cmpID, comparison = cmp,
      numerator = sub("^1_", "", num), reference = sub("^2_", "", ref),
      n_numerator = sum(tags == num), n_reference = sum(tags == ref),
      genes_tested = sum(!is.na(out$padj)), significant = sig,
      up = sum(out$padj < padj_cut & out$log2FoldChange > 0, na.rm = TRUE),
      down = sum(out$padj < padj_cut & out$log2FoldChange < 0, na.rm = TRUE))
  cat(sprintf("%s %-30s tested %6d  significant %5d\n", cmpID, cmp, sum(!is.na(out$padj)), sig))
}

## ------------------------------------------------------------------- LRT ----
lrt_rows <- dfModel[dfModel$type == "LRT", ]
for (i in seq_len(nrow(lrt_rows))) {
  lrtID <- lrt_rows$comparisonID[i]
  tags  <- dfDesign[[lrtID]]
  sel   <- which(nzchar(tags))
  cd    <- colData[sel, , drop = FALSE]
  cd$condition <- factor(tags[sel])
  dds <- DESeqDataSetFromMatrix(counts[, sel], cd, design = ~ condition)
  dds <- dds[rowSums(counts(dds)) >= count_cut_off, ]
  dds <- DESeq(dds, test = "LRT", reduced = ~ 1, quiet = TRUE)
  res <- results(dds, alpha = padj_cut)
  out <- data.frame(gene_id = rownames(res),
                    gene_name = annot$gene_name[match(rownames(res), rownames(counts))],
                    baseMean = res$baseMean, stat = res$stat, pvalue = res$pvalue, padj = res$padj,
                    model = lrtID, stringsAsFactors = FALSE)
  write.table(out, file.path(WORK, "dge", sprintf("%s.%s.lrt.tsv", PROJECT_ID, lrtID)),
              sep = "\t", row.names = FALSE, quote = FALSE)
  m <- match(wide$gene_id, out$gene_id)
  wide[[sprintf("contrast_L_lg2BaseMean_%s", lrtID)]] <- log2(out$baseMean[m] + 1)
  wide[[sprintf("contrast_L_padj_%s",        lrtID)]] <- out$padj[m]
  wide[[sprintf("contrast_L_lg10p_%s",       lrtID)]] <- -log10(pmax(out$padj[m], .Machine$double.xmin))
  cat(sprintf("%s significant %d\n", lrtID, sum(out$padj < padj_cut, na.rm = TRUE)))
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
wide$logFC_cut_off <- as.numeric(settings$thresholds$log2fc_for_highlighting)
wide$count_cut_off <- count_cut_off
wide$row_id    <- seq_len(nrow(wide))
wide$row_names <- seq_len(nrow(wide))

## lg10p must be unsigned (viewer volcano y axis) - core rule 9 of the skill
lg10p_cols <- grep("_lg10p_", colnames(wide), value = TRUE)
neg <- lg10p_cols[vapply(lg10p_cols, function(cc) any(wide[[cc]] < 0, na.rm = TRUE), TRUE)]
if (length(neg)) stop("lg10p columns must be >= 0 (unsigned -log10 padj); negative values in: ", paste(neg, collapse = ", "))
write.table(wide, file.path(WORK, paste0(PROJECT_ID, ".gene.table.tsv")),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(do.call(rbind, summary_rows), file.path(WORK, "dge_summary.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

## --------------------------------------------- check against the viewer contract ----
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
cat(sprintf("wide table: %d genes x %d columns; contract satisfied\n", nrow(wide), ncol(wide)))

params <- list(date = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), de_engine = "DESeq2",
               DESeq2_version = as.character(packageVersion("DESeq2")),
               shrinkage = shrink_type, count_cut_off = count_cut_off, padj = padj_cut,
               n_top_variable_genes = n_top, n_genes_in = length(keep), n_genes_kept = nrow(counts),
               per_comparison_normalisation = TRUE)
jsonlite::write_json(params, file.path(WORK, "deseq2_parameters.json"), auto_unbox = TRUE, pretty = TRUE)
writeLines(capture.output(sessionInfo()), file.path(WORK, "deseq2_sessionInfo.txt"))
cat("DONE\n")
