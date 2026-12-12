#!/usr/bin/env Rscript
## enrichment_GSE140291.R - hypergeometric and fGSEA category enrichment (skill bulkRNAseq-main-category-enrichment).
## Every result row keeps its cat_id and a bioLOGIC category link (shape verified on another project; does not
## resolve until GSE140291 is uploaded). Gene lists: padj < 0.05 split by the sign of log2FC - no log2FC cut-off.
suppressPackageStartupMessages({ library(fgsea); library(jsonlite); library(data.table); library(BiocParallel); library(ggplot2) })
PROJECT <- Sys.getenv("RN_PROJECT"); PROJECT_ID <- "GSE140291"
REPO_NAME <- "bulkRNAseq-enteric-neuron"
DESIGN <- file.path(PROJECT, "scripts", REPO_NAME, "design")
WORK <- file.path(PROJECT, "workdir", "01_main_analysis")
CAT <- file.path(WORK, "categories"); ENR <- file.path(WORK, "enrichment"); FIG <- file.path(WORK, "figures")
dir.create(ENR, recursive = TRUE, showWarnings = FALSE); dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
settings <- jsonlite::read_json(file.path(DESIGN, paste0(PROJECT_ID, ".analysis.settings.json")), simplifyVector = TRUE)
padj_cut <- as.numeric(settings$thresholds$padj)
VIEWER <- sprintf("https://biologic.crick.ac.uk/%s/category-view/", settings$biologic$viewer_short_name)
dfModel <- read.delim(file.path(DESIGN, "model.table.txt"), stringsAsFactors = FALSE)
dge_rows <- dfModel[dfModel$type == "DGE", ]
NCPU <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
BPP <- if (NCPU > 1) MulticoreParam(NCPU) else SerialParam()

pathways <- gmtPathways(file.path(CAT, paste0(PROJECT_ID, ".projectGmtFile.gmt")))
idx <- read.delim(file.path(CAT, paste0(PROJECT_ID, ".category_index.tsv")), stringsAsFactors = FALSE, quote = "")
stopifnot(!anyDuplicated(names(pathways)), all(names(pathways) %in% idx$cat_id))
cat(sprintf("%d categories loaded; %d CPUs\n", length(pathways), NCPU))
MINSIZE <- 15; MAXSIZE <- 500; STRICT_P <- 0.01; STRICT_NES <- 2

annotate <- function(d) {
  m <- match(d$cat_id, idx$cat_id)
  d$cat_name <- idx$cat_name[m]; d$cat_type <- idx$cat_type[m]; d$collection <- idx$collection[m]
  d$category_link <- paste0(VIEWER, d$cat_id); d
}
fg_all <- list(); hg_all <- list(); summ <- list()
for (i in seq_len(nrow(dge_rows))) {
  cmpID <- dge_rows$comparisonID[i]; cmp <- dge_rows$comparison[i]
  de <- read.delim(file.path(WORK, "dge", sprintf("%s.%s.dge.tsv", PROJECT_ID, cmpID)), stringsAsFactors = FALSE)
  de <- de[!is.na(de$gene_name) & nzchar(de$gene_name) & !is.na(de$log2FoldChange) & !is.na(de$stat), ]
  de <- de[order(de$pvalue), ]; de <- de[!duplicated(de$gene_name), ]   # keep the best-measured row per symbol

  ## ---- fGSEA: Wald statistic ranking; shrunken log2FC ranking as comparison column ----
  rank_stat <- sort(setNames(de$stat, de$gene_name)[is.finite(de$stat)], decreasing = TRUE)
  rank_lfc  <- sort(setNames(de$log2FoldChange, de$gene_name)[is.finite(de$log2FoldChange)], decreasing = TRUE)
  set.seed(42)
  fg <- as.data.frame(fgsea(pathways = pathways, stats = rank_stat, minSize = MINSIZE, maxSize = MAXSIZE, eps = 0, BPPARAM = BPP))
  set.seed(42)
  fg_lfc <- as.data.frame(fgsea(pathways = pathways, stats = rank_lfc, minSize = MINSIZE, maxSize = MAXSIZE, eps = 0, BPPARAM = BPP))
  m2 <- match(fg$pathway, fg_lfc$pathway)
  fg$NES_logFC_ranking <- fg_lfc$NES[m2]; fg$padj_logFC_ranking <- fg_lfc$padj[m2]
  fg$leadingEdge_n <- lengths(fg$leadingEdge)
  fg$leadingEdge <- vapply(fg$leadingEdge, function(x) paste(head(x, 50), collapse = ";"), "")
  names(fg)[names(fg) == "pathway"] <- "cat_id"
  fg <- annotate(fg); fg$comparisonID <- cmpID; fg$comparison <- cmp
  fg$significant <- !is.na(fg$padj) & fg$padj < padj_cut
  fg <- fg[order(-fg$significant, -abs(fg$NES)), ]           # significant first, then by effect size
  fwrite(fg, file.path(ENR, sprintf("fgsea_%s.tsv", cmpID)), sep = "\t", quote = FALSE)
  fg_all[[cmpID]] <- fg
  n_sig <- sum(fg$significant); n_up <- sum(fg$significant & fg$NES > 0); n_dn <- sum(fg$significant & fg$NES < 0)
  n_strict <- sum(!is.na(fg$padj) & fg$padj < STRICT_P & abs(fg$NES) > STRICT_NES)
  n_sig_lfc <- sum(fg_lfc$padj < padj_cut, na.rm = TRUE)
  cat(sprintf("%-7s fGSEA: %5d tested | padj<%.2f %5d (NES+ %d / NES- %d) | strict %d | logFC ranking %d\n",
              cmpID, nrow(fg), padj_cut, n_sig, n_up, n_dn, n_strict, n_sig_lfc))

  ## ---- hypergeometric on padj < 0.05 genes, split by sign ----
  universe <- de$gene_name
  sig_up <- de$gene_name[!is.na(de$padj) & de$padj < padj_cut & de$log2FoldChange > 0]
  sig_dn <- de$gene_name[!is.na(de$padj) & de$padj < padj_cut & de$log2FoldChange < 0]
  inuniv <- lapply(pathways, function(p) p[p %in% universe]); sizes <- lengths(inuniv)
  use <- sizes >= MINSIZE & sizes <= MAXSIZE
  hg_n <- c(up = NA, down = NA, any = NA)
  for (dir in c("up", "down", "any")) {
    genes <- switch(dir, up = sig_up, down = sig_dn, any = c(sig_up, sig_dn))
    if (!length(genes)) { cat(sprintf("%-7s hypergeometric %-4s: no significant genes - no test run\n", cmpID, dir)); next }
    ovg <- lapply(inuniv[use], function(p) p[p %in% genes]); ov <- lengths(ovg)
    k <- length(genes); N <- length(universe); K <- sizes[use]
    pval <- phyper(ov - 1, K, N - K, k, lower.tail = FALSE)
    d <- data.frame(cat_id = names(inuniv)[use], overlap = ov, set_size = K, n_genes = k, universe = N,
                    expected = k * K / N, fold_enrichment = (ov / k) / (K / N), pvalue = pval, padj = p.adjust(pval, "BH"),
                    direction = dir, comparisonID = cmpID, comparison = cmp,
                    genes = vapply(ovg, paste, "", collapse = ";"), stringsAsFactors = FALSE)
    n_tested <- nrow(d)
    d <- annotate(d); d$significant <- d$padj < padj_cut; d <- d[d$overlap > 0, ]
    d <- d[order(-d$significant, -d$fold_enrichment), ]
    fwrite(d, file.path(ENR, sprintf("hypergeometric_%s_%s.tsv", cmpID, dir)), sep = "\t", quote = FALSE)
    hg_all[[paste(cmpID, dir)]] <- d; hg_n[dir] <- sum(d$significant)
    cat(sprintf("%-7s hypergeometric %-4s: %5d genes, %5d sets tested, %4d padj<%.2f\n", cmpID, dir, k, n_tested, hg_n[dir], padj_cut))
  }
  summ[[cmpID]] <- data.frame(comparisonID = cmpID, comparison = cmp, genes_ranked = length(rank_stat),
      n_up_genes = length(sig_up), n_down_genes = length(sig_dn),
      fgsea_sets_tested = nrow(fg), fgsea_sig = n_sig, fgsea_sig_NESpos = n_up, fgsea_sig_NESneg = n_dn,
      fgsea_strict_padj0.01_absNES2 = n_strict, fgsea_sig_logFC_ranking = n_sig_lfc,
      hyper_up_sig = hg_n[["up"]], hyper_down_sig = hg_n[["down"]], hyper_any_sig = hg_n[["any"]], padj_cut = padj_cut)
}
S <- do.call(rbind, summ)
fwrite(S, file.path(ENR, "enrichment_summary.tsv"), sep = "\t", quote = FALSE)
saveRDS(list(fgsea = fg_all, hypergeometric = hg_all), file.path(ENR, "enrichment_results.rds"))

## diagnostic: fGSEA p-value distribution per comparison (breadth of the result, not a discovery claim)
pd <- rbindlist(lapply(fg_all, function(x) data.table(comparison = paste(x$comparisonID[1], x$comparison[1]), pval = x$pval)))
pd$comparison <- factor(pd$comparison, levels = unique(pd$comparison))
p <- ggplot(pd, aes(pval)) + geom_histogram(breaks = seq(0, 1, 0.025), fill = "#3264B9") + facet_wrap(~comparison, ncol = 4, scales = "free_y") +
  labs(title = "fGSEA nominal p-value distribution per comparison",
       subtitle = sprintf("%d project categories, set size %d-%d, ranking: Wald statistic", length(pathways), MINSIZE, MAXSIZE),
       x = "nominal p", y = "categories") + theme_bw(base_size = 9)
for (ext in c("png", "pdf")) ggsave(file.path(FIG, sprintf("%s.fgsea_pvalue_distribution.%s", PROJECT_ID, ext)), p, width = 11, height = 7, dpi = 200)

jsonlite::write_json(list(date = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), fgsea_version = as.character(packageVersion("fgsea")),
    n_categories = length(pathways), min_set_size = MINSIZE, max_set_size = MAXSIZE, eps = 0, seed = 42,
    ranking = "Wald statistic, decreasing; shrunken log2FC ranking kept as comparison columns",
    gene_lists = "padj < 0.05 split by sign of log2FC (no log2FC cut-off); 'any' = union",
    hypergeometric_universe = "genes tested in that comparison with a gene symbol (deduplicated, best p per symbol)",
    padj = padj_cut, strict_breadth = sprintf("padj < %.2f and |NES| > %d", STRICT_P, STRICT_NES),
    category_link = paste0(VIEWER, "<cat_id>"), link_status = "shape verified on an uploaded project (module record 2026-12-02); not resolvable until GSE140291 is uploaded"),
  file.path(ENR, "enrichment_parameters.json"), auto_unbox = TRUE, pretty = TRUE)
cat("DONE\n")
