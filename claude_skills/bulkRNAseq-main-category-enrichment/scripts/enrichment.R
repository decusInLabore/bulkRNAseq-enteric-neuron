#!/usr/bin/env Rscript
## enrichment_GSE140291.R - hypergeometric and fGSEA category enrichment
## (skill bulkRNAseq-main-category-enrichment). Every result row keeps its cat_id, so the report can
## build a working bioLOGIC category link from the table alone.
suppressPackageStartupMessages({ library(fgsea); library(jsonlite); library(data.table) })

PROJECT    <- Sys.getenv("RN_PROJECT"); PROJECT_ID <- "GSE140291"
REPO_NAME  <- "bulkRNAseq-enteric-neuron"   # repo folder under <project>/scripts/
DESIGN     <- file.path(PROJECT, "scripts", REPO_NAME, "design")
WORK       <- file.path(PROJECT, "workdir", "01_main_analysis")
CAT        <- file.path(WORK, "categories"); ENR <- file.path(WORK, "enrichment")
dir.create(ENR, recursive = TRUE, showWarnings = FALSE)

settings <- jsonlite::read_json(file.path(DESIGN, paste0(PROJECT_ID, ".analysis.settings.json")),
                                simplifyVector = TRUE)
padj_cut <- as.numeric(settings$thresholds$padj)
dfModel  <- read.delim(file.path(DESIGN, "model.table.txt"), stringsAsFactors = FALSE)
dge_rows <- dfModel[dfModel$type == "DGE", ]

pathways <- gmtPathways(file.path(CAT, paste0(PROJECT_ID, ".projectGmtFile.gmt")))
idx <- read.delim(file.path(CAT, paste0(PROJECT_ID, ".category_index.tsv")), stringsAsFactors = FALSE)
cat(sprintf("%d categories loaded\n", length(pathways)))
MINSIZE <- 15; MAXSIZE <- 500

annotate <- function(d) {
  m <- match(d$cat_id, idx$cat_id)
  d$cat_name <- idx$cat_name[m]; d$collection <- idx$collection[m]
  d
}

fg_all <- list(); hg_all <- list()
for (i in seq_len(nrow(dge_rows))) {
  cmpID <- dge_rows$comparisonID[i]; cmp <- dge_rows$comparison[i]
  n <- as.integer(sub("^comp_", "", cmpID))
  de <- read.delim(file.path(WORK, "dge", sprintf("%s.%s.dge.tsv", PROJECT_ID, cmpID)),
                   stringsAsFactors = FALSE)
  de <- de[nzchar(de$gene_name) & !is.na(de$log2FoldChange), ]
  de <- de[!duplicated(de$gene_name), ]

  ## ---- fGSEA ----
  ## Ranking: the Wald statistic, which weights each gene by how well its change is measured.
  ## The shrunken fold change is kept as a second ranking so the two can be compared; ranking on
  ## fold change alone calls implausibly many sets significant in this dataset.
  rank_stat <- setNames(de$stat, de$gene_name)
  rank_stat <- sort(rank_stat[is.finite(rank_stat)], decreasing = TRUE)
  rank_lfc  <- setNames(de$log2FoldChange, de$gene_name)
  rank_lfc  <- sort(rank_lfc[is.finite(rank_lfc)], decreasing = TRUE)
  set.seed(42)
  fg <- as.data.frame(fgsea(pathways = pathways, stats = rank_stat,
                            minSize = MINSIZE, maxSize = MAXSIZE, eps = 0))
  set.seed(42)
  fg_lfc <- as.data.frame(fgsea(pathways = pathways, stats = rank_lfc,
                                minSize = MINSIZE, maxSize = MAXSIZE, eps = 0))
  cat(sprintf("%s ranking comparison: stat %d sets padj<%.2f | logFC %d sets padj<%.2f\n",
              cmpID, sum(fg$padj < padj_cut, na.rm = TRUE), padj_cut,
              sum(fg_lfc$padj < padj_cut, na.rm = TRUE), padj_cut))
  m2 <- match(fg$pathway, fg_lfc$pathway)
  fg$NES_logFC_ranking  <- fg_lfc$NES[m2]
  fg$padj_logFC_ranking <- fg_lfc$padj[m2]
  fg$leadingEdge <- vapply(fg$leadingEdge, function(x) paste(head(x, 50), collapse = ";"), "")
  names(fg)[names(fg) == "pathway"] <- "cat_id"
  fg <- annotate(fg); fg$comparisonID <- cmpID; fg$comparison <- cmp
  fg <- fg[order(fg$padj, -abs(fg$NES)), ]
  write.table(fg, file.path(ENR, sprintf("fgsea_%s.tsv", cmpID)), sep = "\t", row.names = FALSE, quote = FALSE)
  fg_all[[cmpID]] <- fg
  cat(sprintf("%s fGSEA: %d sets tested, %d with padj < %.2f\n", cmpID, nrow(fg),
              sum(fg$padj < padj_cut, na.rm = TRUE), padj_cut))

  ## ---- hypergeometric test on the significant genes ----
  universe <- de$gene_name
  sig_up   <- de$gene_name[!is.na(de$padj) & de$padj < padj_cut & de$log2FoldChange > 0]
  sig_dn   <- de$gene_name[!is.na(de$padj) & de$padj < padj_cut & de$log2FoldChange < 0]
  for (dir in c("up", "down", "any")) {
    genes <- switch(dir, up = sig_up, down = sig_dn, any = c(sig_up, sig_dn))
    if (!length(genes)) {
      cat(sprintf("%s hypergeometric %-4s: no significant genes - no test run\n", cmpID, dir)); next
    }
    inuniv <- lapply(pathways, function(p) intersect(p, universe))
    sizes  <- lengths(inuniv)
    use    <- sizes >= MINSIZE & sizes <= MAXSIZE
    ov     <- vapply(inuniv[use], function(p) length(intersect(p, genes)), 0L)
    k <- length(genes); N <- length(universe); K <- sizes[use]
    pval <- phyper(ov - 1, K, N - K, k, lower.tail = FALSE)
    d <- data.frame(cat_id = names(inuniv)[use], overlap = ov, set_size = K,
                    n_genes = k, universe = N,
                    expected = k * K / N, fold_enrichment = ifelse(K > 0, (ov / k) / (K / N), NA_real_),
                    pvalue = pval, padj = p.adjust(pval, "BH"),
                    direction = dir, comparisonID = cmpID, comparison = cmp,
                    genes = vapply(inuniv[use], function(p) paste(intersect(p, genes), collapse = ";"), ""),
                    stringsAsFactors = FALSE)
    d <- annotate(d); d <- d[d$overlap > 0, ]; d <- d[order(d$pvalue), ]
    write.table(d, file.path(ENR, sprintf("hypergeometric_%s_%s.tsv", cmpID, dir)),
                sep = "\t", row.names = FALSE, quote = FALSE)
    hg_all[[paste(cmpID, dir)]] <- d
    cat(sprintf("%s hypergeometric %-4s: %d genes, %d sets with padj < %.2f\n",
                cmpID, dir, k, sum(d$padj < padj_cut, na.rm = TRUE), padj_cut))
  }
}

saveRDS(list(fgsea = fg_all, hypergeometric = hg_all), file.path(ENR, "enrichment_results.rds"))
jsonlite::write_json(list(date = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"),
                          fgsea_version = as.character(packageVersion("fgsea")),
                          n_categories = length(pathways), min_set_size = MINSIZE, max_set_size = MAXSIZE,
                          ranking = "Wald statistic, decreasing; shrunken log2FC ranking kept as a comparison column", seed = 42,
                          hypergeometric_universe = "genes tested in that comparison with a gene symbol"),
                     file.path(ENR, "enrichment_parameters.json"), auto_unbox = TRUE, pretty = TRUE)
cat("DONE\n")
