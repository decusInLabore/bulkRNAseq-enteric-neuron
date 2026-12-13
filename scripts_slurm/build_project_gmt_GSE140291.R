#!/usr/bin/env Rscript
## build_project_gmt_GSE140291.R - export the bioLOGIC gene categories this project uses
## (skill bulkRNAseq-main-category-enrichment). READ-ONLY on the database (SELECT / SHOW only).
## Set identifier of the GMT = cat_id, description = cat_name. Collections: the module's mouse default set
## from reference_categories_db_new plus the project lab categories table named in the analysis settings
## (biologic$lab_categories_table = sc_lab_categories; located in reference_categories_db_new, checked below).
suppressPackageStartupMessages({ library(DBI); library(RMySQL); library(jsonlite) })
PROJECT    <- Sys.getenv("RN_PROJECT"); PROJECT_ID <- "GSE140291"
REPO_NAME  <- "bulkRNAseq-enteric-neuron"
OUT        <- file.path(PROJECT, "workdir", "01_main_analysis", "categories")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
settings <- jsonlite::read_json(file.path(PROJECT, "scripts", REPO_NAME, "design",
                                          paste0(PROJECT_ID, ".analysis.settings.json")), simplifyVector = TRUE)
source(file.path(PROJECT, "scripts", REPO_NAME, "claude_skills", "bulkRNAseq-main-build-biologic-website",
                 "scripts", "biologic_connection.R"))
CONN <- bl_connection(settings, PROJECT)   # untracked local config; stops with instructions when missing
LAB_TABLE <- settings$biologic$lab_categories_table
CAT_DB <- "reference_categories_db_new"
collections <- c("mysigdb_h_hallmarks", "mysigdb_c2_KEGG", "mysigdb_c2_REACTOME", "mysigdb_c2_biocarta",
                 "mysigdb_c2_1329_canonical_pathways", "mysigdb_c5_BP", "mysigdb_c5_MF", "mysigdb_c5_CC",
                 "mysigdb_c3_TF_targets", "ag_lab_categories", LAB_TABLE)
con <- bl_db_connect(CONN, dbname = CAT_DB)   # password read from CONN$pwd_file, never echoed, logged or written
## (no on.exit: the script is source()d, where a top-level on.exit fires immediately)
cat("connected to", CAT_DB, "(connection details from the untracked local config)\n")
tabs <- dbGetQuery(con, "SHOW TABLES")[[1]]
missing_tabs <- setdiff(collections, tabs)
if (length(missing_tabs)) stop("collections missing from ", CAT_DB, ": ", paste(missing_tabs, collapse = ", "))
cat("lab table", LAB_TABLE, "found in", CAT_DB, "\n")
cat("other lab tables matching the Pachnis viewer prefix (info only, not used):",
    paste(grep("^vp", tabs, value = TRUE), collapse = ", "), "\n")

## gene universe of this project's counts matrix, to report symbol coverage per collection
genes_proj <- unique(read.delim(file.path(PROJECT, "data", "rsem.count.txt"), check.names = FALSE,
                                stringsAsFactors = FALSE)$gene_name)

gmt_lines <- character(0); index <- list(); seen <- character(0)
for (tb in collections) {
  d <- dbGetQuery(con, sprintf("SELECT cat_id, cat_name, cat_type, cat_item_size, mgi_symbol FROM `%s`", tb))
  d <- d[!is.na(d$cat_id) & nzchar(d$cat_id), ]
  dup <- d$cat_id %in% seen | duplicated(d$cat_id); d <- d[!dup, ]
  genes <- strsplit(ifelse(is.na(d$mgi_symbol), "", d$mgi_symbol), ";", fixed = TRUE)
  genes <- lapply(genes, function(g) { g <- trimws(g); unique(g[nzchar(g) & !is.na(g) & g != "NA"]) })
  keep  <- lengths(genes) >= 5 & lengths(genes) <= 2000
  nm    <- gsub("[\t\r\n]", " ", d$cat_name)
  gmt_lines <- c(gmt_lines, vapply(which(keep), function(i) paste(c(d$cat_id[i], nm[i], genes[[i]]), collapse = "\t"), ""))
  seen <- c(seen, d$cat_id)
  index[[tb]] <- data.frame(cat_id = d$cat_id[keep], cat_name = nm[keep], cat_type = d$cat_type[keep],
                            collection = tb, n_genes = lengths(genes)[keep],
                            n_genes_in_project = vapply(genes[keep], function(g) sum(g %in% genes_proj), 1L),
                            stringsAsFactors = FALSE)
  cat(sprintf("%-38s %6d sets, %6d usable (5-2000 genes); median symbol match to the counts matrix %.0f%%\n", tb,
              nrow(d), sum(keep), 100 * median(index[[tb]]$n_genes_in_project / index[[tb]]$n_genes)))
}
dbDisconnect(con)
gmt <- file.path(OUT, paste0(PROJECT_ID, ".projectGmtFile.gmt"))
writeLines(gmt_lines, gmt)
idx <- do.call(rbind, index); rownames(idx) <- NULL
write.table(idx, file.path(OUT, paste0(PROJECT_ID, ".category_index.tsv")), sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("written %s: %d sets over %d collections\n", gmt, length(gmt_lines), length(index)))
jsonlite::write_json(list(date = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), connection = "untracked local config (biologic$local_config)",
                          database = CAT_DB, lab_categories_table = LAB_TABLE, collections = names(index),
                          sets_per_collection = as.list(vapply(index, nrow, 1L)),
                          n_sets = length(gmt_lines), min_set_size = 5, max_set_size = 2000, gene_id = "mgi_symbol",
                          access = "read-only (SHOW TABLES, SELECT)"),
                     file.path(OUT, "category_export_parameters.json"), auto_unbox = TRUE, pretty = TRUE)
cat("DONE\n")
