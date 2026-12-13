#!/usr/bin/env Rscript
## build_project_gmt_GSE140291.R - export the bioLOGIC gene categories this project uses
## (skill bulkRNAseq-main-category-enrichment).
## The set identifier of the GMT is the cat_id, so every category link in the report can be built
## from the file itself; the human-readable cat_name is kept as the GMT description field.
suppressPackageStartupMessages({ library(DBI); library(RMySQL); library(jsonlite) })

PROJECT    <- Sys.getenv("RN_PROJECT")
PROJECT_ID <- "GSE140291"
REPO_NAME  <- "bulkRNAseq-enteric-neuron"   # repo folder under <project>/scripts/
OUT        <- file.path(PROJECT, "workdir", "01_main_analysis", "categories")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

settings <- jsonlite::read_json(file.path(PROJECT, "scripts", REPO_NAME, "design",
                                          paste0(PROJECT_ID, ".analysis.settings.json")), simplifyVector = TRUE)
## connection details: never in the repository - resolved from the untracked local config by bl_connection()
## (biologic_connection.R in this module's scripts/; stops with instructions when the config is missing)
source(file.path(PROJECT, "scripts", REPO_NAME, "claude_skills", "bulkRNAseq-main-category-enrichment",
                 "scripts", "biologic_connection.R"))
CONN <- bl_connection(settings, PROJECT)

## collections exported for a mouse study: hallmarks, curated pathways, GO, TF targets and the lab sets
collections <- c("mysigdb_h_hallmarks", "mysigdb_c2_KEGG", "mysigdb_c2_REACTOME", "mysigdb_c2_biocarta",
                 "mysigdb_c2_1329_canonical_pathways", "mysigdb_c5_BP", "mysigdb_c5_MF", "mysigdb_c5_CC",
                 "mysigdb_c3_TF_targets", "ag_lab_categories", "<lab>_lab_categories")   # <lab>: ASK (bioLOGIC lab categories table)

con <- bl_db_connect(CONN, dbname = "reference_categories_db_new")   # password read from CONN$pwd_file, never echoed
on.exit(dbDisconnect(con), add = TRUE)
cat("connected to the category database (connection details from the untracked local config)\n")

gmt_lines <- character(0); index <- list()
for (tb in collections) {
  q <- sprintf("SELECT cat_id, cat_name, cat_type, cat_item_size, mgi_symbol FROM `%s`", tb)
  d <- tryCatch(dbGetQuery(con, q), error = function(e) { message("skipping ", tb, ": ", e$message); NULL })
  if (is.null(d) || !nrow(d)) next
  genes <- strsplit(gsub("^;", "", d$mgi_symbol), ";", fixed = TRUE)
  genes <- lapply(genes, function(g) unique(g[nzchar(g) & !is.na(g)]))
  keep  <- lengths(genes) >= 5 & lengths(genes) <= 2000        # fGSEA-usable set sizes
  gmt_lines <- c(gmt_lines, vapply(which(keep), function(i)
      paste(c(d$cat_id[i], d$cat_name[i], genes[[i]]), collapse = "\t"), ""))
  index[[tb]] <- data.frame(cat_id = d$cat_id[keep], cat_name = d$cat_name[keep],
                            cat_type = d$cat_type[keep], collection = tb,
                            n_genes = lengths(genes)[keep], stringsAsFactors = FALSE)
  cat(sprintf("%-38s %5d sets, %5d usable\n", tb, nrow(d), sum(keep)))
}
gmt <- file.path(OUT, paste0(PROJECT_ID, ".projectGmtFile.gmt"))
writeLines(gmt_lines, gmt)
idx <- do.call(rbind, index)
write.table(idx, file.path(OUT, paste0(PROJECT_ID, ".category_index.tsv")),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("written %s: %d sets over %d collections\n", gmt, length(gmt_lines), length(index)))
jsonlite::write_json(list(date = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), connection = "untracked local config (biologic$local_config)",
                          database = "reference_categories_db_new", collections = names(index),
                          n_sets = length(gmt_lines), min_set_size = 5, max_set_size = 2000,
                          gene_id = "mgi_symbol"),
                     file.path(OUT, "category_export_parameters.json"), auto_unbox = TRUE, pretty = TRUE)
cat("DONE\n")
