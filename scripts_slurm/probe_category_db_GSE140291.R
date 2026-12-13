## probe_category_db_GSE140291.R - READ-ONLY check of the bioLOGIC category database from a compute node:
## reachability, location and layout of the lab categories table, presence of the module's reference collections.
suppressPackageStartupMessages({ library(DBI); library(RMySQL); library(jsonlite) })
PROJECT <- Sys.getenv("RN_PROJECT")
settings <- jsonlite::read_json(file.path(PROJECT, "scripts/bulkRNAseq-enteric-neuron/design/GSE140291.analysis.settings.json"), simplifyVector = TRUE)
s <- settings$biologic
BL_HELPER <- file.path(PROJECT, "scripts/bulkRNAseq-enteric-neuron/claude_skills/bulkRNAseq-main-build-biologic-website/scripts/biologic_connection.R")
source(BL_HELPER)
CONN <- bl_connection(settings, PROJECT)   # untracked local config; stops with instructions when missing
con <- bl_db_connect(CONN)   # password read from CONN$pwd_file, never printed
cat("connected via bl_connection() (keys resolved:", paste(names(CONN), collapse = ", "), ")\n")
dbs <- dbGetQuery(con, "SHOW DATABASES")[[1]]
cat("databases visible:", length(dbs), "| vpl_data:", "vpl_data" %in% dbs, "| reference_categories_db_new:", "reference_categories_db_new" %in% dbs, "\n")
for (db in intersect(c(s$primDataDB, "reference_categories_db_new"), dbs)) {
  tb <- dbGetQuery(con, sprintf("SHOW TABLES FROM `%s`", db))[[1]]
  hit <- grep("categor|mysigdb", tb, value = TRUE, ignore.case = TRUE)
  cat(sprintf("\n[%s] %d tables; category-like (%d): %s\n", db, length(tb), length(hit), paste(head(hit, 60), collapse = ", ")))
  if (s$lab_categories_table %in% tb) {
    cols <- dbGetQuery(con, sprintf("SHOW COLUMNS FROM `%s`.`%s`", db, s$lab_categories_table))
    n <- dbGetQuery(con, sprintf("SELECT COUNT(*) AS n FROM `%s`.`%s`", db, s$lab_categories_table))$n
    cat(sprintf("  %s.%s: %d rows; columns: %s\n", db, s$lab_categories_table, n, paste(cols$Field, collapse = ", ")))
    ex <- dbGetQuery(con, sprintf("SELECT cat_id, cat_name, cat_type, cat_item_size, LEFT(mgi_symbol, 80) AS mgi FROM `%s`.`%s` LIMIT 5", db, s$lab_categories_table))
    print(ex)
    ty <- dbGetQuery(con, sprintf("SELECT cat_type, COUNT(*) AS n FROM `%s`.`%s` GROUP BY cat_type", db, s$lab_categories_table))
    print(ty)
  }
}
need <- c("mysigdb_h_hallmarks", "mysigdb_c2_KEGG", "mysigdb_c2_REACTOME", "mysigdb_c2_biocarta",
          "mysigdb_c2_1329_canonical_pathways", "mysigdb_c5_BP", "mysigdb_c5_MF", "mysigdb_c5_CC", "mysigdb_c3_TF_targets", "ag_lab_categories")
if ("reference_categories_db_new" %in% dbs) {
  tb <- dbGetQuery(con, "SHOW TABLES FROM reference_categories_db_new")[[1]]
  cat("\nmodule collections present in reference_categories_db_new:\n"); print(setNames(need %in% tb, need))
}
dbDisconnect(con); cat("PROBE DONE\n")
