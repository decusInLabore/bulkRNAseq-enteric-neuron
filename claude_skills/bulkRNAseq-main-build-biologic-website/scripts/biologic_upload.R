## biologic_upload.R - upload the tables built by biologic_tables.R, add the project categories to the lab
## categories table, write the operational rows and create the read-only R-download account
## (skill bulkRNAseq-main-build-biologic-website). Every change is appended to <out_dir>/operational_db_changes.json
## (undo record). Connection details come from bl_connection() (biologic_connection.R: untracked local config,
## never stored in the repository); the database password is read from the file it names and never printed.
suppressMessages({library(DBI); library(RMySQL); library(jsonlite); library(data.table)})

if (!exists("bl_connection")) {   # the drivers source biologic_connection.R first; fall back to the sibling file
  .bl_here <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) NULL)
  if (!is.null(.bl_here) && file.exists(file.path(.bl_here, "biologic_connection.R"))) source(file.path(.bl_here, "biologic_connection.R"))
  if (!exists("bl_connection")) stop("source biologic_connection.R (same folder) before biologic_upload.R")
}
## resolved connection of this run (explicit settings values, else the untracked local config, else stop)
bl_conn <- function(cfg) {
  if (is.null(cfg$conn)) bl_connection(cfg$s, Sys.getenv("RN_PROJECT", dirname(cfg$data_dir))) else cfg$conn
}
bl_pwd <- function(cfg) bl_password(bl_conn(cfg))
bl_con <- function(cfg, db) {
  con <- bl_db_connect(bl_conn(cfg), dbname = db)
  dbExecute(con, "SET NAMES utf8"); con
}
bl_log <- function(cfg, what, ...) {
  f <- file.path(cfg$out_dir, "operational_db_changes.json")
  L <- if (file.exists(f)) fromJSON(f, simplifyVector = FALSE) else list()
  L[[length(L) + 1]] <- c(list(time = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), action = what), list(...))
  writeLines(toJSON(L, auto_unbox = TRUE, pretty = TRUE, null = "null"), f)
}

## objects this skill created earlier for the same project (undo log) - a rerun after a failure may recreate them
bl_own <- function(cfg, action) {
  f <- file.path(cfg$out_dir, "operational_db_changes.json")
  if (!file.exists(f)) return(list())
  Filter(function(e) identical(e$action, action), fromJSON(f, simplifyVector = FALSE))
}
bl_own_tables <- function(cfg) vapply(bl_own(cfg, "table_created"), function(e) paste0(e$db, ".", e$table), "")

## Column types by range, not by maximum alone: biologicSeqTools2::inferDBcategories gives DECIMAL(6,5) to any
## column whose maximum is <= 1, which clips negative values below -9.99999 (e.g. log2 fold changes).
bl_types <- function(df) {
  ty <- vapply(names(df), function(n) {
    x <- df[[n]]
    if (is.logical(x)) return("TINYINT(1) NULL DEFAULT NULL")
    if (is.numeric(x)) {
      a <- suppressWarnings(max(abs(x[is.finite(x)]))); if (!is.finite(a)) a <- 0
      if (is.integer(x) || all(x[is.finite(x)] == round(x[is.finite(x)]))) return(if (a < 2e9) "INT(11) NULL DEFAULT NULL" else "BIGINT(20) NULL DEFAULT NULL")
      if (a < 10) return("DECIMAL(10,6) NULL DEFAULT NULL")
      if (a < 1e4) return("DECIMAL(12,4) NULL DEFAULT NULL")
      return("DECIMAL(16,2) NULL DEFAULT NULL")
    }
    m <- suppressWarnings(max(nchar(as.character(x)), na.rm = TRUE)); if (!is.finite(m)) m <- 1
    if (m <= 255) sprintf("VARCHAR(%d) CHARACTER SET utf8 COLLATE utf8_general_ci NULL DEFAULT NULL", max(10, min(255, m + 10))) else "TEXT CHARACTER SET utf8 COLLATE utf8_general_ci"
  }, "")
  ty
}

## create a NEW table (refuses to overwrite unless replace = TRUE, in which case the old table is copied to
## <table>_bak<stamp> first), insert in chunks, index the id columns, read back the row count
## No NA reaches the viewer's main table: the last step before the upload fills them.
##   *_padj_* columns: NA -> 1 (untested genes, e.g. independent filtering, must never pass a padj filter;
##                     their lg10p is already 0 by the volcano 0/0 rule)
##   other numeric:    NA -> 0 (stat, lg2BaseMean, cluster_order/cluster_id outside the heatmap set, ...)
##   text:             NA -> "" (hgnc_symbol without a homologue, gene_description)
bl_fill_na <- function(df) {
  n <- c(padj = 0L, numeric = 0L, text = 0L)
  for (cc in names(df)) {
    w <- is.na(df[[cc]]); if (!any(w)) next
    if (is.numeric(df[[cc]]) || is.logical(df[[cc]])) {
      if (grepl("_padj_", cc)) { df[[cc]][w] <- 1; n["padj"] <- n["padj"] + sum(w) }
      else { df[[cc]][w] <- 0; n["numeric"] <- n["numeric"] + sum(w) }
    } else { df[[cc]] <- as.character(df[[cc]]); df[[cc]][w] <- ""; n["text"] <- n["text"] + sum(w) }
  }
  stopifnot(!anyNA(df))
  attr(df, "na_filled") <- n
  df
}

bl_upload_table <- function(cfg, df, table, db = cfg$s$biologic$primDataDB, index = NULL, replace = FALSE, force = FALSE,
                            fill_na = FALSE) {
  if (fill_na) {
    df <- bl_fill_na(df); f <- attr(df, "na_filled")
    message(sprintf("%s: NA filled - padj->1: %d, numeric->0: %d, text->'': %d", table, f["padj"], f["numeric"], f["text"]))
    bl_log(cfg, "na_filled", table = table, padj_to_1 = f[["padj"]], numeric_to_0 = f[["numeric"]], text_to_empty = f[["text"]])
  }
  con <- bl_con(cfg, db); on.exit(dbDisconnect(con))
  if (!force && dbExistsTable(con, table) && paste0(db, ".", table) %in% bl_own_tables(cfg)) {
    n0 <- dbGetQuery(con, sprintf("SELECT COUNT(*) n FROM `%s`", table))$n
    if (n0 == nrow(df)) { message(sprintf("%s.%s: already uploaded by this skill (%d rows) - kept", db, table, n0)); return(invisible(n0)) }
    dbExecute(con, sprintf("DROP TABLE `%s`", table))      # created by an earlier, failed run of this skill
    bl_log(cfg, "table_dropped_for_rerun", db = db, table = table)
  }
  if (dbExistsTable(con, table)) {
    if (!replace) stop("table ", db, ".", table, " exists - refusing to overwrite (replace = TRUE backs it up first)")
    b <- paste0(table, "_bak", format(Sys.time(), "%Y%m%d%H%M"))
    dbExecute(con, sprintf("RENAME TABLE `%s` TO `%s`", table, b)); bl_log(cfg, "table_backup", db = db, table = table, backup = b)
  }
  df$row_names <- NULL; df <- cbind(df, row_names = seq_len(nrow(df)))
  stopifnot(all(nchar(names(df)) <= 64), !anyDuplicated(tolower(names(df))))
  ty <- bl_types(df); ty["row_names"] <- "BIGINT(20) NOT NULL"
  dbExecute(con, sprintf("CREATE TABLE `%s` (%s, PRIMARY KEY (`row_names`)) ENGINE=InnoDB DEFAULT CHARSET=utf8", table,
                         paste(sprintf("`%s` %s", names(ty), ty), collapse = ", ")))
  bl_log(cfg, "table_created", db = db, table = table, undo = sprintf("DROP TABLE `%s`.`%s`", db, table))
  for (s in split(seq_len(nrow(df)), ceiling(seq_len(nrow(df)) / 2000)))
    dbWriteTable(con, table, df[s, , drop = FALSE], append = TRUE, row.names = FALSE)
  for (ix in intersect(index, names(df))) {
    len <- if (grepl("^TEXT", ty[ix])) "(100)" else ""     # prefix only for TEXT: a prefix on a shorter VARCHAR is an error
    dbExecute(con, sprintf("ALTER TABLE `%s` ADD INDEX `idx_%s` (`%s`%s)", table, ix, ix, len))
  }
  n <- dbGetQuery(con, sprintf("SELECT COUNT(*) n FROM `%s`", table))$n
  stopifnot(n == nrow(df)); message(sprintf("%s.%s: %d rows, %d columns", db, table, n, ncol(df)))
  invisible(n)
}

## project categories -> lab categories table (house function; returns the cat_id of each set)
bl_add_project_categories <- function(cfg, sets) {
  b <- cfg$s$biologic; cn <- bl_conn(cfg); db.pwd <<- bl_password(cn)     # the house function reads a global db.pwd in one of its connections
  ids <- vapply(names(sets), function(n) {
    id <- biologicSeqTools2::add.category.to.lab.reference.table.hs(
      host = cn$db_host, port = cn$db_port, pwd = db.pwd, user = cn$db_user,
      cat.ref.db = cfg$w$reference_category_db, cat.ref.db.table = b$lab_categories_table,
      gene.vector = sets[[n]], gene.id = cfg$ids[1], mm.hs.conversion.file = cfg$homologene,
      cat_name = n, cat_type = paste0("temp_", cfg$project_id), data_source = cfg$w$lab,
      comments_1 = "", comments_2 = "", new.lab.category.table = FALSE,
      cat.description.db = "internal_categories", cat.description.db.table = "category_description",
      cat.description.text = gsub("_", " ", n), lab.name = cfg$lab_name)
    as.character(id)
  }, "")
  bl_log(cfg, "project_categories_added", db = cfg$w$reference_category_db, table = b$lab_categories_table,
         cat_ids = as.list(ids), undo = sprintf("DELETE FROM `%s`.`%s` WHERE cat_id IN (%s)", cfg$w$reference_category_db,
                                               b$lab_categories_table, paste(sprintf("'%s'", ids), collapse = ",")))
  rm(db.pwd, envir = .GlobalEnv); ids
}

## read-only MySQL account for the R-download block of the report
bl_r_access_user <- function(cfg, access_file) {
  acc <- read.delim(access_file, stringsAsFactors = FALSE); u <- acc$username[1]; p <- acc$pass[1]
  con <- bl_con(cfg, "mysql"); on.exit(dbDisconnect(con))
  ex <- dbGetQuery(con, sprintf("SELECT User FROM mysql.user WHERE User = %s AND Host = '10.%%'", dbQuoteString(con, u)))
  if (nrow(ex) == 0) {
    dbExecute(con, sprintf("CREATE USER %s@'10.%%' IDENTIFIED BY %s", dbQuoteString(con, u), dbQuoteString(con, p)))
    bl_log(cfg, "mysql_user_created", user = paste0(u, "@10.%"), undo = sprintf("DROP USER '%s'@'10.%%'", u))
  }
  T <- cfg$w$tables; db <- cfg$s$biologic$primDataDB
  for (t in c(T$design, T$main, T$counts, T$pca))
    dbExecute(con, sprintf("GRANT SELECT ON `%s`.`%s` TO %s@'10.%%'", db, t, dbQuoteString(con, u)))
  dbExecute(con, sprintf("GRANT SELECT ON `%s`.* TO %s@'10.%%'", cfg$w$reference_category_db, dbQuoteString(con, u)))
  bl_log(cfg, "mysql_grants", user = paste0(u, "@10.%"), tables = list(T$design, T$main, T$counts, T$pca),
         reference_db = cfg$w$reference_category_db)
  invisible(u)
}

## the whole upload: categories -> rebuild category table with their ids -> data tables -> operational rows
## -> R account. Refuses to start if the experiment or any of its tables exists already.
## stage = "data" stops after the five tables (separate analyst approval of the operational writes); a later
## stage = "all" run reuses the logged categories and tables and continues with the operational rows.
bl_run_upload <- function(cfg, stage = "all") {
  T0 <- cfg$w$tables; con <- bl_con(cfg, cfg$s$biologic$primDataDB)
  ex <- dbGetQuery(con, sprintf("SHOW TABLES LIKE '%s\\_%%'", cfg$project_id))[[1]]; dbDisconnect(con)
  op <- bl_con(cfg, "operational")
  e <- dbGetQuery(op, sprintf("SELECT id FROM experiments WHERE experiment_code = %s", dbQuoteString(op, cfg$project_id))); dbDisconnect(op)
  own <- sub("^[^.]*\\.", "", bl_own_tables(cfg)); ex <- setdiff(ex, own)
  prev_op <- bl_own(cfg, "operational_rows")
  if (nrow(e) && length(prev_op) && prev_op[[length(prev_op)]]$experiment_id %in% e$id) e <- e[0, , drop = FALSE]
  if (length(ex) || nrow(e)) stop("project already present (tables: ", paste(ex, collapse = ", "), "; experiments: ", nrow(e),
                                  ") - this skill run creates a NEW project; use the replace procedure in SKILL.md")
  T <- bl_build_all(cfg)
  prev <- bl_own(cfg, "project_categories_added")
  ids <- if (length(prev)) unlist(prev[[length(prev)]]$cat_ids) else {
    ids <- bl_add_project_categories(cfg, T$project_sets); bl_log_category_descriptions(cfg, ids); ids }
  stopifnot(all(names(T$project_sets) %in% names(ids)))
  T <- bl_build_all(cfg, project_cat_ids = ids); bl_write_all(T, cfg)
  sym <- cfg$ids[1]; aln <- cfg$ids[2]
  bl_upload_table(cfg, T$gene, T0$main, index = c(aln, sym, "hgnc_symbol", "cluster_order"), fill_na = TRUE)
  bl_upload_table(cfg, T$design, T0$design, index = "sample_id")
  bl_upload_table(cfg, T$pca, T0$pca, index = "sample_id")
  bl_upload_table(cfg, T$counts, T0$counts, index = c(aln, sym))
  bl_upload_table(cfg, T$categories, T0$categories, index = c("cat_id", "cat_group"))
  if (identical(stage, "data")) { message("stage data complete: categories + five tables; operational rows not written"); return(invisible(NULL)) }
  eid <- if (length(prev_op)) prev_op[[length(prev_op)]]$experiment_id else bl_set_operational(cfg, T$settings, bl_report_html(cfg, T$gene))
  bl_users_permissions(cfg, eid)
  bl_r_access_user(cfg, file.path(dirname(cfg$out_dir), "project_access", "project_access.txt"))
  message("upload complete; experiment id ", eid)
}

## R-download check as the read-only account (what a reader of the report does)
bl_verify_r_access <- function(cfg, access_file) {
  acc <- read.delim(access_file, stringsAsFactors = FALSE); b <- cfg$s$biologic; T <- cfg$w$tables; cn <- bl_conn(cfg)
  con <- dbConnect(RMySQL::MySQL(), user = acc$username[1], password = acc$pass[1], host = cn$db_host,
                   port = cn$db_port, dbname = b$primDataDB); on.exit(dbDisconnect(con))
  res <- sapply(c(design = T$design, main = T$main, counts = T$counts, pca = T$pca), function(t)
    dbGetQuery(con, sprintf("SELECT COUNT(*) n FROM `%s`", t))$n)
  d <- dbGetQuery(con, sprintf("SELECT sample_id FROM `%s`", T$design))
  m <- dbGetQuery(con, sprintf("SELECT * FROM `%s` WHERE `%s` = %s", T$main, cfg$ids[1], dbQuoteString(con, cfg$s$exploratory$genes_of_interest[1])))
  ok_cols <- all(paste0("norm_counts_", d$sample_id) %in% names(m))
  out <- list(rows = as.list(res), norm_counts_columns_match_design = ok_cols,
              example_gene_found = nrow(m) == 1)
  writeLines(toJSON(out, auto_unbox = TRUE, pretty = TRUE), file.path(cfg$out_dir, "r_access_check.json")); print(out)
}

## replace selected tables of a live project after a correction (e.g. TABLES="main"): the tables are rebuilt from the
## current analysis records, the live table is renamed <table>_bak<stamp> (logged), the new one created and indexed.
## Table-level grants are stored by name, so the read-only account keeps its access. Settings JSON and operational
## rows are not touched - rerun the build and compare settings.json if column names changed.
bl_replace_tables <- function(cfg, which) {
  prev <- bl_own(cfg, "project_categories_added")
  ids <- if (length(prev)) unlist(prev[[length(prev)]]$cat_ids) else NULL
  T <- bl_build_all(cfg, project_cat_ids = ids); bl_write_all(T, cfg)
  T0 <- cfg$w$tables; sym <- cfg$ids[1]; aln <- cfg$ids[2]
  idx <- list(main = c(aln, sym, "hgnc_symbol", "cluster_order"), design = "sample_id", pca = "sample_id",
              counts = c(aln, sym), categories = c("cat_id", "cat_group"))
  dat <- list(main = T$gene, design = T$design, pca = T$pca, counts = T$counts, categories = T$categories)
  for (w in which) bl_upload_table(cfg, dat[[w]], T0[[w]], index = idx[[w]], replace = TRUE, force = TRUE,
                                   fill_na = (w == "main"))
  invisible(T)
}

## the house function may also write a description row per new category into internal_categories.category_description:
## record what is there for the new cat_ids (with an undo statement), so the undo log is complete
bl_log_category_descriptions <- function(cfg, ids) {
  con <- bl_con(cfg, "internal_categories"); on.exit(dbDisconnect(con))
  r <- tryCatch(dbGetQuery(con, sprintf("SELECT COUNT(*) n FROM category_description WHERE cat_id IN (%s)",
                                        paste(sprintf("'%s'", ids), collapse = ","))), error = function(e) NULL)
  if (is.null(r)) { message("internal_categories.category_description not readable by cat_id - not logged"); return(invisible(NULL)) }
  message("category description rows for the new sets: ", r$n)
  if (r$n > 0) bl_log(cfg, "category_descriptions_added", db = "internal_categories", table = "category_description", n = r$n,
                      undo = sprintf("DELETE FROM `internal_categories`.`category_description` WHERE cat_id IN (%s)",
                                     paste(sprintf("'%s'", ids), collapse = ",")))
  invisible(r$n)
}
