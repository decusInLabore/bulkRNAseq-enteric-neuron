## biologic_connection.R - the ONE resolver for the internal bioLOGIC database connection details
## (skill bulkRNAseq-main-build-biologic-website; copied unchanged into modules that must stand alone,
## e.g. bulkRNAseq-main-category-enrichment/scripts/biologic_connection.R - keep the copies identical).
##
## Internal connection details (db_host, db_port, db_user, pwd_file) are NOT stored in the git repository.
## The analysis settings record carries the placeholder "LOCAL_CONFIG" and the project-relative path of an
## untracked local config file (biologic$local_config, default envs/local_connections/biologic_db.local.json):
##   {"db_host": "<bioLOGIC DB host>", "db_port": <port>, "db_user": "<DB user>", "pwd_file": "<password file>"}
## (file mode 600, folder mode 700). Resolution per key: (a) an explicit value in settings$biologic that is not a
## placeholder, (b) the local config file, (c) stop with instructions - ask the analyst; never guess, search other
## projects or hard-code.
##
##   conn <- bl_connection(settings, project_root)        # list(db_host, db_port, db_user, pwd_file)
##   con  <- bl_db_connect(conn, dbname = "operational")  # DBI connection; the password is never printed
##
## The password itself is read from conn$pwd_file only at connect time and never printed, logged or written.

BL_CONNECTION_KEYS <- c("db_host", "db_port", "db_user", "pwd_file")
BL_LOCAL_CONFIG_DEFAULT <- file.path("envs", "local_connections", "biologic_db.local.json")

bl_is_placeholder <- function(x) {
  is.null(x) || length(x) == 0 || all(is.na(x)) ||
    (is.character(x) && (trimws(x[1]) %in% c("", "LOCAL_CONFIG", "ASK") || grepl("^<.*>$", trimws(x[1]))))
}

bl_connection_missing_message <- function(project_root, cfg_path) {
  sprintf(paste0(
    "Internal bioLOGIC connection details (db_host, db_port, db_user, pwd_file) are not stored in this repository. ",
    "If you are an internal BABS user re-purposing this code, ask the analyst for them and write them to %s (chmod 600) ",
    "- see bulkRNAseq-main-build-biologic-website/README.md.%s"),
    cfg_path,
    if (nzchar(project_root)) "" else " (project root unknown: set RN_PROJECT or pass project_root)")
}

## settings: the full analysis settings list (or its $biologic element); project_root: the project folder
## (default: env RN_PROJECT). local_config: optional override of the config path, absolute or project-relative
## (default: env BIOLOGIC_LOCAL_CONFIG, then settings$biologic$local_config, then BL_LOCAL_CONFIG_DEFAULT).
bl_connection <- function(settings, project_root = Sys.getenv("RN_PROJECT"), local_config = NULL) {
  b <- if (!is.null(settings$biologic)) settings$biologic else settings
  if (is.null(project_root) || length(project_root) == 0 || is.na(project_root)) project_root <- ""
  if (is.null(local_config) || !nzchar(local_config)) local_config <- Sys.getenv("BIOLOGIC_LOCAL_CONFIG", "")
  if (!nzchar(local_config)) local_config <- if (!bl_is_placeholder(b$local_config)) b$local_config else BL_LOCAL_CONFIG_DEFAULT
  cfg_path <- if (grepl("^/", local_config)) local_config else file.path(project_root, local_config)

  out <- setNames(vector("list", length(BL_CONNECTION_KEYS)), BL_CONNECTION_KEYS)
  for (k in BL_CONNECTION_KEYS) if (!bl_is_placeholder(b[[k]])) out[[k]] <- b[[k]]          # (a) explicit values
  need <- BL_CONNECTION_KEYS[vapply(out, bl_is_placeholder, logical(1))]
  if (length(need)) {
    if (!file.exists(cfg_path)) stop(bl_connection_missing_message(project_root, cfg_path), call. = FALSE)
    loc <- jsonlite::fromJSON(cfg_path, simplifyVector = TRUE)                                   # (b) local config
    for (k in need) if (!bl_is_placeholder(loc[[k]])) out[[k]] <- loc[[k]]
    still <- BL_CONNECTION_KEYS[vapply(out, bl_is_placeholder, logical(1))]
    if (length(still)) stop(sprintf("%s Missing in the local config: %s.",                        # (c) stop
                                    bl_connection_missing_message(project_root, cfg_path),
                                    paste(still, collapse = ", ")), call. = FALSE)
  }
  out$db_port <- as.integer(out$db_port)
  if (!file.exists(out$pwd_file))
    stop(sprintf("The password file named in the local bioLOGIC config (%s) is not visible here (missing, or not bound into the container). Ask the analyst.",
                 cfg_path), call. = FALSE)
  out
}

## password of a resolved connection (first tab-separated field of the first line of pwd_file);
## never print, log or write the result
bl_password <- function(conn) {
  l <- readLines(conn$pwd_file, warn = FALSE, n = 1)
  trimws(strsplit(l, "\t", fixed = TRUE)[[1]][1])
}

## DBI connection from a resolved connection list (dbname optional)
bl_db_connect <- function(conn, dbname = NULL) {
  args <- list(RMySQL::MySQL(), host = conn$db_host, port = conn$db_port, user = conn$db_user,
               password = bl_password(conn))
  if (!is.null(dbname)) args$dbname <- dbname
  do.call(DBI::dbConnect, args)
}
