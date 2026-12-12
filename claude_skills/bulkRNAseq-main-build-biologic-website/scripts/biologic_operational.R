## biologic_operational.R - the rows in the `operational` database that make an experiment appear on the
## bioLOGIC site (skill bulkRNAseq-main-build-biologic-website):
##   experiments  (experiment_code = project id, project_id = operational.projects.id)
##   settings     (experiment_settings = the website settings JSON)
##   reports      (the Report tab text, HTML)
##   users        (SSO accounts: local_auth 0, empty password) - only created when missing
##   permissions  (user_id, authable_type 'experiments', authable_id = experiments.id, type READ|WRITE)
## One transaction for the experiment rows; read back afterwards; every insert is logged with its undo statement.

## "Custom heatmaps" paragraph of the Report tab (default in every new report; bl_update_report adds it to an
## existing one). Example genes: the three most variable genes of the experiment, so the example always works.
bl_report_heatmap_paragraph <- function(cfg, gene) {
  site <- cfg$w$site_url; pid <- cfg$project_id; sym <- cfg$ids[1]
  species <- if (grepl("^mgi", sym)) "mouse" else if (grepl("^hgnc", sym)) "human" else ""
  ex <- gene[[sym]][order(gene$CoVarOrder)]; ex <- head(ex[!is.na(ex) & nzchar(ex) & !grepl("^ENS[A-Z]*G[0-9]", ex)], 3)   # symbols only, no Ensembl ids
  url <- sprintf("%s/%s/category-view?category_type=Create%%20heat%%20map", site, pid)
  paste0(
    '<p data-section="custom-heatmaps"><strong>Custom heatmaps</strong></p>',
    '<p>You can draw a heatmap of your own gene list for this experiment in the CategoryView section, under ',
    '<a href="', url, '">Create heat map</a>. Paste the genes into the input box in either of two ways: ',
    'as a comma-separated list of gene symbols, for example copied from a paper (<em>', paste(ex, collapse = ", "), '</em>), ',
    'or as a column copied straight from an Excel file (one gene symbol per row). Use official ', species,
    ' gene symbols. The heatmap shows, for every sample, the normalised read count relative to the average of that gene ',
    'over all samples (log2 scale: red above, blue below the gene average).</p>')
}

bl_report_html <- function(cfg, gene) {
  w <- cfg$w; pid <- cfg$project_id; site <- w$site_url
  tab <- function(f) sprintf('<li><a href="%s/mdata/%s/html/%s">%s</a></li>', site, pid, f, sub("\\.html$", "", f))
  lfc <- grep("^contrast_1_logFC_", names(gene), value = TRUE)[1]
  lp  <- grep("^contrast_1_lg10p_", names(gene), value = TRUE)[1]
  bm  <- grep("^contrast_1_lg2BaseMean_", names(gene), value = TRUE)[1]
  sc  <- function(x, y) sprintf("%s/%s/scatterplot?x_axis=%s&y_axis=%s", site, pid, x, y)
  paste0(
    "<p><strong>Overview</strong></p><p>", w$short_description, " ", w$main_question, "</p>",
    "<p><strong>Where to start</strong></p><ul>", paste(vapply(w$tabs, tab, ""), collapse = ""), "</ul>",
    "<p>The <a href=\"", site, "/mdata/", pid, "/html/Main_Analysis.html\">Main_Analysis</a> tab is the full report: ",
    "design, quality control, principal components, differential expression, enrichment, methods and the R code that ",
    "downloads every table of this experiment. Excel versions of all result tables are linked from its figure and table legends.</p>",
    "<p><strong>Gene-level views</strong></p><ul>",
    "<li>GeneView: expression of a single gene in every sample.</li>",
    "<li>2D Scatterplot: for example the <a href=\"", sc(lfc, lp), "\">volcano plot</a> and the <a href=\"", sc(bm, lfc),
    "\">MA plot</a> of the first comparison; every column of the result table can be chosen as an axis.</li>",
    "<li>VennView: overlaps of the gene lists of the comparisons, with sliders for fold change and adjusted p-value.</li>",
    "<li>CategoryView: gene sets with heatmaps; your own gene list can be turned into a heatmap under ",
    "<a href=\"", site, "/", pid, "/category-view?category_type=Create%20heat%20map\">Create heat map</a>.</li></ul>",
    bl_report_heatmap_paragraph(cfg, gene),
    "<p><strong>Please note</strong></p><p>Scatterplots and heatmaps show the most variable genes to keep loading times ",
    "short. All figures have their own URL: select text in this report, press the pin icon and paste a plot URL to link ",
    "to it, then press [Update] to save. Analysis records and code: ", cfg$s$reproducibility$git_repo_url %||% "", ".</p>")
}

bl_set_operational <- function(cfg, settings_json, report_html) {
  w <- cfg$w; op <- bl_con(cfg, "operational"); on.exit(dbDisconnect(op))
  q <- function(x) as.character(dbQuoteString(op, as.character(x)))
  stopifnot(jsonlite::validate(settings_json))
  pr <- dbGetQuery(op, sprintf("SELECT id, name FROM projects WHERE id = %d", as.integer(w$operational_project_id)))
  if (nrow(pr) != 1) stop("operational.projects id ", w$operational_project_id, " not found")
  dbBegin(op)
  eid <- tryCatch({
    dbExecute(op, sprintf("INSERT INTO experiments (name, project_id, experiment_code, main_question, description, lab, lead_scientist, created_at, updated_at) VALUES (%s, %d, %s, %s, %s, %s, %s, NOW(), NOW())",
      q(w$experiment_name), as.integer(w$operational_project_id), q(cfg$project_id), q(w$main_question),
      q(w$short_description), q(w$lab), q(w$lead_scientist)))
    eid <- dbGetQuery(op, "SELECT LAST_INSERT_ID() id")$id
    dbExecute(op, sprintf("INSERT INTO settings (experiment_code, experiment_settings, created_at, updated_at) VALUES (%s, %s, NOW(), NOW())",
                          q(cfg$project_id), q(settings_json)))
    sid <- dbGetQuery(op, "SELECT LAST_INSERT_ID() id")$id
    dbExecute(op, sprintf("INSERT INTO reports (experiment_id, content, created_at, updated_at) VALUES (%d, %s, NOW(), NOW())", eid, q(report_html)))
    rid <- dbGetQuery(op, "SELECT LAST_INSERT_ID() id")$id
    dbCommit(op)
    bl_log(cfg, "operational_rows", experiment_id = eid, settings_id = sid, report_id = rid, project = pr$name,
           undo = list(sprintf("DELETE FROM reports WHERE id = %d", rid), sprintf("DELETE FROM settings WHERE id = %d", sid),
                       sprintf("DELETE FROM experiments WHERE id = %d", eid)))
    eid
  }, error = function(e) { dbRollback(op); stop("rolled back: ", conditionMessage(e)) })
  rb <- dbGetQuery(op, sprintf("SELECT e.id, e.name, e.project_id, e.experiment_code, LENGTH(s.experiment_settings) settings_chars FROM experiments e JOIN settings s ON s.experiment_code = e.experiment_code WHERE e.id = %d", eid))
  print(rb); eid
}

bl_users_permissions <- function(cfg, eid) {
  op <- bl_con(cfg, "operational"); on.exit(dbDisconnect(op))
  q <- function(x) as.character(dbQuoteString(op, as.character(x)))
  U <- cfg$w$users; if (is.data.frame(U)) U <- split(U, seq_len(nrow(U)))
  for (u in U) {
    r <- dbGetQuery(op, sprintf("SELECT id FROM users WHERE LOWER(email) = LOWER(%s)", q(u$email)))
    if (nrow(r) == 0) {
      dbExecute(op, sprintf("INSERT INTO users (email, name, password, local_auth, superuser, created_at, updated_at, password_reset_token, password_reset_timestamp) VALUES (%s, %s, '', 0, 0, NOW(), NOW(), '', NOW())",
                            q(u$email), q(u$name)))
      uid <- dbGetQuery(op, "SELECT LAST_INSERT_ID() id")$id
      bl_log(cfg, "user_created", user_id = uid, email = u$email, undo = sprintf("DELETE FROM users WHERE id = %d", uid))
    } else uid <- r$id[1]
    p <- dbGetQuery(op, sprintf("SELECT id FROM permissions WHERE user_id = %d AND authable_type = 'experiments' AND authable_id = %d AND type = %s", uid, eid, q(u$permission)))
    if (nrow(p) == 0) {
      dbExecute(op, sprintf("INSERT INTO permissions (user_id, authable_id, authable_type, type, created_at, updated_at) VALUES (%d, %d, 'experiments', %s, NOW(), NOW())", uid, eid, q(u$permission)))
      pid <- dbGetQuery(op, "SELECT LAST_INSERT_ID() id")$id
      bl_log(cfg, "permission_granted", permission_id = pid, user_id = uid, email = u$email, type = u$permission,
             experiment_id = eid, undo = sprintf("DELETE FROM permissions WHERE id = %d", pid))
    }
  }
  print(dbGetQuery(op, sprintf("SELECT u.email, p.type FROM permissions p JOIN users u ON u.id = p.user_id WHERE p.authable_type = 'experiments' AND p.authable_id = %d", eid)))
}
`%||%` <- function(a, b) if (is.null(a) || !length(a)) b else a


## Add the "Custom heatmaps" paragraph to the Report text of an existing experiment. The current content is
## kept (it may have been edited on the site): the paragraph goes before "Please note" (else at the end);
## a paragraph from an earlier run is replaced, nothing happens if it is already up to date. Logged with the previous content as undo.
bl_update_report <- function(cfg, gene) {
  op <- bl_con(cfg, "operational"); on.exit(dbDisconnect(op))
  q <- function(x) as.character(dbQuoteString(op, as.character(x)))
  r <- dbGetQuery(op, sprintf("SELECT r.id, r.content FROM reports r JOIN experiments e ON e.id = r.experiment_id WHERE e.experiment_code = %s", q(cfg$project_id)))
  if (nrow(r) != 1) stop("expected one report row for ", cfg$project_id, ", found ", nrow(r))
  old <- r$content[1]
  para <- bl_report_heatmap_paragraph(cfg, gene)
  if (grepl('data-section="custom-heatmaps"', old, fixed = TRUE)) {
    ## replace the paragraph written by an earlier run (marker <p> + the following <p>...</p>)
    cur <- regmatches(old, regexpr('<p data-section="custom-heatmaps">.*?</p><p>.*?</p>', old, perl = TRUE))
    if (identical(cur, para)) { message("custom heatmap paragraph already up to date"); return(invisible(old)) }
    old_wo <- sub(cur, "", old, fixed = TRUE)
  } else old_wo <- old
  anchor <- "<p><strong>Please note</strong></p>"
  new <- if (grepl(anchor, old_wo, fixed = TRUE)) sub(anchor, paste0(para, anchor), old_wo, fixed = TRUE) else paste0(old_wo, para)
  bf <- file.path(cfg$out_dir, sprintf("report_%d_before_%s.html", r$id[1], format(Sys.time(), "%Y%m%d%H%M")))
  writeLines(old, bf)
  dbExecute(op, sprintf("UPDATE reports SET content = %s, updated_at = NOW() WHERE id = %d", q(new), r$id[1]))
  chk <- dbGetQuery(op, sprintf("SELECT content FROM reports WHERE id = %d", r$id[1]))$content
  stopifnot(identical(chk, new))
  bl_log(cfg, "report_updated", report_id = r$id[1], added = "custom-heatmaps paragraph", previous_content_file = bf,
         undo = sprintf("UPDATE reports SET content = <contents of %s> WHERE id = %d", basename(bf), r$id[1]))
  message(sprintf("report %d updated: %d -> %d characters", r$id[1], nchar(old), nchar(new)))
  invisible(new)
}


## ---- Report text: marked sections (generic) --------------------------------------------------------
## A section is '<p data-section="<id>"><strong>title</strong></p><p>...</p>' (two <p>). It is inserted before
## `before` (else at the end), replaced if a different version is present, left alone if up to date.
## The current content is kept otherwise (WRITE users may have edited it); previous content saved + logged.
bl_report_set_section <- function(cfg, section_id, html, before = "<p><strong>Please note</strong></p>",
                                  list_item = NULL) {
  op <- bl_con(cfg, "operational"); on.exit(dbDisconnect(op))
  q <- function(x) as.character(dbQuoteString(op, as.character(x)))
  r <- dbGetQuery(op, sprintf("SELECT r.id, r.content FROM reports r JOIN experiments e ON e.id = r.experiment_id WHERE e.experiment_code = %s", q(cfg$project_id)))
  if (nrow(r) != 1) stop("expected one report row for ", cfg$project_id, ", found ", nrow(r))
  old <- r$content[1]; new <- old
  mk <- sprintf('<p data-section="%s">', section_id)
  if (grepl(mk, new, fixed = TRUE)) {
    cur <- regmatches(new, regexpr(paste0(gsub("([.|()\\^{}+$*?\\[\\]])", "\\\\\\1", mk), ".*?</p><p>.*?</p>"), new, perl = TRUE))
    new <- sub(cur, html, new, fixed = TRUE)
  } else {
    new <- if (grepl(before, new, fixed = TRUE)) sub(before, paste0(html, before), new, fixed = TRUE) else paste0(new, html)
  }
  ## optional: an <li> in the "Where to start" list (first </ul> after it)
  if (!is.null(list_item) && !grepl(list_item, new, fixed = TRUE)) {
    i <- regexpr("<p><strong>Where to start</strong></p><ul>.*?</ul>", new, perl = TRUE)
    if (i > 0) { blk <- regmatches(new, i); new <- sub(blk, sub("</ul>$", paste0(list_item, "</ul>"), blk), new, fixed = TRUE) }
  }
  if (identical(new, old)) { message(section_id, ": report already up to date"); return(invisible(old)) }
  bf <- file.path(cfg$out_dir, sprintf("report_%d_before_%s_%s.html", r$id[1], section_id, format(Sys.time(), "%Y%m%d%H%M%S")))
  writeLines(old, bf)
  dbExecute(op, sprintf("UPDATE reports SET content = %s, updated_at = NOW() WHERE id = %d", q(new), r$id[1]))
  stopifnot(identical(dbGetQuery(op, sprintf("SELECT content FROM reports WHERE id = %d", r$id[1]))$content, new))
  bl_log(cfg, "report_updated", report_id = r$id[1], section = section_id, previous_content_file = bf,
         undo = sprintf("UPDATE reports SET content = <contents of %s> WHERE id = %d", basename(bf), r$id[1]))
  message(sprintf("report %d, section %s: %d -> %d characters", r$id[1], section_id, nchar(old), nchar(new)))
  invisible(new)
}

## ---- Report text: one intro section per analysis module tab ------------------------------------------
## settings: biologic.website.modules = [{tab, title, intro_html}] - every module book published as a tab
## (web_deploy.py --src html_local/<module>) MUST have an entry; called by STEP=report_modules after the deploy.
bl_report_module_paragraph <- function(cfg, m) {
  url <- sprintf("%s/mdata/%s/html/%s", cfg$w$site_url, cfg$project_id, m$tab)
  paste0(sprintf('<p data-section="module-%s"><strong>%s</strong></p>', sub("\\.html$", "", m$tab), m$title),
         '<p>', m$intro_html, ' Open the <a href="', url, '">', sub("\\.html$", "", m$tab), '</a> tab.</p>')
}
bl_report_modules <- function(cfg) {
  mods <- cfg$w$modules
  if (!length(mods)) { message("no biologic.website.modules in the settings record"); return(invisible(NULL)) }
  if (is.data.frame(mods)) mods <- split(mods, seq_len(nrow(mods)))
  for (m in mods) {
    m <- as.list(m)
    if (!m$tab %in% cfg$w$tabs) stop(m$tab, " is not in biologic.website.tabs - add the tab first")
    li <- sprintf('<li><a href="%s/mdata/%s/html/%s">%s</a></li>', cfg$w$site_url, cfg$project_id, m$tab, sub("\\.html$", "", m$tab))
    bl_report_set_section(cfg, paste0("module-", sub("\\.html$", "", m$tab)), bl_report_module_paragraph(cfg, m),
                          before = "<p><strong>Gene-level views</strong></p>", list_item = li)
  }
}


## ---- new bioLOGIC project (operational.projects row) -----------------------------------------------
## Only when the analyst asked for a NEW project (settings: biologic.website.operational_project_id = "TO_BE_CREATED",
## operational_project_name set). Refuses if a project of that name exists; reuses the row this skill created
## earlier (undo log). project_code follows the app's pattern CRK<lab><3 letters><4 digits><letter> and is unique.
## Logged with its undo statement; the id is written to <out_dir>/operational_project.json for the settings record.
bl_create_project <- function(cfg, description = cfg$w$short_description) {
  w <- cfg$w; nm <- w$operational_project_name
  prev <- bl_own(cfg, "project_created")
  if (length(prev)) { id <- prev[[length(prev)]]$project_id; message("project created earlier by this skill: id ", id); return(invisible(id)) }
  if (!identical(as.character(w$operational_project_id), "TO_BE_CREATED")) stop("operational_project_id is set (", w$operational_project_id, ") - no new project needed")
  op <- bl_con(cfg, "operational"); on.exit(dbDisconnect(op))
  q <- function(x) as.character(dbQuoteString(op, as.character(x)))
  ex <- dbGetQuery(op, sprintf("SELECT id FROM projects WHERE name = %s", q(nm)))
  if (nrow(ex)) stop("a project named '", nm, "' exists already (id ", ex$id[1], ") - ask the analyst")
  labk <- gsub("[^A-Za-z]", "", cfg$lab_name)
  if (!is.null(w$operational_project_code) && nzchar(w$operational_project_code)) {      # code shown to the analyst beforehand
    code <- w$operational_project_code
    if (nrow(dbGetQuery(op, sprintf("SELECT id FROM projects WHERE project_code = %s", q(code))))) stop("project_code ", code, " is taken")
  } else repeat {
    code <- paste0("CRK", labk, paste(sample(LETTERS, 3, TRUE), collapse = ""), sprintf("%04d", sample(0:9999, 1)), sample(LETTERS, 1))
    if (!nrow(dbGetQuery(op, sprintf("SELECT id FROM projects WHERE project_code = %s", q(code))))) break
  }
  dbExecute(op, sprintf("INSERT INTO projects (name, project_code, description, lab, created_at, updated_at) VALUES (%s, %s, %s, %s, NOW(), NOW())",
                        q(nm), q(code), q(description), q(w$lab)))
  id <- dbGetQuery(op, "SELECT LAST_INSERT_ID() id")$id
  bl_log(cfg, "project_created", project_id = id, name = nm, project_code = code,
         undo = sprintf("DELETE FROM projects WHERE id = %d", as.integer(id)))
  rb <- dbGetQuery(op, sprintf("SELECT id, name, project_code, lab FROM projects WHERE id = %d", as.integer(id))); print(rb)
  writeLines(toJSON(list(id = id, name = nm, project_code = code), auto_unbox = TRUE, pretty = TRUE),
             file.path(cfg$out_dir, "operational_project.json"))
  invisible(id)
}
