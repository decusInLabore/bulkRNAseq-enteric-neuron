## probe_biologic_operational_GSE140291.R - READ-ONLY look-ups before the bioLOGIC website writes
## (skill bulkRNAseq-main-build-biologic-website, step 0): operational.projects layout and Pachnis rows, users,
## existing GSE140291 experiment / tables / MySQL account. Password from the institute file, never printed.
suppressPackageStartupMessages({ library(DBI); library(RMySQL); library(jsonlite) })
PROJECT <- Sys.getenv("RN_PROJECT")
s <- jsonlite::read_json(file.path(PROJECT, "scripts/bulkRNAseq-enteric-neuron/design/GSE140291.analysis.settings.json"), simplifyVector = TRUE)$biologic
PWD <- trimws(readLines("/nemo/stp/babs/working/boeings/Projects/reference_data/pwd_folder/babs.txt", warn = FALSE)[1])
con <- dbConnect(RMySQL::MySQL(), host = s$db_host, port = as.integer(s$db_port), user = s$db_user, password = PWD, dbname = "operational")
rm(PWD)
sh <- function(title, q) { cat("\n##", title, "\n"); print(tryCatch(dbGetQuery(con, q), error = function(e) conditionMessage(e))) }
sh("projects columns", "SHOW COLUMNS FROM projects")
sh("projects n / max id", "SELECT COUNT(*) n, MAX(id) max_id FROM projects")
sh("projects latest 5", "SELECT * FROM projects ORDER BY id DESC LIMIT 5")
sh("projects Pachnis / enteric / AHR", "SELECT * FROM projects WHERE lab LIKE '%achnis%' OR name LIKE '%nteric%' OR name LIKE '%AHR%' OR name LIKE '%icrobiota%'")
sh("experiments columns", "SHOW COLUMNS FROM experiments")
sh("experiments Pachnis", "SELECT id, project_id, experiment_code, name, lab, lead_scientist FROM experiments WHERE lab LIKE '%achnis%'")
sh("experiment GSE140291", "SELECT id, project_id, name FROM experiments WHERE experiment_code = 'GSE140291'")
sh("settings GSE140291", "SELECT id FROM settings WHERE experiment_code = 'GSE140291'")
sh("users", "SELECT id, email, name, local_auth, superuser FROM users WHERE LOWER(email) IN ('yuuki.obata@crick.ac.uk','vassilis.pachnis@crick.ac.uk')")
sh("permissions columns", "SHOW COLUMNS FROM permissions")
sh("permission types", "SELECT authable_type, type, COUNT(*) n FROM permissions GROUP BY authable_type, type")
sh("reports columns", "SHOW COLUMNS FROM reports")
sh("vpl_data GSE140291 tables", "SHOW TABLES FROM vpl_data LIKE 'GSE140291%'")
sh("mysql account", "SELECT User, Host FROM mysql.user WHERE User = 'GSE140291_da'")
sh("babs grants", "SHOW GRANTS FOR CURRENT_USER()")
sh("sc_lab_categories temp_GSE140291", "SELECT COUNT(*) n FROM reference_categories_db_new.sc_lab_categories WHERE cat_type = 'temp_GSE140291'")
sh("sc_lab_categories max row_names", "SELECT MAX(row_names) mx, COUNT(*) n FROM reference_categories_db_new.sc_lab_categories")
dbDisconnect(con); cat("\nPROBE DONE\n")
