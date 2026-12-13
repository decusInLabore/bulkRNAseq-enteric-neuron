## biologic_website_GSE140291.R - project copy of templates/biologic_website_driver.R (GTF = Ensembl GRCm39 release-105,
## the annotation of this project's nf-core/rnaseq 3.28.0 run, design/GSE140291.input_data.yaml).
## (skill bulkRNAseq-main-build-biologic-website). STEP = build | result_table | create_project | upload | replace (TABLES=main,...) | report_result_table | verify_r ; run by
## run_biologic_website.sh inside the project container on a compute node.
PROJECT <- Sys.getenv("RN_PROJECT")
STEP    <- Sys.getenv("STEP", "build")
REPO    <- file.path(PROJECT, "scripts", Sys.getenv("REPO_NAME", "bulkRNAseq-enteric-neuron"))
SKILL   <- file.path(REPO, "claude_skills", "bulkRNAseq-main-build-biologic-website", "scripts")
for (f in c("biologic_connection.R", "biologic_tables.R", "biologic_upload.R", "biologic_operational.R", "biologic_result_table.R"))
  if (file.exists(file.path(SKILL, f))) source(file.path(SKILL, f))

cfg <- bl_config(
  settings_json = file.path(REPO, "design", paste0(Sys.getenv("PROJECT_ID"), ".analysis.settings.json")),
  design_dir    = file.path(REPO, "design"),
  work_dir      = file.path(PROJECT, "workdir", Sys.getenv("BOOK", "01_main_analysis")),
  data_dir      = file.path(PROJECT, "data"),
  html_dir      = file.path(PROJECT, "html_local", Sys.getenv("BOOK", "01_main_analysis")),
  out_dir       = file.path(PROJECT, "workdir", "02_biologic_website"),
  gtf           = (function(g) if (nzchar(g)) g else "/flask/reference/Genomics/babs_nfcore/genomes/mus_musculus/ensembl/GRCm39/annotation/release-105/gtf/Mus_musculus.GRCm39.105.gtf")(Sys.getenv("GTF")),
  homologene    = "/nemo/stp/babs/working/boeings/Projects/reference_data/20160303.homologene.data.txt")

if (STEP == "build") {
  T <- bl_build_all(cfg)
  print(bl_write_all(T, cfg))
  bl_result_table(cfg, main = T$gene)          # formatted Excel result table (all genes) for the report
} else if (STEP == "result_table") {
  ## Project rule (report phase, 2026-12-12): the Excel result table is needed before the website step. If the
  ## viewer main table has not been built yet (no STEP=build), build the gene table IN MEMORY only
  ## (bl_gene_table: files + GTF + Ensembl REST descriptions; no database access) and write nothing but the
  ## workbook (+ the REST annotation cache). No website tables, no database writes.
  main_name <- if (is.null(cfg$w$tables$main)) paste0(cfg$project_id, "_bulk_rna_seq_table") else cfg$w$tables$main
  mt <- file.path(cfg$out_dir, paste0(main_name, ".tsv"))
  dir.create(cfg$out_dir, recursive = TRUE, showWarnings = FALSE)
  if (file.exists(mt)) bl_result_table(cfg) else {
    message("main table ", mt, " not built yet - building the gene table in memory for the result table")
    g <- bl_gene_table(cfg)
    message("gene table: ", nrow(g), " genes x ", ncol(g), " columns; annotation: ", paste(attr(g, "annotation_source"), collapse = "; "))
    bl_result_table(cfg, main = g)
  }
} else if (STEP == "create_project") {
  bl_create_project(cfg)                        # new operational.projects row (only when the analyst asked for a new project)
} else if (STEP == "report_modules") {
  bl_report_modules(cfg)                        # Report text: one intro section per module tab (after web_deploy.py of the module)
} else if (STEP == "report_presentation") {
  source(file.path(REPO, "claude_skills", "bulkRNAseq-publish-powerpoint-presentation-on-biologic", "scripts", "biologic_presentation_section.R"))
  bl_report_presentation(cfg)                   # Report section: Slideshow + pptx/pdf download (after publish_presentation.py)
} else if (STEP == "report_filesystem") {
  source(file.path(REPO, "claude_skills", "bulkRNAseq-finish-copy-results-to-output-folder", "scripts", "biologic_filesystem_section.R"))
  bl_report_filesystem(cfg, PROJECT)            # Report section: lab-side path of the delivered report (after copy_results_to_output.py)
} else if (STEP == "report_result_table") {
  bl_report_result_table(cfg)                   # Report text section linking the workbook (after web_deploy.py)
} else if (STEP == "upload_data") {
  bl_run_upload(cfg, stage = "data")             # project categories + five data tables only
} else if (STEP == "upload") {
  bl_run_upload(cfg)
} else if (STEP == "replace") {
  bl_replace_tables(cfg, strsplit(Sys.getenv("TABLES", "main"), "[ ,]+")[[1]])
} else if (STEP == "verify_r") {
  bl_verify_r_access(cfg, file.path(PROJECT, "workdir", "project_access", "project_access.txt"))
} else stop("unknown STEP ", STEP)
