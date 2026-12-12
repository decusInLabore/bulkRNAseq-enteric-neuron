## _common.R - paths, project records, colours, viewer-link and figure helpers for the GSE140291 Main_Analysis book
## (skills bulkRNAseq-main-analysis-report-book, general-html-report-style, general-figure-and-sample-styles-skill).
## Sourced by every chapter. Holds no analysis: the heavy steps ran as Slurm jobs (scripts_slurm/) and wrote the
## tables under workdir/01_main_analysis/, which the chapters only read.

suppressPackageStartupMessages({
  library(jsonlite); library(yaml); library(ggplot2); library(dplyr); library(DT)
  library(openxlsx); library(htmltools); library(base64enc); library(ggrepel); library(patchwork)
})

## ---- paths -----------------------------------------------------------------------------------
## The book lives at <project>/scripts/bulkRNAseq-enteric-neuron/analysis/01_main_analysis.
rn_project_dir <- function() sub("/scripts/bulkRNAseq-enteric-neuron/analysis/.*$", "", normalizePath(".", mustWork = FALSE))
PROJECT    <- rn_project_dir()
PROJECT_ID <- "GSE140291"
REPO_NAME  <- "bulkRNAseq-enteric-neuron"   # repo folder under <project>/scripts/
BOOK       <- "01_main_analysis"
DESIGN_DIR <- file.path(PROJECT, "scripts", REPO_NAME, "design")
SKILL_DIR  <- file.path(PROJECT, "scripts", REPO_NAME, "claude_skills")
DATA_DIR   <- file.path(PROJECT, "data")
WORK_DIR   <- file.path(PROJECT, "workdir", BOOK)
NFCORE_DIR <- file.path(PROJECT, "workdir", "nfcore_rnaseq", "rnaseq-results")
WEB_WORK   <- file.path(PROJECT, "workdir", "02_biologic_website")
HTML_DIR   <- file.path(PROJECT, "html_local", BOOK)

## ---- project records -------------------------------------------------------------------------
settings   <- jsonlite::read_json(file.path(DESIGN_DIR, paste0(PROJECT_ID, ".analysis.settings.json")), simplifyVector = TRUE)
input_data <- yaml::read_yaml(file.path(DESIGN_DIR, paste0(PROJECT_ID, ".input_data.yaml")))
metadata   <- jsonlite::read_json(file.path(DESIGN_DIR, paste0(PROJECT_ID, ".metadata.json")), simplifyVector = TRUE)
answers    <- jsonlite::read_json(file.path(DESIGN_DIR, paste0(PROJECT_ID, ".answers.json")), simplifyVector = TRUE)
dfDesign   <- read.delim(file.path(DESIGN_DIR, "design.table.txt"), stringsAsFactors = FALSE)
dfModel    <- read.delim(file.path(DESIGN_DIR, "model.table.txt"), stringsAsFactors = FALSE)
PADJ       <- settings$thresholds$padj          # 0.05 - the only threshold (no log2FC cut-off anywhere)

## sample order is data, not presentation: it is the row order of the design table
sample_ids    <- dfDesign$sample.id
sample_groups <- unique(dfDesign$sample.group)

## ---- figure house style + colours --------------------------------------------------------------
source("figure_style.R")
group_cols  <- setNames(dfDesign$sample.group_color[!duplicated(dfDesign$sample.group)],
                        dfDesign$sample.group[!duplicated(dfDesign$sample.group)])
series_cols <- setNames(dfDesign$dataseries_color[!duplicated(dfDesign$dataseries)],
                        dfDesign$dataseries[!duplicated(dfDesign$dataseries)])
dfColors <- sample_colors(data.frame(sample_group = dfDesign$sample.group, sampleName = dfDesign$sample.id,
                                     stringsAsFactors = FALSE),
                          csv = file.path(DESIGN_DIR, "sample.name.and.group.colors.csv"),
                          group_colors = as.list(group_cols), update = FALSE)
dfColors <- dfColors[match(dfDesign$sample.id, dfColors$sampleName), ]
sample_cols <- setNames(dfColors$sampleColor, dfColors$sampleName)
## colour note required in legends of group/sample-coloured figures (project conventions, decision 6)
COLOUR_NOTE <- paste0("Group colours: five Crick template hues plus ColorBrewer Dark2 #D95F02 (Bern_ColPos), ",
                      "#E7298A (Crick_SiNeg) and #1B9E77 (Bern_SiPos); sample shades within each group from the project colour sheet.")
n_g <- table(factor(dfDesign$sample.group, levels = sample_groups))
GRP_TXT <- paste(sprintf("%s (n = %d)", names(n_g), as.integer(n_g)), collapse = ", ")

## ---- comparison helpers ----------------------------------------------------------------------
dge_rows <- dfModel[dfModel$type == "DGE", ]
lrt_rows <- dfModel[dfModel$type == "LRT", ]
contrast_index <- function(comparisonID) as.integer(sub("^comp_", "", comparisonID))
col_logFC <- function(n, cmp) sprintf("contrast_%d_logFC_%s", n, cmp)
col_padj  <- function(n, cmp) sprintf("contrast_%d_padj_%s",  n, cmp)
col_lg10p <- function(n, cmp) sprintf("contrast_%d_lg10p_%s", n, cmp)
col_stat  <- function(n, cmp) sprintf("contrast_%d_stat_%s",  n, cmp)
col_bmean <- function(n, cmp) sprintf("contrast_%d_lg2BaseMean_%s", n, cmp)
## group sizes of a comparison, for the legends (comp_1..comp_3 pool the two facilities: n = 8 per side)
comparison_n <- function(comparisonID) {
  v <- dfDesign[[comparisonID]]; v[is.na(v)] <- ""
  num <- unique(v[grepl("^1_", v)]); ref <- unique(v[grepl("^2_", v)])
  list(numerator = sub("^1_", "", num), reference = sub("^2_", "", ref), n_num = sum(v == num), n_ref = sum(v == ref))
}
comparison_label <- function(comparisonID) {
  k <- comparison_n(comparisonID)
  sprintf("%s (n = %d) versus %s (n = %d)", k$numerator, k$n_num, k$reference, k$n_ref)
}
## which samples enter a comparison
comparison_samples <- function(comparisonID) { v <- dfDesign[[comparisonID]]; dfDesign$sample.id[!is.na(v) & v != ""] }

## ---- bioLOGIC viewer status and links ----------------------------------------------------------
## The viewer GSE140291 and the read-only R account are created at the website step
## (bulkRNAseq-main-build-biologic-website, STEP=upload). Until its change log records the upload, every interactive
## link is replaced by a marked placeholder; re-render the book after the upload to fill them in.
VIEWER      <- if (!is.null(settings$biologic$website$site_url)) sub("/$", "", settings$biologic$website$site_url) else "https://biologic.crick.ac.uk"
VIEWER_NAME <- settings$biologic$viewer_short_name
UPLOAD_LOG  <- file.path(WEB_WORK, "operational_db_changes.json")
VIEWER_LIVE <- file.exists(UPLOAD_LOG) && any(grepl("mysql_grants", readLines(UPLOAD_LOG, warn = FALSE)))
PENDING_TXT <- "available once the bioLOGIC viewer is published"
view_gene     <- function(symbol) sprintf("%s/%s/gene-view?gene=%s", VIEWER, VIEWER_NAME, utils::URLencode(symbol, reserved = TRUE))
view_category <- function(cat_id) sprintf("%s/%s/category-view/%s", VIEWER, VIEWER_NAME, cat_id)
## scatterplot link; cat_id = highlight the genes of that category (gene set) in the scatterplot
view_scatter  <- function(x, y, cat_id = NULL) {
  u <- sprintf("%s/%s/scatterplot?x_axis=%s&y_axis=%s", VIEWER, VIEWER_NAME,
               utils::URLencode(x, TRUE), utils::URLencode(y, TRUE))
  if (!is.null(cat_id)) u <- paste0(u, "&cat_id=", vapply(as.character(cat_id), utils::URLencode, "", reserved = TRUE, USE.NAMES = FALSE))
  u
}
## the three links every GSEA result-table row carries (skill bulkRNAseq-main-category-enrichment), in this order:
## MA (x lg2BaseMean, y logFC - the axes of the 08_dge MA links), volcano (x logFC, y lg10p - the 08_dge volcano
## axes), both with the gene set highlighted via cat_id, and the category heatmap. Emitted always, not gated by
## VIEWER_LIVE: they resolve once the viewer is published and are verified live at the website step (check_links.py).
gsea_links <- function(comparisonID, cat_ids) {
  n <- contrast_index(comparisonID); cmp <- dfModel$comparison[dfModel$comparisonID == comparisonID]
  data.frame(url_MA      = view_scatter(col_bmean(n, cmp), col_logFC(n, cmp), cat_ids),
             url_volcano = view_scatter(col_logFC(n, cmp), col_lg10p(n, cmp), cat_ids),
             url_heatmap = view_category(cat_ids), stringsAsFactors = FALSE)
}
html_a <- function(url, text) sprintf('<a href="%s" target="_blank">%s</a>', url, text)
view_pca      <- function(x = "PC1", y = "PC2") sprintf("%s/%s/pca?x_axis=%s&y_axis=%s", VIEWER, VIEWER_NAME, x, y)
## legend sentence that carries an interactive link (or the marked placeholder before publication)
link_sentence <- function(url, what = "An interactive version of this figure") {
  if (VIEWER_LIVE) sprintf(' %s is available <a href="%s" target="_blank">in the bioLOGIC viewer</a>.', what, url)
  else sprintf(' %s is <span class="viewer-pending">%s</span>.', what, PENDING_TXT)
}

## ---- reading the precomputed analysis ----------------------------------------------------------
read_work <- function(file) {
  p <- file.path(WORK_DIR, file)
  if (!file.exists(p)) stop("missing analysis output: ", p, "\n  run the Slurm jobs in scripts/", REPO_NAME, "/scripts_slurm/ first")
  read.delim(p, stringsAsFactors = FALSE, check.names = FALSE)
}
## Wald rows of dge_summary.tsv with numeric counts (the LRT rows hold "16/16" and NA in these columns)
dsum_wald <- function() {
  d <- read_work("dge_summary.tsv"); d <- d[d$test == "Wald", ]
  for (cc in c("n_numerator", "n_reference", "genes_in_fit", "genes_tested", "significant", "up", "down")) d[[cc]] <- as.numeric(d[[cc]])
  d
}
fmt_n <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)

## copy a figure the analysis job already drew (png + pdf) into report_figures under a report base name
rn_copy_figure <- function(src_stem, base) {
  for (ext in c("png", "pdf")) file.copy(paste0(src_stem, ".", ext), file.path(rn_env$fig_dir, paste0(base, ".", ext)), overwrite = TRUE)
  invisible(base)
}

## ---- MA + volcano plots: house helper, padj < 0.05 only ----------------------------------------
## plot_volcano_ma() (figure_style.R) draws |log2FC| orientation lines; the project rule (padj < 0.05 only, no log2FC
## cut-off and no |log2FC| lines) is applied by calling it with lfc_cut = 0 and removing its dashed orientation
## layers (the x = 0 / y = 0 reference lines stay). Colour = padj < 0.05 split by the sign of log2FC.
de_plots <- function(res, title, n_labels = 15) {
  pl <- plot_volcano_ma(res, gene = "gene_name", lfc = "log2FC", padj = "padj", basemean = "baseMean",
                        lfc_cut = 0, p_cut = PADJ, up_label = "up (padj < 0.05)", down_label = "down (padj < 0.05)",
                        n_labels = n_labels, title = title, subtitle = sprintf("colour: padj < %s", PADJ))
  drop_dashed <- function(p) { p$layers <- Filter(function(l) !(inherits(l$geom, c("GeomVline", "GeomHline")) &&
                                 identical(l$aes_params$linetype, "dashed")), p$layers); p }
  list(ma = drop_dashed(pl$ma), volcano = drop_dashed(pl$volcano))
}

## ---- Excel result table (built by bulkRNAseq-main-build-biologic-website STEP=result_table) -------
RESULT_TABLE <- file.path(WORK_DIR, paste0(PROJECT_ID, ".result.table.xlsx"))
## copy the workbook into report_tables/ and return link, gene and column counts; stops the render when it is
## missing, so the raw gene table can never ship under that name (skill bulkRNAseq-main-analysis-report-book)
rn_result_table <- function() {
  if (!file.exists(RESULT_TABLE)) stop("missing ", RESULT_TABLE,
    "\n  build it first: STEP=result_table sbatch scripts_slurm/run_biologic_website_GSE140291.sh")
  dst <- file.path(rn_env$tab_dir, basename(RESULT_TABLE))
  file.copy(RESULT_TABLE, dst, overwrite = TRUE)
  info <- jsonlite::read_json(sub("\\.xlsx$", ".json", RESULT_TABLE), simplifyVector = TRUE)
  list(link = file.path("report_tables", basename(RESULT_TABLE)), file = basename(RESULT_TABLE),
       genes = info$genes, columns = info$columns, sheet = info$sheet)
}
rn_result_table_sentence <- function(rt, what = "all comparisons") {
  sprintf(' The complete result table with every gene (%s genes, %d columns; %s) can be downloaded as an Excel file: <a href="%s" target="_blank">%s</a>.',
          fmt_n(rt$genes), rt$columns, what, rt$link, rt$file)
}
