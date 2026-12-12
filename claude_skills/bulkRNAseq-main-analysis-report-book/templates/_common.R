## _common.R - paths, project records and link helpers for the GSE140291 Main_Analysis book.
## Sourced by every chapter. Holds no analysis: the heavy steps run as Slurm jobs and write the
## tables under workdir/01_main_analysis/, which the chapters read.

suppressPackageStartupMessages({
  library(jsonlite); library(yaml); library(ggplot2); library(dplyr); library(DT)
  library(openxlsx); library(htmltools); library(base64enc)
})

## ---- paths -----------------------------------------------------------------------------------
## The book lives at <project>/scripts/bulkRNAseq-enteric-neuron/analysis/01_main_analysis.
rn_project_dir <- function() {
  d <- normalizePath(".", mustWork = FALSE)
  sub("/scripts/bulkRNAseq-enteric-neuron/analysis/.*$", "", d)
}
PROJECT   <- rn_project_dir()
PROJECT_ID <- "GSE140291"
REPO_NAME  <- "bulkRNAseq-enteric-neuron"   # repo folder under <project>/scripts/
DESIGN_DIR <- file.path(PROJECT, "scripts", REPO_NAME, "design")
DATA_DIR   <- file.path(PROJECT, "data")
WORK_DIR   <- file.path(PROJECT, "workdir", "01_main_analysis")
HTML_DIR   <- file.path(PROJECT, "html_local", "01_main_analysis")

## ---- project records -------------------------------------------------------------------------
settings    <- jsonlite::read_json(file.path(DESIGN_DIR, paste0(PROJECT_ID, ".analysis.settings.json")),
                                   simplifyVector = TRUE)
input_data  <- yaml::read_yaml(file.path(DESIGN_DIR, paste0(PROJECT_ID, ".input_data.yaml")))
metadata    <- jsonlite::read_json(file.path(DESIGN_DIR, paste0(PROJECT_ID, ".metadata.json")),
                                   simplifyVector = TRUE)
dfDesign    <- read.delim(file.path(DESIGN_DIR, "design.table.txt"), stringsAsFactors = FALSE)
dfModel     <- read.delim(file.path(DESIGN_DIR, "model.table.txt"), stringsAsFactors = FALSE)

## sample order is data, not presentation: it is the row order of the design table
sample_ids    <- dfDesign$sample.id
sample_groups <- unique(dfDesign$sample.group)

## ---- colours ---------------------------------------------------------------------------------
## one colour sheet per project (skill general-figure-and-sample-styles-skill)
dfColors <- read.csv(file.path(DESIGN_DIR, "sample.name.and.group.colors.csv"), stringsAsFactors = FALSE)
group_cols  <- setNames(dfDesign$sample.group_color[!duplicated(dfDesign$sample.group)],
                        dfDesign$sample.group[!duplicated(dfDesign$sample.group)])
series_cols <- setNames(dfDesign$dataseries_color[!duplicated(dfDesign$dataseries)],
                        dfDesign$dataseries[!duplicated(dfDesign$dataseries)])
sample_cols <- setNames(dfColors$sampleColor, dfColors$sampleName)

## ---- comparison helpers ----------------------------------------------------------------------
dge_rows <- dfModel[dfModel$type == "DGE", ]
lrt_rows <- dfModel[dfModel$type == "LRT", ]
## contrast index n is the position of comp_<n> in the model table, as the viewer expects
contrast_index <- function(comparisonID) as.integer(sub("^comp_", "", comparisonID))
## column names of the viewer contract; see workdir/01_main_analysis/viewer_column_contract.md
col_logFC <- function(n, cmp) sprintf("contrast_%d_logFC_%s", n, cmp)
col_padj  <- function(n, cmp) sprintf("contrast_%d_padj_%s",  n, cmp)
col_lg10p <- function(n, cmp) sprintf("contrast_%d_lg10p_%s", n, cmp)
col_stat  <- function(n, cmp) sprintf("contrast_%d_stat_%s",  n, cmp)
col_bmean <- function(n, cmp) sprintf("contrast_%d_lg2BaseMean_%s", n, cmp)

## group sizes of a comparison, for the legends (the design is unbalanced)
comparison_n <- function(comparisonID) {
  v <- dfDesign[[comparisonID]]
  num <- unique(v[grepl("^1_", v)]); ref <- unique(v[grepl("^2_", v)])
  list(numerator = num, reference = ref, n_num = sum(v == num), n_ref = sum(v == ref))
}
comparison_label <- function(comparisonID) {
  k <- comparison_n(comparisonID)
  sprintf("%s (n = %d) versus %s (n = %d)", sub("^1_", "", k$numerator), k$n_num,
          sub("^2_", "", k$reference), k$n_ref)
}

## ---- bioLOGIC viewer links -------------------------------------------------------------------
## Every interactive link in a legend is built here, so the whole report uses one URL convention.
VIEWER <- "https://biologic.crick.ac.uk"
## verified against the uploaded reference project: gene-view takes a query parameter;
## the path form /gene-view/<symbol> returns 404
view_gene     <- function(symbol) sprintf("%s/%s/gene-view?gene=%s", VIEWER, PROJECT_ID,
                                          utils::URLencode(symbol, reserved = TRUE))
view_category <- function(cat_id) sprintf("%s/%s/category-view/%s", VIEWER, PROJECT_ID, cat_id)
view_scatter  <- function(x, y, ...) {
  extra <- list(...)
  q <- paste0("x_axis=", utils::URLencode(x, TRUE), "&y_axis=", utils::URLencode(y, TRUE))
  if (length(extra)) q <- paste0(q, "&", paste(sprintf("%s=%s", names(extra),
                                 vapply(extra, function(v) utils::URLencode(as.character(v), TRUE), "")), collapse = "&"))
  sprintf("%s/%s/scatterplot?%s", VIEWER, PROJECT_ID, q)
}
view_pca <- function(x = "PC1", y = "PC2") sprintf("%s/%s/pca?x_axis=%s&y_axis=%s", VIEWER, PROJECT_ID, x, y)
## legend sentence that carries an interactive link; appended to the legend text
link_sentence <- function(url, what = "An interactive version of this figure")
  sprintf(' %s is available <a href="%s" target="_blank">here</a>.', what, url)

## ---- reading the precomputed analysis ----------------------------------------------------------
read_work <- function(file) {
  p <- file.path(WORK_DIR, file)
  if (!file.exists(p)) stop("missing analysis output: ", p,
                            "\n  run the Slurm jobs in scripts/bulkRNAseq-enteric-neuron/scripts_slurm/ first")
  read.delim(p, stringsAsFactors = FALSE, check.names = FALSE)
}

## ---- GSEA result-table links (ESSENTIAL, skill bulkRNAseq-main-category-enrichment) -------------------------
## every GSEA row: (a) MA scatterplot, (b) volcano scatterplot - both of that comparison, gene set highlighted via
## cat_id - and (c) the category heatmap; axes = the MA / volcano axes of the DE chapter (viewer column contract).
## Emitted always (not gated by the viewer status); verified at the website step with check_links.py.
gsea_links <- function(n, comparison, cat_ids) {
  sc <- function(x, y) vapply(as.character(cat_ids), function(cid) view_scatter(x, y, cat_id = cid), "", USE.NAMES = FALSE)
  data.frame(url_MA      = sc(sprintf("contrast_%s_lg2BaseMean_%s", n, comparison), sprintf("contrast_%s_logFC_%s", n, comparison)),
             url_volcano = sc(sprintf("contrast_%s_logFC_%s", n, comparison), sprintf("contrast_%s_lg10p_%s", n, comparison)),
             url_heatmap = view_category(cat_ids), stringsAsFactors = FALSE)
}
