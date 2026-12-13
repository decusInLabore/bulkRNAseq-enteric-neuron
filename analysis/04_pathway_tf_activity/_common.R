## _common.R - paths, project records, colours and the decoupleR resources for the GSE140291
## pathway / TF activity book (skill bulkRNAseq-programs-decoupler). Sourced by every chapter.
## Holds no heavy computation: resources are fetched once by scripts_slurm/fetch_programs_resources_GSE140291.sh
## and the activities are computed by Slurm jobs into workdir/04_pathway_tf_activity/; the book only reads them.

suppressPackageStartupMessages({
  library(jsonlite); library(yaml); library(ggplot2); library(dplyr); library(DT); library(data.table)
  library(openxlsx); library(htmltools); library(base64enc); library(patchwork)
})

## ---- paths -----------------------------------------------------------------------------------
rn_project_dir <- function() sub("/scripts/bulkRNAseq-enteric-neuron/analysis/.*$", "", normalizePath(".", mustWork = FALSE))
PROJECT    <- rn_project_dir()
PROJECT_ID <- "GSE140291"
REPO_NAME  <- "bulkRNAseq-enteric-neuron"                     # repo folder under <project>/scripts/
MODULE     <- "04_pathway_tf_activity"
DESIGN_DIR <- file.path(PROJECT, "scripts", REPO_NAME, "design")
DATA_DIR   <- file.path(PROJECT, "data")
WORK_DIR   <- file.path(PROJECT, "workdir", MODULE)
RES_DIR    <- file.path(WORK_DIR, "resources")
DE_WORK    <- file.path(PROJECT, "workdir", "01_main_analysis")     # DE tables (dge/) and vst.tsv
HTML_DIR   <- file.path(PROJECT, "html_local", MODULE)

## ---- project records -------------------------------------------------------------------------
settings <- jsonlite::read_json(file.path(DESIGN_DIR, paste0(PROJECT_ID, ".analysis.settings.json")), simplifyVector = TRUE)
dfDesign <- read.delim(file.path(DESIGN_DIR, "design.table.txt"), stringsAsFactors = FALSE)
dfModel  <- read.delim(file.path(DESIGN_DIR, "model.table.txt"), stringsAsFactors = FALSE)
dge_rows <- dfModel[dfModel$type == "DGE" & dfModel$test == "Wald", ]      # contrasts only - no LRTs here
comps    <- setNames(dge_rows$comparisonID, dge_rows$comparison)
sample_ids    <- dfDesign$sample.id
sample_groups <- unique(dfDesign$sample.group)
PADJ <- as.numeric(settings$thresholds$padj)                               # the only threshold; no log2FC cut-off

## ---- activity parameters (recorded in the report text; change here, nowhere else) ---------------
DCP <- list(organism = "mouse", progeny_top = 500, dorothea_levels = c("A", "B", "C"), minsize = 5,
            tf_method = "ulm", progeny_methods = c("mlm", "ulm"))

## ---- helpers ---------------------------------------------------------------------------------
source("figure_style.R")
source("R/decoupler_helpers.R")

group_cols <- setNames(dfDesign$sample.group_color[!duplicated(dfDesign$sample.group)],
                       dfDesign$sample.group[!duplicated(dfDesign$sample.group)])
COLOR_SHEET <- file.path(DESIGN_DIR, "sample.name.and.group.colors.csv")
dfColors <- sample_colors(data.frame(sample_group = dfDesign$sample.group, sampleName = dfDesign$sample.id,
                                     stringsAsFactors = FALSE),
                          csv = COLOR_SHEET, group_colors = as.list(group_cols), update = FALSE)
dfColors <- dfColors[match(dfDesign$sample.id, dfColors$sampleName), ]
sample_cols <- setNames(dfColors$sampleColor, dfColors$sampleName)
COLOUR_NOTE <- "Group colours: five Crick template hues plus ColorBrewer Dark2 #D95F02 (Bern_ColPos), #E7298A (Crick_SiNeg) and #1B9E77 (Bern_SiPos); sample shades within each group from the colour sheet."

## ---- precomputed outputs (never computed here) -----------------------------------------------------
read_work <- function(file) {
  p <- file.path(WORK_DIR, file)
  if (!file.exists(p)) stop("missing analysis output: ", p, "\n  run the Slurm job of this book first")
  if (grepl("\\.json$", p)) jsonlite::read_json(p, simplifyVector = TRUE)
  else read.delim(p, stringsAsFactors = FALSE, check.names = FALSE, quote = "")
}
## the cached resources, cleaned for decoupleR (cache mode: an analysis run never fetches)
load_networks <- function() {
  specs <- dcp_resource_specs(DCP$organism, DCP$progeny_top, DCP$dorothea_levels)
  res <- dcp_get_resources(RES_DIR, specs, mode = "cache")
  lapply(setNames(names(specs), names(specs)),
         function(nm) dcp_clean_network(res[[nm]], specs[[nm]]$weight_col))
}
