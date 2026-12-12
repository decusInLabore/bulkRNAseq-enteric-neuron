## _common.R - paths, project records and colours for the GSE140291 Coverage_Plots book.
## Sourced by every chapter. Holds no heavy computation: coverage is computed by the Slurm job
## scripts_slurm/run_coverage_preprocessing_GSE140291.sh into workdir/02_coverage_plots/.

suppressPackageStartupMessages({
  library(jsonlite); library(yaml); library(ggplot2); library(dplyr); library(DT)
  library(openxlsx); library(htmltools); library(base64enc); library(patchwork)
  library(GenomicRanges)
})

## ---- paths -----------------------------------------------------------------------------------
rn_project_dir <- function() sub("/scripts/bulkRNAseq-enteric-neuron/analysis/.*$", "", normalizePath(".", mustWork = FALSE))
PROJECT    <- rn_project_dir()
PROJECT_ID <- "GSE140291"
REPO_NAME  <- "bulkRNAseq-enteric-neuron"   # repo folder under <project>/scripts/
MODULE     <- "02_coverage_plots"
DESIGN_DIR <- file.path(PROJECT, "scripts", REPO_NAME, "design")
DATA_DIR   <- file.path(PROJECT, "data")
WORK_DIR   <- file.path(PROJECT, "workdir", MODULE)
MAIN_WORK  <- file.path(PROJECT, "workdir", "01_main_analysis")
HTML_DIR   <- file.path(PROJECT, "html_local", MODULE)

## ---- project records -------------------------------------------------------------------------
settings <- jsonlite::read_json(file.path(DESIGN_DIR, paste0(PROJECT_ID, ".analysis.settings.json")), simplifyVector = TRUE)
cov_cfg  <- yaml::read_yaml("coverage_settings.yaml")
dfDesign <- read.delim(file.path(DESIGN_DIR, "design.table.txt"), stringsAsFactors = FALSE)
sample_ids    <- dfDesign$sample.id
sample_groups <- unique(dfDesign$sample.group)          # display order = design-table order of the groups

## ---- figure house style ------------------------------------------------------------------------
source("figure_style.R")
source("R/coverage_plotting.R")

group_cols <- setNames(dfDesign$sample.group_color[!duplicated(dfDesign$sample.group)],
                       dfDesign$sample.group[!duplicated(dfDesign$sample.group)])
COLOR_SHEET <- file.path(DESIGN_DIR, "sample.name.and.group.colors.csv")
dfColors <- sample_colors(data.frame(sample_group = dfDesign$sample.group, sampleName = dfDesign$sample.id,
                                     stringsAsFactors = FALSE),
                          csv = COLOR_SHEET, group_colors = as.list(group_cols), update = FALSE)
dfColors <- dfColors[match(dfDesign$sample.id, dfColors$sampleName), ]
sample_cols <- setNames(dfColors$sampleColor, dfColors$sampleName)
## colour note required in legends of group/sample-coloured figures (project conventions, decision 6)
COLOUR_NOTE <- paste0("Group colours: five Crick template hues plus ColorBrewer Dark2 #D95F02 (Bern_ColPos), ",
                      "#E7298A (Crick_SiNeg) and #1B9E77 (Bern_SiPos); sample shades within each group from the colour sheet.")

## ---- sample groups in display order -------------------------------------------------------------
groups <- setNames(dfDesign$sample.group, dfDesign$sample.id)
groups <- groups[order(match(groups, sample_groups), seq_along(groups))]
n_g <- table(factor(groups, levels = sample_groups))
grp_txt <- paste(sprintf("%s (n = %d)", names(n_g), n_g), collapse = ", ")

## ---- library / counting unit (from the coverage settings) -------------------------------------
LIB_UNIT  <- if (isTRUE(cov_cfg$library$paired)) "fragment" else "read"
STRANDED  <- !identical(cov_cfg$library$strandedness, "unstranded")
YLAB      <- sprintf("coverage (%ss per base / DESeq2 size factor)", LIB_UNIT)
STRAND_TXT <- if (STRANDED) "Only fragments from the gene strand are counted." else
  sprintf("The library is unstranded (single-end %s bp), so %ss from both strands are counted; signal from an overlapping or antisense gene on the other strand cannot be separated.",
          cov_cfg$library$read_length, LIB_UNIT)

## ---- precomputed coverage ----------------------------------------------------------------------
read_work <- function(file) {
  p <- file.path(WORK_DIR, file)
  if (!file.exists(p)) stop("missing analysis output: ", p, "\n  run scripts_slurm/run_coverage_preprocessing_GSE140291.sh first")
  if (grepl("\\.rds$", p)) readRDS(p) else read.delim(p, stringsAsFactors = FALSE, check.names = FALSE)
}
read_gene_coverage <- function(symbol) read_work(file.path("coverage", paste0(symbol, ".coverage.rds")))
