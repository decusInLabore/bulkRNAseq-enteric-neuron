#!/bin/bash
#SBATCH --job-name=GSE140291_main_renv
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --account=u_babs
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/%x.%j.out
# Module renv for analysis/01_main_analysis (skills bulkRNAseq-main-deseq2-analysis,
# bulkRNAseq-main-pca-variance-attribution, bulkRNAseq-main-category-enrichment, report book).
# Same pattern as analysis/02_coverage_plots: library in the book folder at renv/library/R-4.5/x86_64-pc-linux-gnu,
# every package a SYMLINK into the shared renv cache, renv.lock next to the book. Bioconductor 3.22.
# If renv.lock already exists, the library is restored from it instead (renv::restore).
set -euo pipefail
PROJECT=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
CACHE_ROOT=/nemo/stp/babs/working/boeings/Projects/reference_data/renv/cache
MOD=$PROJECT/scripts/bulkRNAseq-enteric-neuron/analysis/01_main_analysis
LIB=$MOD/renv/library/R-4.5/x86_64-pc-linux-gnu
mkdir -p "$LIB" "$PROJECT/workdir/tmp"
module purge; ml Singularity/3.6.4
singularity exec --cleanenv -B /nemo -B /camp -B /flask \
  --env R_LIBS_USER="$LIB",MOD="$MOD",TMPDIR="$PROJECT/workdir/tmp",RENV_CONFIG_PAK_ENABLED=FALSE,RENV_PATHS_CACHE="$CACHE_ROOT",RENV_PATHS_PREFIX_AUTO=FALSE,RENV_CONFIG_CACHE_SYMLINKS=TRUE,PATH=/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin:/opt/conda/bin \
  "$IMAGE" Rscript -e '
    lib <- Sys.getenv("R_LIBS_USER"); mod <- Sys.getenv("MOD"); setwd(mod)
    .libPaths(c(lib, .Library))
    cache <- renv::paths$cache(); cat("renv cache:", cache, "\n")
    stopifnot(cache == "/nemo/stp/babs/working/boeings/Projects/reference_data/renv/cache/v5/R-4.5/x86_64-pc-linux-gnu")
    lock <- file.path(mod, "renv.lock")
    if (file.exists(lock)) {
      cat("restoring from", lock, "\n")
      renv::restore(project = mod, library = lib, lockfile = lock, prompt = FALSE)
    } else {
      if (!requireNamespace("BiocManager", lib.loc = lib, quietly = TRUE))
        renv::install("BiocManager", library = lib, project = mod, prompt = FALSE)
      options(repos = BiocManager::repositories(version = "3.22"), Ncpus = 8)
      renv::install("XML@3.99-0.23", library = lib, project = mod, prompt = FALSE)
      pk <- c("BiocManager", "BiocVersion", "DESeq2", "apeglm", "matrixStats", "fgsea", "data.table", "DBI",
              "jsonlite", "yaml", "ggplot2", "ggrepel", "patchwork", "scales", "dplyr", "tidyr", "DT", "openxlsx",
              "htmltools", "base64enc", "knitr", "rmarkdown", "reticulate", "IRkernel", "pheatmap", "RColorBrewer")
      renv::install(pk, library = lib, project = mod, prompt = FALSE)
      ## MySQL client for the bioLOGIC category database: RMySQL first, RMariaDB as fallback
      for (db in c("RMySQL", "RMariaDB")) {
        ok <- tryCatch({ renv::install(db, library = lib, project = mod, prompt = FALSE); TRUE },
                       error = function(e) { message("install failed: ", db, ": ", conditionMessage(e)); FALSE })
        cat(db, "installed:", ok, "\n")
      }
      base_pk <- rownames(installed.packages(lib.loc = .Library, priority = "base"))
      repeat {
        ip <- installed.packages(lib.loc = lib)
        deps <- unique(unlist(tools::package_dependencies(rownames(ip), db = installed.packages(),
                              which = c("Depends", "Imports", "LinkingTo"), recursive = TRUE)))
        miss <- setdiff(deps, c(rownames(ip), base_pk))
        if (!length(miss)) break
        cat("adding:", paste(miss, collapse = " "), "\n")
        renv::install(miss, library = lib, project = mod, prompt = FALSE)
      }
      real <- list.files(lib)[!nzchar(Sys.readlink(file.path(lib, list.files(lib))))]
      if (length(real)) {
        cat("linking into cache:", paste(real, collapse = " "), "\n")
        for (p in real) {
          rec <- renv:::renv_snapshot_description(file.path(lib, p))
          renv:::renv_cache_synchronize(rec, linkable = TRUE)
          tgt <- renv:::renv_cache_find(rec)
          if (file.exists(tgt)) { unlink(file.path(lib, p), recursive = TRUE); file.symlink(tgt, file.path(lib, p)) }
        }
      }
      renv::snapshot(project = mod, library = lib, lockfile = lock, type = "all", prompt = FALSE)
    }
    l <- Sys.readlink(file.path(lib, list.files(lib)))
    cat("library entries:", length(l), " symlinks into cache:", sum(startsWith(l, cache)), "\n")
    for (p in c("DESeq2", "apeglm", "fgsea", "matrixStats", "DBI", "RMySQL", "RMariaDB", "ggplot2", "data.table"))
      cat(sprintf("%-12s %s\n", p, tryCatch(as.character(packageVersion(p, lib.loc = lib)), error = function(e) "MISSING")))
    suppressMessages({ library(DESeq2, lib.loc = lib); library(fgsea, lib.loc = lib) })
    cat("RENV OK\n")'
