#!/bin/bash
#SBATCH --job-name=GSE140291_cov_renv
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --account=u_babs
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/%x.%j.out
# Module renv for analysis/02_coverage_plots (skill bulkRNAseq-coverageplot-preprocessing).
# Same pattern as the main analysis: the library lives in the book folder at
# renv/library/R-4.5/x86_64-pc-linux-gnu, every package is a SYMLINK into the shared renv cache
#   /nemo/stp/babs/working/boeings/Projects/reference_data/renv/cache/v5/R-4.5/x86_64-pc-linux-gnu
# (no platform prefix - the container default 'linux-ubuntu-jammy/' is switched off), the book uses it
# via R_LIBS_USER, and renv.lock sits next to _quarto.yml. Bioconductor 3.22 (Rsamtools 2.26 /
# GenomicAlignments 1.46 / rtracklayer 1.70 need GenomicRanges >= 1.61). One singularity exec per job.
set -euo pipefail
PROJECT=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
CACHE_ROOT=/nemo/stp/babs/working/boeings/Projects/reference_data/renv/cache
MOD=$PROJECT/scripts/bulkRNAseq-enteric-neuron/analysis/02_coverage_plots
LIB=$MOD/renv/library/R-4.5/x86_64-pc-linux-gnu
QHOME=$PROJECT/workdir/quarto_home
mkdir -p "$LIB" "$PROJECT/workdir/tmp"
module purge; ml Singularity/3.6.4
singularity exec --cleanenv -B /nemo -B /camp -B /flask \
  --env R_LIBS_USER="$LIB",MOD="$MOD",TMPDIR="$PROJECT/workdir/tmp",RENV_CONFIG_PAK_ENABLED=FALSE,RENV_PATHS_CACHE="$CACHE_ROOT",RENV_PATHS_PREFIX_AUTO=FALSE,RENV_CONFIG_CACHE_SYMLINKS=TRUE,PATH=/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin:/opt/conda/bin \
  "$IMAGE" Rscript -e '
    lib <- Sys.getenv("R_LIBS_USER"); mod <- Sys.getenv("MOD"); setwd(mod)
    ## only the module library and the base R library: everything else must come from the cache
    .libPaths(c(lib, .Library))
    cache <- renv::paths$cache()
    cat("renv cache:", cache, "\n")
    stopifnot(cache == "/nemo/stp/babs/working/boeings/Projects/reference_data/renv/cache/v5/R-4.5/x86_64-pc-linux-gnu")
    if (!requireNamespace("BiocManager", lib.loc = lib, quietly = TRUE))
      renv::install("BiocManager", library = lib, project = mod, prompt = FALSE)
    options(repos = BiocManager::repositories(version = "3.22"), Ncpus = 8)
    ## XML: link the build already in the shared cache (a source build picks up the conda
    ## libxml2 headers and fails; system /usr/bin is first on PATH as a second guard)
    renv::install("XML@3.99-0.23", library = lib, project = mod, prompt = FALSE)
    pk <- c("BiocManager", "BiocVersion", "Rsamtools", "GenomicAlignments", "rtracklayer", "GenomicRanges",
            "IRanges", "S4Vectors", "DESeq2", "data.table", "ggplot2", "patchwork", "scales", "jsonlite", "yaml", "dplyr",
            "DT", "openxlsx", "htmltools", "base64enc", "knitr", "rmarkdown", "ggrepel", "IRkernel")
    renv::install(pk, library = lib, project = mod, prompt = FALSE)
    base_pk <- rownames(installed.packages(lib.loc = .Library, priority = "base"))
    repeat {   # close the dependency tree inside the module library
      ip <- installed.packages(lib.loc = lib)
      deps <- unique(unlist(tools::package_dependencies(rownames(ip), db = installed.packages(),
                            which = c("Depends", "Imports", "LinkingTo"), recursive = TRUE)))
      miss <- setdiff(deps, c(rownames(ip), base_pk))
      if (!length(miss)) break
      cat("adding:", paste(miss, collapse = " "), "\n")
      renv::install(miss, library = lib, project = mod, prompt = FALSE)
    }
    ## anything still a real directory is moved into the shared cache and linked back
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
    l <- Sys.readlink(file.path(lib, list.files(lib)))
    cat("library entries:", length(l), " symlinks into cache:", sum(startsWith(l, cache)), "\n")
    stopifnot(all(startsWith(l, cache)))
    for (p in c("Rsamtools", "GenomicAlignments", "rtracklayer", "GenomicRanges", "DESeq2", "ggplot2", "patchwork"))
      cat(sprintf("%-18s %s\n", p, as.character(packageVersion(p, lib.loc = lib))))
    suppressMessages({library(Rsamtools, lib.loc = lib); library(GenomicAlignments, lib.loc = lib); library(rtracklayer, lib.loc = lib)})
    renv::snapshot(project = mod, library = lib, lockfile = file.path(mod, "renv.lock"), type = "all", prompt = FALSE)
    cat("RENV OK\n")'
