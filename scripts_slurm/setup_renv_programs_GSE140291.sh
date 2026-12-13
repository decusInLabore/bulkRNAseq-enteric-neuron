#!/bin/bash
#SBATCH --job-name=GSE140291_programs_renv
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --account=u_babs
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/%x.%j.out
# GSE140291 project runner (generated from claude_skills/bulkRNAseq-programs-decoupler/scripts/setup_renv_module.sh).
# Module renv for the pathway / TF activity book (skill bulkRNAseq-programs-decoupler).
# House pattern (as the other books): library in <book>/renv/library/R-4.5/x86_64-pc-linux-gnu, every package a
# SYMLINK into the shared renv cache (no platform prefix), renv.lock next to _quarto.yml, Bioconductor 3.22.
# decoupleR + OmnipathR for the activities, the rest for the house helpers (report_helpers.R, figure_style.R)
# and the IRkernel / rpy2 notebook. One singularity exec per job.
set -euo pipefail
PROJECT=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
CACHE_ROOT=/nemo/stp/babs/working/boeings/Projects/reference_data/renv/cache
MOD=$PROJECT/scripts/bulkRNAseq-enteric-neuron/analysis/04_pathway_tf_activity
LIB=$MOD/renv/library/R-4.5/x86_64-pc-linux-gnu
OPC=$PROJECT/workdir/$(basename "$MOD")/omnipath_cache   # OmnipathR writes a log / cache when loaded: keep it here, never ~ or the repo
mkdir -p "$LIB" "$PROJECT/workdir/tmp" "$OPC/cache" "$OPC/xdg_cache" "$OPC/xdg_config" "$OPC/xdg_data" "$OPC/log"
module purge; ml Singularity/3.6.4
singularity exec --cleanenv -B /nemo -B /camp -B /flask \
  --env R_LIBS_USER="$LIB",MOD="$MOD",TMPDIR="$PROJECT/workdir/tmp",RENV_CONFIG_PAK_ENABLED=FALSE,RENV_PATHS_CACHE="$CACHE_ROOT",RENV_PATHS_PREFIX_AUTO=FALSE,RENV_CONFIG_CACHE_SYMLINKS=TRUE,XDG_CACHE_HOME="$OPC/xdg_cache",XDG_CONFIG_HOME="$OPC/xdg_config",XDG_DATA_HOME="$OPC/xdg_data",R_USER_CACHE_DIR="$OPC/xdg_cache",R_USER_CONFIG_DIR="$OPC/xdg_config",R_USER_DATA_DIR="$OPC/xdg_data",PATH=/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin:/opt/conda/bin \
  --pwd "$OPC" "$IMAGE" Rscript -e '
    lib <- Sys.getenv("R_LIBS_USER"); mod <- Sys.getenv("MOD")   # cwd stays in omnipath_cache (OmnipathR log)
    .libPaths(c(lib, .Library))       # module library + base R only: everything else comes from the cache
    cache <- renv::paths$cache(); cat("renv cache:", cache, "\n")
    if (!requireNamespace("BiocManager", lib.loc = lib, quietly = TRUE))
      renv::install("BiocManager", library = lib, project = mod, prompt = FALSE)
    options(repos = BiocManager::repositories(version = "3.22"), Ncpus = 8)
    pk <- c("BiocManager", "BiocVersion", "decoupleR", "OmnipathR", "data.table", "dplyr", "tidyr", "tibble",
            "jsonlite", "yaml", "ggplot2", "patchwork", "scales", "ggrepel", "DT", "openxlsx", "htmltools",
            "base64enc", "knitr", "rmarkdown", "ComplexHeatmap", "circlize", "IRkernel")
    renv::install(pk, library = lib, project = mod, prompt = FALSE)
    ## OmnipathR pinned to a GitHub commit: the Bioconductor 3.22 release (3.18.4) cannot parse the current OMA
    ## species file (comment lines + GTDB column) and every non-human organism lookup fails; fixed upstream in
    ## a7c05f9a87 (2026-09-30). Pin = saezlab/OmnipathR master 2868244 (v4.1.3). Drop the pin once the Bioc release has it.
    renv::install(Sys.getenv("OMNIPATHR_REF", "saezlab/OmnipathR@2868244da3538b5ae31a04230967c9af7bd6d7f5"),
                  library = lib, project = mod, prompt = FALSE)
    base_pk <- rownames(installed.packages(lib.loc = .Library, priority = "base"))
    repeat {   # close the dependency tree inside the module library
      ip <- installed.packages(lib.loc = lib)
      deps <- unique(unlist(tools::package_dependencies(rownames(ip), db = installed.packages(),
                            which = c("Depends", "Imports", "LinkingTo"), recursive = TRUE)))
      miss <- setdiff(deps, c(rownames(ip), base_pk)); if (!length(miss)) break
      cat("adding:", paste(miss, collapse = " "), "\n"); renv::install(miss, library = lib, project = mod, prompt = FALSE)
    }
    real <- list.files(lib)[!nzchar(Sys.readlink(file.path(lib, list.files(lib))))]
    if (length(real)) {        # anything still a real directory is moved into the shared cache and linked back
      cat("linking into cache:", paste(real, collapse = " "), "\n")
      for (p in real) {
        rec <- renv:::renv_snapshot_description(file.path(lib, p)); renv:::renv_cache_synchronize(rec, linkable = TRUE)
        tgt <- renv:::renv_cache_find(rec)
        if (file.exists(tgt)) { unlink(file.path(lib, p), recursive = TRUE); file.symlink(tgt, file.path(lib, p)) }
      }
    }
    l <- Sys.readlink(file.path(lib, list.files(lib)))
    cat("library entries:", length(l), " symlinks into cache:", sum(startsWith(l, cache)), "\n")
    stopifnot(all(startsWith(l, cache)))
    options(omnipathr.logdir = file.path(Sys.getenv("XDG_CACHE_HOME"), "..", "log"))
    for (p in c("decoupleR", "OmnipathR", "ggplot2", "ComplexHeatmap", "DT", "IRkernel")) {
      cat(sprintf("%-15s %s\n", p, as.character(packageVersion(p, lib.loc = lib))))
      suppressMessages(library(p, lib.loc = lib, character.only = TRUE))
    }
    renv::snapshot(project = mod, library = lib, lockfile = file.path(mod, "renv.lock"), type = "all", prompt = FALSE)
    cat("RENV OK\n")'
