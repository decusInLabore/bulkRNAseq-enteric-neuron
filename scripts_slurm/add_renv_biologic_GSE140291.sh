#!/bin/bash
#SBATCH --job-name=GSE140291_renv_bl
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --account=u_babs
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/%x.%j.out
# Add biologicSeqTools2 (GitHub decusInLabore/biologicSeqTools2, pinned commit) to the 01_main_analysis renv: the house
# function add.category.to.lab.reference.table.hs used by the bioLOGIC website upload (bulkRNAseq-main-build-biologic-website).
# (copy of add_renv_heatmap_GSE140291.sh with another default PKGS)
# Default ComplexHeatmap + circlize: needed by figure_style.R::heatmap_samples, skill general-figure-and-sample-styles-skill)
# to the 01_main_analysis renv for the report book; packages symlinked into the shared renv cache, renv.lock re-snapshot.
set -euo pipefail
PROJECT=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
CACHE_ROOT=/nemo/stp/babs/working/boeings/Projects/reference_data/renv/cache
MOD=$PROJECT/scripts/bulkRNAseq-enteric-neuron/analysis/01_main_analysis
LIB=$MOD/renv/library/R-4.5/x86_64-pc-linux-gnu
module purge; ml Singularity/3.6.4
singularity exec --cleanenv -B /nemo -B /camp -B /flask \
  --env R_LIBS_USER="$LIB",MOD="$MOD",PKGS="${PKGS:-decusInLabore/biologicSeqTools2@a5d1dc94a43a0820168521df8de77f44a9697dbc}",TMPDIR="$PROJECT/workdir/tmp",RENV_CONFIG_PAK_ENABLED=FALSE,RENV_PATHS_CACHE="$CACHE_ROOT",RENV_PATHS_PREFIX_AUTO=FALSE,RENV_CONFIG_CACHE_SYMLINKS=TRUE,PATH=/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin:/opt/conda/bin \
  "$IMAGE" Rscript -e '
    lib <- Sys.getenv("R_LIBS_USER"); mod <- Sys.getenv("MOD"); setwd(mod); .libPaths(c(lib, .Library))
    cache <- renv::paths$cache(); lock <- file.path(mod, "renv.lock")
    options(repos = BiocManager::repositories(version = "3.22"), Ncpus = 8)
    pk <- strsplit(Sys.getenv("PKGS"), " +")[[1]]; renv::install(pk, library = lib, project = mod, prompt = FALSE)
    base_pk <- rownames(installed.packages(lib.loc = .Library, priority = "base"))
    repeat {
      ip <- installed.packages(lib.loc = lib)
      deps <- unique(unlist(tools::package_dependencies(rownames(ip), db = installed.packages(),
                            which = c("Depends", "Imports", "LinkingTo"), recursive = TRUE)))
      miss <- setdiff(deps, c(rownames(ip), base_pk)); if (!length(miss)) break
      cat("adding:", paste(miss, collapse = " "), "\n"); renv::install(miss, library = lib, project = mod, prompt = FALSE)
    }
    real <- list.files(lib)[!nzchar(Sys.readlink(file.path(lib, list.files(lib))))]
    for (p in real) {
      rec <- renv:::renv_snapshot_description(file.path(lib, p)); renv:::renv_cache_synchronize(rec, linkable = TRUE)
      tgt <- renv:::renv_cache_find(rec)
      if (file.exists(tgt)) { unlink(file.path(lib, p), recursive = TRUE); file.symlink(tgt, file.path(lib, p)) }
    }
    renv::snapshot(project = mod, library = lib, lockfile = lock, type = "all", prompt = FALSE)
    for (p in sub("@.*$", "", basename(pk))) { cat(p, as.character(packageVersion(p, lib.loc = lib)), "\n"); suppressMessages(library(p, lib.loc = lib, character.only = TRUE)) }; cat("RENV OK\n")'
