#!/bin/bash
#SBATCH --job-name=__PROJECT_ID___cov_pre
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=%x.%j.out
# Coverage preprocessing for analysis/__MODULE__ (skill bulkRNAseq-coverageplot-preprocessing).
# Usage: sbatch run_coverage_preprocessing_<project_id>.sh [GENE ...]   (no gene = all genes in coverage_settings.yaml)
set -euo pipefail
PROJECT=__PROJECT_DIR__
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
MOD=$PROJECT/scripts/__REPO__/analysis/__MODULE__
LIB=$MOD/renv/library/R-4.5/x86_64-pc-linux-gnu
module purge; ml Singularity/3.6.4
cd "$MOD"
singularity exec --cleanenv -B /nemo -B /camp -B /flask \
  --env R_LIBS_USER="$LIB",TMPDIR="$PROJECT/workdir/tmp",SLURM_CPUS_PER_TASK="$SLURM_CPUS_PER_TASK" \
  "$IMAGE" Rscript -e '.libPaths(c(Sys.getenv("R_LIBS_USER"), .Library)); source("R/run_coverage_preprocessing.R")' "$@"
