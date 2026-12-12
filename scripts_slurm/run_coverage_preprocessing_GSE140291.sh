#!/bin/bash
#SBATCH --job-name=GSE140291_cov_pre
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --account=u_babs
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/%x.%j.out
# Coverage preprocessing for analysis/02_coverage_plots (skill bulkRNAseq-coverageplot-preprocessing).
# Usage: sbatch run_coverage_preprocessing_<project_id>.sh [GENE ...]   (no gene = all genes in coverage_settings.yaml)
set -euo pipefail
PROJECT=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
MOD=$PROJECT/scripts/bulkRNAseq-enteric-neuron/analysis/02_coverage_plots
LIB=$MOD/renv/library/R-4.5/x86_64-pc-linux-gnu
module purge; ml Singularity/3.6.4
cd "$MOD"
singularity exec --cleanenv -B /nemo -B /camp -B /flask \
  --env R_LIBS_USER="$LIB",TMPDIR="$PROJECT/workdir/tmp",SLURM_CPUS_PER_TASK="$SLURM_CPUS_PER_TASK",SLURM_JOB_ID="$SLURM_JOB_ID" \
  "$IMAGE" Rscript -e '.libPaths(c(Sys.getenv("R_LIBS_USER"), .Library)); source("R/run_coverage_preprocessing.R")' "$@"
