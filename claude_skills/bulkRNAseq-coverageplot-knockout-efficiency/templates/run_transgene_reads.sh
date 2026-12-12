#!/bin/bash
#SBATCH --job-name=__PROJECT_ID___egfp
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=04:00:00
#SBATCH --output=%x.%j.out
# eGFP (transgene) reads among the unmapped reads (skill bulkRNAseq-coverageplot-knockout-efficiency)
set -euo pipefail
PROJECT=__PROJECT_DIR__
MOD=$PROJECT/scripts/__REPO__/analysis/__MODULE__
module purge; ml Singularity/3.6.4
cd "$MOD"
singularity exec --cleanenv -B /nemo -B /camp -B /flask \
  --env R_LIBS_USER="$MOD/renv/library/R-4.5/x86_64-pc-linux-gnu",TMPDIR="$PROJECT/workdir/tmp",SLURM_CPUS_PER_TASK="$SLURM_CPUS_PER_TASK" \
  /flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif \
  Rscript -e '.libPaths(c(Sys.getenv("R_LIBS_USER"), .Library)); source("R/count_transgene_reads.R")'
