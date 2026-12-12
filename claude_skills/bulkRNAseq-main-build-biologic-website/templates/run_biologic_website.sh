#!/bin/bash
#SBATCH --job-name=biologic_website
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=%x.%j.out
# bioLOGIC website for ${PROJECT_ID:?set PROJECT_ID} (skill bulkRNAseq-main-build-biologic-website): STEP=build|upload|replace|verify_r
set -euo pipefail
PROJECT=${PROJECT:?set PROJECT to the project folder}
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
LIB=$PROJECT/scripts/${REPO_NAME:-bulkRNAseq-enteric-neuron}/analysis/01_main_analysis/renv/library/R-4.5/x86_64-pc-linux-gnu
mkdir -p "$PROJECT/workdir/02_biologic_website" "$PROJECT/workdir/tmp"
module purge; ml Singularity/3.6.4
singularity exec --cleanenv --no-home -B /nemo -B /camp -B /flask \
  --env RN_PROJECT="$PROJECT",PROJECT_ID="$PROJECT_ID",REPO_NAME="${REPO_NAME:-bulkRNAseq-enteric-neuron}",GTF="${GTF:-}",R_LIBS_USER="$LIB",STEP="${STEP:-build}",TABLES="${TABLES:-main}",TMPDIR="$PROJECT/workdir/tmp" \
  "$IMAGE" Rscript "$PROJECT/scripts/${REPO_NAME:-bulkRNAseq-enteric-neuron}/scripts_slurm/biologic_website_${PROJECT_ID}.R"
echo "STEP ${STEP:-build} EXIT: $?"
