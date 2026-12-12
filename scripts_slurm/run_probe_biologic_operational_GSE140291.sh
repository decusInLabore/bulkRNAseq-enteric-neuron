#!/bin/bash
#SBATCH --job-name=GSE140291_blprobe
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --account=u_babs
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/%x.%j.out
# bioLOGIC website for GSE140291 (skill bulkRNAseq-main-build-biologic-website): STEP=build|upload|replace|verify_r
set -euo pipefail
PROJECT=${PROJECT:-/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis}
PROJECT_ID=${PROJECT_ID:-GSE140291}
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
LIB=$PROJECT/scripts/${REPO_NAME:-bulkRNAseq-enteric-neuron}/analysis/01_main_analysis/renv/library/R-4.5/x86_64-pc-linux-gnu
mkdir -p "$PROJECT/workdir/02_biologic_website" "$PROJECT/workdir/tmp"
module purge; ml Singularity/3.6.4
singularity exec --cleanenv --no-home -B /nemo -B /camp -B /flask \
  --env RN_PROJECT="$PROJECT",PROJECT_ID="$PROJECT_ID",REPO_NAME="${REPO_NAME:-bulkRNAseq-enteric-neuron}",GTF="${GTF:-}",R_LIBS_USER="$LIB",STEP="${STEP:-build}",TABLES="${TABLES:-main}",TMPDIR="$PROJECT/workdir/tmp" \
  "$IMAGE" Rscript "$PROJECT/scripts/${REPO_NAME:-bulkRNAseq-enteric-neuron}/scripts_slurm/probe_biologic_operational_${PROJECT_ID}.R"
echo "STEP ${STEP:-build} EXIT: $?"
