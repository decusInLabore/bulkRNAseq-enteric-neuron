#!/bin/bash
#SBATCH --job-name=GSE140291_deseq2
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/%x.%j.out
# DESeq2 analysis for the GSE140291 01_main_analysis book (skill bulkRNAseq-main-deseq2-analysis).
# Runs inside the project apptainer image; never on a login node.
# R library: analysis/01_main_analysis/renv (symlinks into the shared renv cache), built / restored from
# analysis/01_main_analysis/renv.lock by setup_renv_main_GSE140291.sh (no SEED from another project).
set -euo pipefail
PROJECT=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
BOOK=$PROJECT/scripts/bulkRNAseq-enteric-neuron/analysis/01_main_analysis
LIB=$BOOK/renv/library/R-4.5/x86_64-pc-linux-gnu
SCRIPT=${SCRIPT:-$PROJECT/scripts/bulkRNAseq-enteric-neuron/scripts_slurm/deseq2_analysis_GSE140291.R}
module purge
ml Singularity/3.6.4
command -v singularity >/dev/null || { echo "singularity missing"; exit 1; }
[ -d "$LIB" ] && [ -f "$BOOK/renv.lock" ] || { echo "R library / renv.lock missing - run setup_renv_main_GSE140291.sh first"; exit 1; }
echo "node $(hostname)  $(date -Iseconds)  R library: $(ls "$LIB" | wc -l) packages  script: $SCRIPT"
singularity exec --cleanenv --no-home -B /nemo -B /camp -B /flask \
    --env RN_PROJECT="$PROJECT",R_LIBS_USER="$LIB",SLURM_CPUS_PER_TASK=${SLURM_CPUS_PER_TASK:-1},OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1},OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1} \
    "$IMAGE" Rscript -e ".libPaths(c(Sys.getenv('R_LIBS_USER'), .Library)); source('$SCRIPT')"
echo "finished $(date -Iseconds)"
