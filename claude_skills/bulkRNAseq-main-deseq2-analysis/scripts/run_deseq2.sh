#!/bin/bash
#SBATCH --job-name=GSE140291_deseq2
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=%x.%j.out
# DESeq2 analysis for the GSE140291 Main_Analysis book (skill bulkRNAseq-main-deseq2-analysis).
# Runs inside the project apptainer image; never on a login node.
set -euo pipefail

PROJECT=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
BOOK=$PROJECT/scripts/bulkRNAseq-enteric-neuron/analysis/01_main_analysis
LIB=$BOOK/renv/library/R-4.5/x86_64-pc-linux-gnu
SEED=<an existing project whose renv was built for the same R version, or "" to restore from the lockfile>

module purge
ml Singularity/3.6.4
command -v singularity >/dev/null || { echo "singularity missing"; exit 1; }

# Project R library: entries are symlinks into the shared renv cache, so seeding is instant and small.
# Point SEED at a project whose renv was built against the same R version and the same cache, or leave it
# empty and restore from a lockfile instead (slower, because anything not cached has to be built).
if [ ! -d "$LIB" ]; then
    echo "seeding the project R library from $SEED (same R version, same renv cache)"
    mkdir -p "$(dirname "$LIB")"
    cp -a "$SEED/renv/library/R-4.5/x86_64-pc-linux-gnu" "$LIB"
    cp -n "$SEED/renv.lock" "$BOOK/renv.lock" 2>/dev/null || true
fi
echo "R library: $(ls "$LIB" | wc -l) packages"

export RN_PROJECT="$PROJECT"
singularity exec --cleanenv --no-home -B /nemo -B /camp -B /flask \
    --env RN_PROJECT="$PROJECT",R_LIBS_USER="$LIB" \
    "$IMAGE" Rscript "$PROJECT/scripts/bulkRNAseq-enteric-neuron/scripts_slurm/deseq2_analysis_GSE140291.R"
