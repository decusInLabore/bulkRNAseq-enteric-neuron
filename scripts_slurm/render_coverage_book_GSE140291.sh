#!/bin/bash
#SBATCH --job-name=GSE140291_cov_render
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --account=u_babs
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/%x.%j.out
# Render the 02_coverage_plots book (skill bulkRNAseq-main-analysis-report-book). CHAPTERS = space-separated .qmd
# names to execute first (default: all); then the full book render. One singularity exec per job.
set -euo pipefail
PROJECT=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
BOOK=$PROJECT/scripts/bulkRNAseq-enteric-neuron/analysis/02_coverage_plots
LIB=$BOOK/renv/library/R-4.5/x86_64-pc-linux-gnu
QHOME=$PROJECT/workdir/quarto_home
mkdir -p "$QHOME" "$PROJECT/workdir/tmp"
# execute in sidebar order (main page first): the figure/table numbering registry is filled in that order
CHAPTERS=${CHAPTERS:-"Coverage_Plots.qmd $(cd "$BOOK" && ls [0-9][0-9]_*.qmd | tr "\n" " ")"}
module purge; ml Singularity/3.6.4
singularity exec --cleanenv -B /nemo -B /camp -B /flask \
  --env HOME="$QHOME",R_LIBS_USER="$LIB",XDG_CACHE_HOME="$QHOME/.cache",TMPDIR="$PROJECT/workdir/tmp",RN_PROJECT="$PROJECT" \
  "$IMAGE" bash -c "set -e; cd '$BOOK'
    for ch in $CHAPTERS; do echo \"== executing \$ch\"; quarto render \$ch; done
    echo '== full book render'; quarto render"
echo "RENDER EXIT: $?"
