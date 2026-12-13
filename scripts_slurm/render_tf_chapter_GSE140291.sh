#!/bin/bash
#SBATCH --job-name=GSE140291_render_tf
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --account=u_babs
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/%x.%j.out
# GSE140291 project runner (generated from claude_skills/bulkRNAseq-programs-CollecTRI-DoRothEA/scripts/run_render_chapter.sh; skill bulkRNAseq-programs-CollecTRI-DoRothEA). Test-render ONE chapter of the pathway / TF
# activity book (default 03_tf_activity.qmd) into html_local/<book>/. The full book render (numbering across
# chapters, notebook) is the book step's job. Never run two renders of the same book at once (shared numbering
# registry report_numbering.json) - check squeue first.
set -euo pipefail
PROJECT=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
BOOK=$PROJECT/scripts/bulkRNAseq-enteric-neuron/analysis/04_pathway_tf_activity
LIB=$BOOK/renv/library/R-4.5/x86_64-pc-linux-gnu
QHOME=$PROJECT/workdir/quarto_home
CH=${CHAPTER:-03_tf_activity.qmd}
mkdir -p "$QHOME" "$PROJECT/workdir/tmp"
module purge; ml Singularity/3.6.4
singularity exec --cleanenv -B /nemo -B /camp -B /flask \
  --env HOME="$QHOME",R_LIBS_USER="$LIB",XDG_CACHE_HOME="$QHOME/.cache",TMPDIR="$PROJECT/workdir/tmp",RN_PROJECT="$PROJECT" \
  "$IMAGE" bash -c "set -e; cd '$BOOK'; quarto render '$CH'"
echo "RENDER EXIT: $?"
