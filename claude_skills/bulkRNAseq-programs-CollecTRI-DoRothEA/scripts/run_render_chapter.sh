#!/bin/bash
#SBATCH --job-name=@@PROJECT_ID@@_render_tf
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --account=@@ACCOUNT@@
#SBATCH --output=@@PROJECT@@/workdir/logs/%x.%j.out
# Slurm template (skill bulkRNAseq-programs-CollecTRI-DoRothEA). Test-render ONE chapter of the pathway / TF
# activity book (default 03_tf_activity.qmd) into html_local/<book>/. The full book render (numbering across
# chapters, notebook) is the book step's job. Never run two renders of the same book at once (shared numbering
# registry report_numbering.json) - check squeue first.
set -euo pipefail
PROJECT=@@PROJECT@@
IMAGE=@@IMAGE@@
BOOK=$PROJECT/scripts/@@REPO@@/analysis/@@BOOK@@
LIB=$BOOK/renv/library/R-4.5/x86_64-pc-linux-gnu
QHOME=$PROJECT/workdir/quarto_home
CH=${CHAPTER:-03_tf_activity.qmd}
mkdir -p "$QHOME" "$PROJECT/workdir/tmp"
module purge; ml Singularity/3.6.4
singularity exec --cleanenv -B /nemo -B /camp -B /flask \
  --env HOME="$QHOME",R_LIBS_USER="$LIB",XDG_CACHE_HOME="$QHOME/.cache",TMPDIR="$PROJECT/workdir/tmp",RN_PROJECT="$PROJECT" \
  "$IMAGE" bash -c "set -e; cd '$BOOK'; quarto render '$CH'"
echo "RENDER EXIT: $?"
