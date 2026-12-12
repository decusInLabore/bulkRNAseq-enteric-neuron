#!/bin/bash
#SBATCH --job-name=render_chapters
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=%x.%j.out
# Re-execute selected chapters of a Quarto report book, then render the whole book (skill bulkRNAseq-main-analysis-report-book).
# Usage: PROJECT=<project folder> PROJECT_ID=<id> [BOOK_DIR=01_main_analysis] CHAPTERS="05_x.qmd 06_y.qmd" sbatch --export=ALL render_chapters.sh
# With `freeze: auto` a project render reuses the frozen output of every chapter whose .qmd is unchanged, so a
# change to a shared helper (report_helpers.R, _common.R) only reaches a chapter if it is rendered on its own:
# a single-file render always executes. CHAPTERS = space-separated .qmd names (default: all chapters).
set -euo pipefail
PROJECT=${PROJECT:?set PROJECT to the project folder}
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
BOOK=$PROJECT/scripts/${REPO_NAME:-bulkRNAseq-enteric-neuron}/analysis/${BOOK_DIR:-01_main_analysis}
LIB=$BOOK/renv/library/R-4.5/x86_64-pc-linux-gnu
QHOME=$PROJECT/workdir/quarto_home
mkdir -p "$QHOME" "$PROJECT/workdir/tmp"
CHAPTERS=${CHAPTERS:-$(cd "$BOOK" && ls [0-9][0-9]_*.qmd)}
module purge; ml Singularity/3.6.4
# one container for all renders: a second `singularity exec` in the same job can fail on Singularity 3.6.4
# ("failed to mount squashfs filesystem: file exists")
singularity exec --cleanenv -B /nemo -B /camp -B /flask \
  --env HOME="$QHOME",R_LIBS_USER="$LIB",XDG_CACHE_HOME="$QHOME/.cache",TMPDIR="$PROJECT/workdir/tmp",RN_PROJECT="$PROJECT" \
  "$IMAGE" bash -c "set -e; cd '$BOOK'
    for ch in $CHAPTERS; do echo \"== executing \$ch\"; quarto render \$ch; done
    echo '== full book render'; quarto render"
echo "RENDER EXIT: $?"
