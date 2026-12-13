#!/bin/bash
#SBATCH --job-name=GSE140291_render_activity
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --account=u_babs
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/%x.%j.out
# Render the 04_pathway_tf_activity book (skills bulkRNAseq-main-analysis-report-book, bulkRNAseq-programs-decoupler).
#   CHAPTERS = space-separated .qmd names to execute (default: all, in render-list order; then a full book render).
#   FRESH=1 (default when CHAPTERS is empty) deletes the freeze cache, the numbering registry and the rendered
#   output folder first, so the figure/table counters are rebuilt in chapter order.
#   Never run two renders of this book at once (shared numbering registry). The notebook page is written
#   afterwards by run_notebook_activity_GSE140291.sh (a fresh render removes it).
set -euo pipefail
PROJECT=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
BOOK=$PROJECT/scripts/bulkRNAseq-enteric-neuron/analysis/04_pathway_tf_activity
OUT=$PROJECT/html_local/04_pathway_tf_activity
LIB=$BOOK/renv/library/R-4.5/x86_64-pc-linux-gnu
QHOME=$PROJECT/workdir/quarto_home
mkdir -p "$QHOME" "$PROJECT/workdir/tmp"
ORDER=$(grep -E '^    - [A-Za-z0-9_]+\.qmd$' "$BOOK/_quarto.yml" | sed 's/^    - //' | tr '\n' ' ')
if [ -z "${CHAPTERS:-}" ]; then CHAPTERS="$ORDER"; FRESH=${FRESH:-1}; fi
if [ "${FRESH:-0}" = "1" ]; then
  rm -rf "$BOOK/_freeze" "$BOOK/report_numbering.json" "$OUT"
  echo "fresh render: freeze cache, numbering registry and $OUT removed"
fi
echo "chapters: $CHAPTERS"
module purge; ml Singularity/3.6.4
singularity exec --cleanenv -B /nemo -B /camp -B /flask \
  --env HOME="$QHOME",R_LIBS_USER="$LIB",XDG_CACHE_HOME="$QHOME/.cache",TMPDIR="$PROJECT/workdir/tmp",RN_PROJECT="$PROJECT",RN_SLURM_JOB="${SLURM_JOB_ID:-none}" \
  "$IMAGE" bash -c "set -e; cd '$BOOK'
    failed=''
    for ch in $CHAPTERS; do echo \"== executing \$ch\"; quarto render \$ch || failed=\"\$failed \$ch\"; done
    if [ -n \"\$failed\" ]; then echo \"== FAILED:\$failed\"; exit 1; fi
    echo '== full book render'; quarto render"
echo "RENDER EXIT: $?"
cat "$BOOK/report_numbering.json"
