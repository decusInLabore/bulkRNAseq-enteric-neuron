#!/bin/bash
#SBATCH --job-name=GSE140291_render
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --account=u_babs
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/%x.%j.out
# Render the 01_main_analysis book (skills bulkRNAseq-main-analysis-report-book, general-nf-metro-dokumentation-skill).
#   CHAPTERS = space-separated .qmd names to execute (default: all, in sidebar order; then a full book render).
#   FRESH=1 (default when CHAPTERS is empty) deletes the freeze cache and the numbering registry first, so the
#   figure/table counters are rebuilt in sidebar order. The process-map chapter (shown first) is rendered LAST.
#   Never run two renders of this book at once (shared numbering registry).
set -euo pipefail
PROJECT=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
BOOK=$PROJECT/scripts/bulkRNAseq-enteric-neuron/analysis/01_main_analysis
LIB=$BOOK/renv/library/R-4.5/x86_64-pc-linux-gnu
QHOME=$PROJECT/workdir/quarto_home
mkdir -p "$QHOME" "$PROJECT/workdir/tmp"
ORDER=$(grep -E '^    - [A-Za-z0-9_]+\.qmd$' "$BOOK/_quarto.yml" | sed 's/^    - //' | tr '\n' ' ')
if [ -z "${CHAPTERS:-}" ]; then CHAPTERS="$ORDER"; FRESH=${FRESH:-1}; fi
if [ "${FRESH:-0}" = "1" ]; then rm -rf "$BOOK/_freeze" "$BOOK/report_numbering.json"; echo "fresh render: freeze cache and numbering registry removed"; fi
echo "chapters: $CHAPTERS"
module purge; ml Singularity/3.6.4
singularity exec --cleanenv -B /nemo -B /camp -B /flask \
  --env HOME="$QHOME",R_LIBS_USER="$LIB",XDG_CACHE_HOME="$QHOME/.cache",TMPDIR="$PROJECT/workdir/tmp",RN_PROJECT="$PROJECT" \
  "$IMAGE" bash -c "set -e; cd '$BOOK'
    failed=''
    for ch in $CHAPTERS; do echo \"== executing \$ch\"; quarto render \$ch || failed=\"\$failed \$ch\"; done
    if [ -n \"\$failed\" ]; then echo \"== FAILED:\$failed\"; exit 1; fi
    echo '== full book render'; quarto render
    echo '== process map last'; quarto render 00_process_map.qmd"
echo "RENDER EXIT: $?"
