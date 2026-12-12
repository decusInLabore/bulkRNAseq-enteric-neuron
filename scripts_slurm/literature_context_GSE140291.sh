#!/bin/bash
#SBATCH --job-name=GSE140291_litctx
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --account=u_babs
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/%x.%j.out
# Literature-context chapter (skill bulkRNAseq-main-analysis-contextualization):
#   1. verify the literature ledger (quotes verbatim in the retrieved sources, <= 2 sentences, page/section, scope of
#      abstract-only papers, retraction flags) and write the retrieval aids into workdir/01_main_analysis/literature/
#   2. render 15_literature_context.qmd (+ the full book, process map last) with render_book_GSE140291.sh
#   3. run check_report.py on html_local/01_main_analysis
# STEP=verify runs step 1 only; STEP=check runs steps 1 and 3. Never run two renders of this book at once (shared numbering registry).
set -euo pipefail
PROJECT=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
REPO=$PROJECT/scripts/bulkRNAseq-enteric-neuron
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
BOOK=$REPO/analysis/01_main_analysis
LIT=$PROJECT/workdir/01_main_analysis/literature
module purge; ml Singularity/3.6.4
echo "== step 1: verify literature ledger"
singularity exec --cleanenv -B /nemo -B /camp -B /flask "$IMAGE" python3 \
  "$REPO/claude_skills/bulkRNAseq-main-analysis-contextualization/scripts/verify_literature.py" \
  --references "$BOOK/literature/GSE140291.literature.references.tsv" \
  --evidence   "$BOOK/literature/GSE140291.literature.evidence.tsv" \
  --sources    "$LIT/sources" --outdir "$LIT" --prefix GSE140291
[ "${STEP:-all}" = "verify" ] && exit 0
if [ "${STEP:-all}" != "check" ]; then
  echo "== step 2: render"
  CHAPTERS="${CHAPTERS:-Main_Analysis.qmd 15_literature_context.qmd}" bash "$REPO/scripts_slurm/render_book_GSE140291.sh"
fi
echo "== step 3: post-render check"
CHECK="$REPO/claude_skills/general-html-report-style/style/check_report.py"
ARGS=("$PROJECT/html_local/01_main_analysis" --quarto "$BOOK/_quarto.yml" --json "$PROJECT/workdir/01_main_analysis/check_report_literature_context.json")
module purge; ml Singularity/3.6.4
# check_report.py --quarto needs PyYAML, which the container python lacks: a pinned copy in envs/ (installed once)
PYLIB=$PROJECT/envs/check_report_pylib
SX="singularity exec --cleanenv -B /nemo -B /camp -B /flask --env PYTHONPATH=$PYLIB $IMAGE"
set +e
if [ ! -d "$PYLIB/yaml" ]; then $SX python3 -m pip install --no-cache-dir --target "$PYLIB" "pyyaml==6.0.2"; fi
$SX python3 "$CHECK" "${ARGS[@]}"; rc=$?
set -e
echo "LITCTX CHECK EXIT: $rc"
exit $rc
