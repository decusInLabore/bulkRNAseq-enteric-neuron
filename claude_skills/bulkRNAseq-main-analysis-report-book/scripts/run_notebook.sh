#!/bin/bash
#SBATCH --job-name=run_notebook
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=%x.%j.out
# Execute the mirror notebook with the project R kernel and export it to HTML.
set -uo pipefail
PROJECT=${PROJECT:?set PROJECT to the project folder}
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
BOOK=$PROJECT/scripts/${REPO_NAME:-bulkRNAseq-enteric-neuron}/analysis/${BOOK_DIR:-01_main_analysis}
LIB=$BOOK/renv/library/R-4.5/x86_64-pc-linux-gnu
VENV=$PROJECT/envs/jupyter_venv_py310
QHOME=$PROJECT/workdir/quarto_home
OUT=$PROJECT/html_local/01_main_analysis
module purge; ml Singularity/3.6.4
singularity exec --cleanenv -B /nemo -B /camp -B /flask \
  --env HOME="$QHOME",R_LIBS_USER="$LIB",TMPDIR="$PROJECT/workdir/tmp",JUPYTER_DATA_DIR="$PROJECT/envs/jupyter_data",PATH="$VENV/bin:/usr/local/bin:/usr/bin:/bin" \
  "$IMAGE" bash -c "cd '$BOOK' && \
     jupyter nbconvert --to notebook --execute --inplace --ExecutePreprocessor.timeout=1800 Main_Analysis.ipynb && \
     jupyter nbconvert --to html --embed-images --output Main_Analysis_notebook --output-dir '$OUT' \
       --HTMLExporter.require_js_url='' --HTMLExporter.mathjax_url='' Main_Analysis.ipynb"
echo "NOTEBOOK EXIT: $?"
# nbconvert emits empty <script src=""> tags once the CDN urls are blanked; the house style forbids
# any external script tag, so strip the empty ones
python3 - "$OUT/Main_Analysis_notebook.html" <<'PY'
import re, sys
p = sys.argv[1]
t = open(p, encoding="utf-8").read()
n = len(re.findall(r'<script[^>]*\bsrc=""[^>]*>\s*</script>', t))
open(p, "w", encoding="utf-8").write(re.sub(r'<script[^>]*\bsrc=""[^>]*>\s*</script>', '', t))
print(f"removed {n} empty script tags")
PY
ls -lh $OUT/Main_Analysis_notebook.html 2>/dev/null
