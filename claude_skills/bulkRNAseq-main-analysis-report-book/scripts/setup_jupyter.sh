#!/bin/bash
#SBATCH --job-name=setup_jupyter
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=%x.%j.out
# Project jupyter environment + R kernel, so the mirror notebook can be executed in the container
# (skill bulkRNAseq-main-analysis-report-book).
# Usage: PROJECT=<project folder> PROJECT_ID=<id> [BOOK_DIR=01_main_analysis] sbatch --export=ALL setup_jupyter.sh
# The venv MUST be built on the image's system Python 3.10 (/usr/bin/python3.10). `python3` on the image PATH is
# Miniconda's (/opt/conda/bin, currently 3.14), which would silently give a 3.14 venv.
# One `singularity exec` for all steps: a second exec in the same job can fail on Singularity 3.6.4.
set -euo pipefail
PROJECT=${PROJECT:?set PROJECT to the project folder}
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
BOOK=$PROJECT/scripts/${REPO_NAME:-bulkRNAseq-enteric-neuron}/analysis/${BOOK_DIR:-01_main_analysis}
LIB=$BOOK/renv/library/R-4.5/x86_64-pc-linux-gnu
VENV=$PROJECT/envs/jupyter_venv_py310
PY=/usr/bin/python3.10
QHOME=$PROJECT/workdir/quarto_home
mkdir -p "$QHOME" "$PROJECT/workdir/tmp" "$PROJECT/envs"
module purge; ml Singularity/3.6.4
singularity exec --cleanenv -B /nemo -B /camp -B /flask \
  --env HOME="$QHOME",R_LIBS_USER="$LIB",TMPDIR="$PROJECT/workdir/tmp",XDG_CACHE_HOME="$QHOME/.cache",JUPYTER_DATA_DIR="$PROJECT/envs/jupyter_data" \
  "$IMAGE" bash -c "set -euo pipefail
    $PY --version
    if [ ! -x '$VENV/bin/jupyter' ]; then
      $PY -m venv '$VENV'
      '$VENV/bin/pip' install --quiet --upgrade pip
      '$VENV/bin/pip' install --quiet jupyter-client nbclient nbformat nbconvert ipykernel
    fi
    V=\$('$VENV/bin/python' -c 'import sys; print(\"%d.%d\" % sys.version_info[:2])')
    [ \"\$V\" = 3.10 ] || { echo \"venv python is \$V, expected 3.10\"; exit 1; }
    '$VENV/bin/python' --version
    '$VENV/bin/jupyter' --version | head -5
    export PATH='$VENV/bin':/usr/local/bin:/usr/bin:/bin
    Rscript -e 'IRkernel::installspec(name=\"ir45\", displayname=\"R 4.5 ($PROJECT_ID)\", user=TRUE); cat(\"IRKERNEL OK\n\")'
    jupyter kernelspec list
    # environment record (skill general-reproducible-analysis-environment)
    '$VENV/bin/pip' freeze > '$PROJECT/envs/venv.lock'
    { echo \"venv: $VENV\"; echo \"python: \$('$VENV/bin/python' --version 2>&1)\"; echo \"base interpreter: $PY\";
      echo \"date: \$(date -Iseconds)\"; } > '$PROJECT/envs/venv_python_version.txt'
    cat '$PROJECT/envs/venv_python_version.txt'"
echo "SETUP EXIT: $?"
