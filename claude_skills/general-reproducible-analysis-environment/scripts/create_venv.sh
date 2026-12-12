#!/usr/bin/env bash
# create_venv.sh - run INSIDE the container (apptainer exec $CONTAINER_IMG bash scripts/create_venv.sh)
# Creates $PROJECT_VENV with the container's python 3.10, installs the Jupyter/rpy2 base set and registers
# the venv as a Jupyter kernel whose environment already points to the container's R (R_HOME, LD_LIBRARY_PATH),
# so rpy2 finds R 4.5.0 even before the notebook's start-up cell runs. Project packages are added later with pip and recorded in envs/venv.lock.
set -euo pipefail
: "${PROJECT_VENV:?source envs/env.\$USER.sh first}"
# Use the image's system Python 3.10 explicitly: `python3` on the image PATH is Miniconda's (/opt/conda/bin,
# currently 3.14) and would silently give a 3.14 venv.
PY=${VENV_PYTHON:-/usr/bin/python3.10}
if [ ! -x "$PROJECT_VENV/bin/python" ]; then
  "$PY" -m venv "$PROJECT_VENV"
fi
V=$("$PROJECT_VENV/bin/python" -c 'import sys; print("%d.%d" % sys.version_info[:2])')
[ "$V" = 3.10 ] || { echo "venv $PROJECT_VENV is python $V, expected 3.10 - remove it and re-run"; exit 1; }
source "$PROJECT_VENV/bin/activate"
python -m pip install --upgrade pip
python -m pip install ipykernel jupyter rpy2 anndata2ri nbconvert nbstripout
# typical single-cell stack (edit as needed): scanpy anndata geosketch scvi-tools ...
python -m ipykernel install --user --name "$(basename "$PROJECT_VENV")" \
       --display-name "$(basename "$PROJECT_VENV") (Python $(python -c 'import platform;print(platform.python_version())'))" \
       --env R_HOME /usr/local/lib/R \
       --env LD_LIBRARY_PATH /usr/local/lib/R/lib:/.singularity.d/libs
python --version; echo "venv ready: $PROJECT_VENV"
# unusual dependencies that pip cannot provide: conda inside the container (/opt/conda), e.g.
#   conda create -p "$PROJECT_VENV-conda" -c conda-forge -c bioconda <pkg>   (document it in envs/ENVIRONMENT.md)
