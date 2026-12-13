#!/bin/bash
#SBATCH --job-name=GSE140291_jupyter_venv
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --account=u_babs
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/%x.%j.out
# Project Jupyter venv for the rpy2 notebooks (skill general-reproducible-analysis-environment, scripts/create_venv.sh):
# python 3.10 venv INSIDE the project container (system /usr/bin/python3.10), jupyter + rpy2 + nbconvert + nbstripout,
# kernel "jupyter_venv_py310" registered into envs/jupyter_data with R_HOME / LD_LIBRARY_PATH of the container R 4.5.0;
# nbstripout filter installed in the repo clone; environment record (document_env.sh) written to envs/.
# One singularity exec for all steps (a second exec in one job can fail on Singularity 3.6.4).
set -euo pipefail
PROJECT=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
REPO=$PROJECT/scripts/bulkRNAseq-enteric-neuron
SK=$REPO/claude_skills/general-reproducible-analysis-environment/scripts
QHOME=$PROJECT/workdir/quarto_home
mkdir -p "$QHOME" "$PROJECT/workdir/tmp/pip_cache" "$PROJECT/envs/jupyter_data"
module purge; ml Singularity/3.6.4
singularity exec --cleanenv -B /nemo -B /camp -B /flask \
  --env USER="${USER:-boeings}",HOME="$QHOME",TMPDIR="$PROJECT/workdir/tmp",XDG_CACHE_HOME="$QHOME/.cache",PIP_CACHE_DIR="$PROJECT/workdir/tmp/pip_cache",JUPYTER_DATA_DIR="$PROJECT/envs/jupyter_data",R_HOME=/usr/local/lib/R,CONTAINER_IMG="$IMAGE" \
  "$IMAGE" bash -c "set -euo pipefail
    source '$PROJECT/envs/env.boeings.sh'
    echo PROJECT_VENV=\$PROJECT_VENV
    bash '$SK/create_venv.sh'
    '$PROJECT/envs/jupyter_venv_py310/bin/python' -c 'from importlib.metadata import version as v; print(\"rpy2\", v(\"rpy2\"), \"| nbconvert\", v(\"nbconvert\"), \"| nbstripout\", v(\"nbstripout\"))'
    '$PROJECT/envs/jupyter_venv_py310/bin/jupyter' kernelspec list
    bash '$SK/setup_nbstripout.sh' '$REPO' || echo 'WARNING: nbstripout setup failed'
    bash '$SK/document_env.sh' '$PROJECT' || echo 'WARNING: document_env.sh failed'
    ls -l '$PROJECT/envs'"
echo "SETUP EXIT: $?"
