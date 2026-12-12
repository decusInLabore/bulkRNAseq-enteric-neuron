#!/bin/bash
#SBATCH --job-name=GSE140291_nfmetro_venv
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --account=u_babs
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/%x.%j.out
# python venv for the process map (skill general-nf-metro-dokumentation-skill): nf-metro 0.7.2 (python 3.10) + cairosvg,
# built inside the project container with /usr/bin/python3.10 (general-reproducible-analysis-environment); record envs/nfmetro_venv.lock
set -euo pipefail
PROJECT=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
VENV=$PROJECT/envs/nfmetro_venv_py310
module purge; ml Singularity/3.6.4
singularity exec --cleanenv -B /nemo -B /camp -B /flask --env TMPDIR=$PROJECT/workdir/tmp,PIP_CACHE_DIR=$PROJECT/workdir/tmp/pip_cache "$IMAGE" bash -c "set -e
  [ -x $VENV/bin/python ] || /usr/bin/python3.10 -m venv $VENV
  $VENV/bin/python -c 'import sys; assert sys.version_info[:2]==(3,10), sys.version'
  $VENV/bin/pip install -q --upgrade pip
  $VENV/bin/pip install -q 'nf-metro==0.7.2' 'cairosvg>=2.5' pandas tabulate
  $VENV/bin/python -c 'import nf_metro, cairosvg, pandas; print(\"nf-metro\", nf_metro.__version__, \"cairosvg\", cairosvg.__version__)'
  $VENV/bin/pip freeze > $PROJECT/envs/nfmetro_venv.lock
  echo VENV OK"
