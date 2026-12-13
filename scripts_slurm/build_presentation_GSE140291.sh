#!/bin/bash
#SBATCH --job-name=GSE140291_deck
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --account=u_babs
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/%x.%j.out
# Result-summary deck (skill bulkRNAseq-powerpoint-presentation): (1) pinned python-pptx venv (created once, lock beside it),
# (2) slide-sized process map from the main book's spec (--max-len 30), (3) build_presentation.py: number checks, deck, audit.
set -euo pipefail
PROJECT=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
REPO=$PROJECT/scripts/bulkRNAseq-enteric-neuron
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
VENV=$PROJECT/envs/presentation_venv_py310
PM=$PROJECT/workdir/03_presentation/process_map
module purge; ml Singularity/3.6.4
SX="singularity exec --cleanenv -B /nemo -B /camp -B /flask $IMAGE"
if [ ! -x "$VENV/bin/python" ]; then
  $SX /usr/bin/python3.10 -m venv "$VENV"
  $SX "$VENV/bin/pip" install --quiet "python-pptx==1.0.2" "pandas==2.2.3" "openpyxl==3.1.5" "pillow==11.0.0" "lxml==5.3.0" "pyyaml==6.0.2"
  $SX "$VENV/bin/pip" freeze > "$PROJECT/envs/presentation_venv_py310.lock"
fi
if [ "${SKIP_MAP:-0}" != "1" ]; then
  cp "$REPO/analysis/01_main_analysis/process_map/process_map_spec.py" "$PM/process_map_spec.py"
  $SX bash -c "cd $REPO/analysis/01_main_analysis && $PROJECT/envs/nfmetro_venv_py310/bin/python process_map/scripts/build_process_map.py $PM/process_map_spec.py $PM/_process_map process_map --max-len 30"
  ls -la "$PM/_process_map"
fi
$SX "$VENV/bin/python" "$REPO/claude_skills/bulkRNAseq-powerpoint-presentation/scripts/build_presentation.py" "$REPO/analysis/03_presentation/GSE140291.presentation_spec.yaml" ${OUT:+--out "$OUT"}
echo "DECK EXIT: $?"
