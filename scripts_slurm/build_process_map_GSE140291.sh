#!/bin/bash
#SBATCH --job-name=GSE140291_pmap
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --account=u_babs
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/%x.%j.out
# Build the process map of the main book alone (skill general-nf-metro-dokumentation-skill) - spec check before a render.
set -euo pipefail
BOOK=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/scripts/bulkRNAseq-enteric-neuron/analysis/01_main_analysis
module purge; ml Singularity/3.6.4
singularity exec --cleanenv -B /nemo -B /camp -B /flask /flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif \
  bash -c "cd $BOOK && /nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/envs/nfmetro_venv_py310/bin/python process_map/scripts/build_process_map.py process_map/process_map_spec.py _process_map process_map"
