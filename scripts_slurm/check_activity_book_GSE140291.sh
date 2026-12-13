#!/bin/bash
#SBATCH --job-name=GSE140291_check_activity
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --account=u_babs
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/%x.%j.out
# Post-render check of the 04_pathway_tf_activity book (skill general-html-report-style, check_report.py) with the
# image's python 3.10; JSON to workdir/04_pathway_tf_activity/check_report.json (gate of the OmniPath cleanup step).
set -uo pipefail
PROJECT=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
REPO=$PROJECT/scripts/bulkRNAseq-enteric-neuron
CR=$REPO/claude_skills/general-html-report-style/style/check_report.py
BOOK=$REPO/analysis/04_pathway_tf_activity
module purge; ml Singularity/3.6.4
singularity exec --cleanenv -B /nemo -B /camp -B /flask "$IMAGE" /usr/bin/python3.10 "$CR" \
  "$PROJECT/html_local/04_pathway_tf_activity" --main Pathway_TF_Activity.html --quarto "$BOOK/_quarto.yml" \
  --json "$PROJECT/workdir/04_pathway_tf_activity/check_report.json"
rc=$?
echo "CHECK EXIT: $rc"; exit $rc
