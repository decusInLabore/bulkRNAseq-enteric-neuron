#!/bin/bash
#SBATCH --job-name=GSE140291_cov_check
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --account=u_babs
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/%x.%j.out
# check_report.py (general-html-report-style) on the rendered 02_coverage_plots book.
set -uo pipefail
PROJECT=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
REPO=$PROJECT/scripts/bulkRNAseq-enteric-neuron; PYLIB=$PROJECT/envs/check_report_pylib
module purge; ml Singularity/3.6.4
singularity exec --cleanenv -B /nemo -B /camp -B /flask --env PYTHONPATH=$PYLIB $IMAGE python3 \
  "$REPO/claude_skills/general-html-report-style/style/check_report.py" "$PROJECT/html_local/02_coverage_plots" \
  --quarto "$REPO/analysis/02_coverage_plots/_quarto.yml" --json "$PROJECT/workdir/02_coverage_plots/check_report.json"
echo "CHECK_REPORT EXIT: $?"
