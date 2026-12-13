#!/bin/bash
#SBATCH --job-name=GSE140291_programs_cleanup
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:20:00
#SBATCH --account=u_babs
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/%x.%j.out
# GSE140291 project runner (generated from claude_skills/bulkRNAseq-programs-decoupler/scripts/run_cleanup_omnipath_cache.sh).
# Remove the raw OmniPath / OmnipathR download cache of the activity book once the module is COMPLETE
# (book rendered, check_report PASSED, published) - skill bulkRNAseq-programs-decoupler, last workflow step.
# Default is a dry run (lists candidates with sizes). Delete with:
#   sbatch --export=ALL,PUBLISHED=yes,DRY_RUN=0[,THRESHOLD_MB=50] <this script>
# Keeps workdir/<book>/resources/ (resource TSVs + provenance JSON used by the book).
set -euo pipefail
export PROJECT=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
export BOOK=04_pathway_tf_activity
export MAIN_HTML=${MAIN_HTML:-Pathway_TF_Activity.html}
bash "$PROJECT/scripts/bulkRNAseq-enteric-neuron/claude_skills/bulkRNAseq-programs-decoupler/scripts/cleanup_omnipath_cache.sh"
