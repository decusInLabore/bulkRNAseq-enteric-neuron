#!/bin/bash
#SBATCH --job-name=@@PROJECT_ID@@_programs_cleanup
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:20:00
#SBATCH --account=@@ACCOUNT@@
#SBATCH --output=@@PROJECT@@/workdir/logs/%x.%j.out
# Remove the raw OmniPath / OmnipathR download cache of the activity book once the module is COMPLETE
# (book rendered, check_report PASSED, published) - skill bulkRNAseq-programs-decoupler, last workflow step.
# Default is a dry run (lists candidates with sizes). Delete with:
#   sbatch --export=ALL,PUBLISHED=yes,DRY_RUN=0[,THRESHOLD_MB=50] <this script>
# Keeps workdir/<book>/resources/ (resource TSVs + provenance JSON used by the book).
set -euo pipefail
export PROJECT=@@PROJECT@@
export BOOK=@@BOOK@@
export MAIN_HTML=${MAIN_HTML:-@@MAIN_QMD@@.html}
bash "$PROJECT/scripts/@@REPO@@/claude_skills/bulkRNAseq-programs-decoupler/scripts/cleanup_omnipath_cache.sh"
