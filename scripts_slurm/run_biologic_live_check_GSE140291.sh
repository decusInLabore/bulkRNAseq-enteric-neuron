#!/bin/bash
#SBATCH --job-name=GSE140291_linkcheck
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --account=u_babs
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/%x.%j.out
# check_links.py (skill bulkRNAseq-main-build-biologic-website) with the image's python3.10 (Crick CA certificates):
#   MODE=pre  BOOK=01_main_analysis   report links vs the built tables (workdir/02_biologic_website/precheck[_<BOOK>].json)
#   MODE=live BOOK=<book>             HTTP status of every report link + tabs + /GSE140291/report (live_check_<BOOK>.json)
#   MODE=deploy BOOK=<book>           web_deploy.py --src html_local/<BOOK> (web folder publish + verify)
set -uo pipefail
PROJECT=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
REPO=$PROJECT/scripts/bulkRNAseq-enteric-neuron; SK=$REPO/claude_skills/bulkRNAseq-main-build-biologic-website/scripts
SET=$REPO/design/GSE140291.analysis.settings.json; WW=$PROJECT/workdir/02_biologic_website
MODE=${MODE:-pre}; BOOK=${BOOK:-01_main_analysis}
module purge; ml Singularity/3.6.4
SX="singularity exec --cleanenv -B /nemo -B /camp -B /flask $IMAGE"
case $MODE in
  pre)  $SX /usr/bin/python3.10 $SK/check_links.py pre --settings $SET --html $PROJECT/html_local/$BOOK --tables $WW; rc=$?
        cp $WW/precheck.json $WW/precheck_$BOOK.json ;;
  live) mkdir -p $WW/live_$BOOK; $SX /usr/bin/python3.10 $SK/check_links.py live --settings $SET --html $PROJECT/html_local/$BOOK --out $WW/live_$BOOK; rc=$?
        cp $WW/live_$BOOK/live_check.json $WW/live_check_$BOOK.json ;;
  deploy) $SX /usr/bin/python3.10 $SK/web_deploy.py --settings $SET --src $PROJECT/html_local/$BOOK; rc=$?
        cp $WW/web_deploy.json $WW/web_deploy_$BOOK.json ;;
  *) echo "unknown MODE $MODE"; rc=2 ;;
esac
echo "MODE $MODE BOOK $BOOK EXIT: $rc"; exit $rc
