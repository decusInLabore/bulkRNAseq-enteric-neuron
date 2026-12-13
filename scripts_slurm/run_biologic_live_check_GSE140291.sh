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
#   MODE=publish_pres [DRY=1]         publish_presentation.py (slides/ + report_presentations/ next to html/)
#   MODE=deliver_dry | deliver        copy_results_to_output.py (html_local -> BABS outputs analysis_report)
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
  live) mkdir -p $WW/live_$BOOK; $SX /usr/bin/python3.10 $SK/check_links.py live --settings $SET --html $PROJECT/html_local/$BOOK --out $WW/live_$BOOK --workers ${WORKERS:-16}; rc=$?
        cp $WW/live_$BOOK/live_check.json $WW/live_check_$BOOK.json ;;
  deploy) $SX /usr/bin/python3.10 $SK/web_deploy.py --settings $SET --src $PROJECT/html_local/$BOOK; rc=$?
        cp $WW/web_deploy.json $WW/web_deploy_$BOOK.json ;;
  publish_pres) PP=$REPO/claude_skills/bulkRNAseq-publish-powerpoint-presentation-on-biologic/scripts/publish_presentation.py
        $SX /usr/bin/python3.10 $PP --settings $SET --pptx $PROJECT/presentations/GSE140291.result.summary.pptx ${DRY:+--dry-run}; rc=$? ;;
  deliver_dry|deliver) CP=$REPO/claude_skills/bulkRNAseq-finish-copy-results-to-output-folder/scripts/copy_results_to_output.py
        $SX /usr/bin/python3.10 $CP --project $PROJECT --metadata $REPO/design/GSE140291.metadata.json $([ "$MODE" = deliver_dry ] && echo --dry-run); rc=$? ;;
  github) $SX /usr/bin/python3.10 - "$SET" "$WW/github_tab_check.json" <<'PY'
import json, re, sys, urllib.request, urllib.error
s = json.load(open(sys.argv[1])); w = s["biologic"]["website"]; repo = s["reproducibility"]["git_repo_url"]
page = w["web_url"] + "GitHub_Repo.html"
r = urllib.request.urlopen(page, timeout=60); body = r.read().decode(); code = r.status
m = re.search(r'http-equiv="refresh" content="0; url=([^"]+)"', body)
tgt = m.group(1) if m else None
try:
    ts = urllib.request.urlopen(tgt, timeout=60).status if tgt else None
except urllib.error.HTTPError as e:
    ts = e.code          # a private repository answers 404 to anonymous readers - recorded, not a failure (house rule)
res = {"page": page, "page_status": code, "meta_refresh_target": tgt, "target_is_repo": tgt == repo,
       "target_status_anonymous": ts, "ok": code == 200 and tgt == repo}
json.dump(res, open(sys.argv[2], "w"), indent=1); print(json.dumps(res, indent=1)); sys.exit(0 if res["ok"] else 1)
PY
        rc=$? ;;
  *) echo "unknown MODE $MODE"; rc=2 ;;
esac
echo "MODE $MODE BOOK $BOOK EXIT: $rc"; exit $rc
