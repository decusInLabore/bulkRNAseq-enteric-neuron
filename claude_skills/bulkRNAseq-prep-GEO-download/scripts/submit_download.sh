#!/usr/bin/env bash
# Submit the download array (+ dependent verification job) over SSH and optionally poll.
#
# Runs from a sandbox/workstation that shares the filesystem with the cluster. On the login node it runs
# ONLY sbatch / squeue / sacct (house rule: no downloads, no hashing on login nodes).
#
# Usage:
#   USERNAME=<cluster user> scripts/submit_download.sh <download.sbatch> <verify.sbatch> \
#       MANIFEST OUTDIR LINKDIR REPORT LOGDIR [ARRAY_SPEC]
#   ARRAY_SPEC default 1-<n runs>%${THROTTLE:-8}; for a resubmission pass e.g. "3,7,12".
# Environment: USERNAME (ask the user - do not guess), LOGIN (default login007.nemo.thecrick.org),
#   KEY (default ~/.ssh/id_rsa), THROTTLE (8), POLL seconds (600; 0 = submit only), EXTRA_ARGS, NO_VERIFY=1.
set -euo pipefail
DL=${1:?download sbatch}; VER=${2:?verify sbatch}; MANIFEST=${3:?}; OUTDIR=${4:?}; LINKDIR=${5:?}
REPORT=${6:?}; LOGDIR=${7:?}; ARRAY=${8:-}
LOGIN=${LOGIN:-login007.nemo.thecrick.org}
USERNAME=${USERNAME:?set USERNAME to the cluster user name the user gave you}
KEY=${KEY:-$HOME/.ssh/id_rsa}
POLL=${POLL:-600}
SKILL_DIR=$(cd "$(dirname "$0")/.." && pwd -P)
[ -r "$KEY" ] || { echo "no readable SSH key at $KEY"; exit 2; }
for f in "$DL" "$VER" "$MANIFEST"; do [ -r "$f" ] || { echo "missing $f"; exit 2; }; done
mkdir -p "$OUTDIR" "$LINKDIR" "$LOGDIR"
DL=$(readlink -f "$DL"); VER=$(readlink -f "$VER"); MANIFEST=$(readlink -f "$MANIFEST")
OUTDIR=$(readlink -f "$OUTDIR"); LINKDIR=$(readlink -f "$LINKDIR"); LOGDIR=$(readlink -f "$LOGDIR")
REPORT=$(readlink -f "$(dirname "$REPORT")")/$(basename "$REPORT")

N=$(python3 "$SKILL_DIR/scripts/fetch_fastq.py" --manifest "$MANIFEST" --outdir "$OUTDIR" --list-tasks | wc -l)
[ -n "$ARRAY" ] || ARRAY="1-${N}%${THROTTLE:-8}"
# disk check (manifest bytes x1.2 against free space at OUTDIR)
python3 - "$MANIFEST" "$OUTDIR" <<'PY'
import csv, shutil, sys
need = sum(int(r["bytes"]) for r in csv.DictReader(open(sys.argv[1]), delimiter="\t") if r["bytes"])
free = shutil.disk_usage(sys.argv[2]).free
print("disk: need %.1f GB (x1.2 %.1f GB), free %.1f GB" % (need/1e9, 1.2*need/1e9, free/1e9))
sys.exit(0 if free > 1.2 * need else 3)
PY

SSH="ssh -i $KEY -o BatchMode=yes -o ConnectTimeout=20 $USERNAME@$LOGIN"
EXP="ALL,MANIFEST=$MANIFEST,OUTDIR=$OUTDIR,SKILL_DIR=$SKILL_DIR,EXTRA_ARGS=${EXTRA_ARGS:-}"
jid=$($SSH "sbatch --parsable --array='$ARRAY' --output='$LOGDIR/%x_%A_%a.out' --export='$EXP' '$DL'")
jid=${jid%%;*}
echo "download array job: $jid  (tasks $ARRAY of $N)"
if [ "${NO_VERIFY:-0}" != 1 ]; then
  VEXP="ALL,MANIFEST=$MANIFEST,OUTDIR=$OUTDIR,LINKDIR=$LINKDIR,REPORT=$REPORT,SKILL_DIR=$SKILL_DIR"
  vid=$($SSH "sbatch --parsable --dependency=afterany:$jid --output='$LOGDIR/%x_%j.out' --export='$VEXP' '$VER'")
  vid=${vid%%;*}
  echo "verify job: $vid (afterany:$jid)"
fi
echo "$jid ${vid:-}" > "$LOGDIR/last_submission.txt"
[ "$POLL" = 0 ] && exit 0
while :; do
  n=$($SSH "squeue -h -j $jid${vid:+,$vid} | wc -l" || echo "?")
  echo "$(date +%H:%M:%S) jobs in queue: $n"
  [ "$n" = 0 ] && break
  sleep "$POLL"
done
$SSH "sacct -j $jid${vid:+,$vid} -X --format=JobID%20,JobName%12,State,ExitCode,Elapsed -P" || true
