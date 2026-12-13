#!/bin/bash
# cleanup_omnipath_cache.sh - remove the raw OmniPath / OmnipathR download cache of a pathway / TF activity book
# once the module is COMPLETE (skill bulkRNAseq-programs-decoupler, last workflow step). Run as a Slurm job
# (runner run_cleanup_omnipath_cache.sh); never on a login node or in the sandbox.
#
# Keeps:   workdir/<book>/resources/   (resource TSVs + resource_provenance.json + coverage tables used by the book)
# Deletes: inside workdir/<book>/omnipath_cache/ ONLY -
#            * the OmnipathR download cache (every file under omnipath_cache/cache/, incl. cache.json), and
#            * any other file in omnipath_cache/ at or above THRESHOLD_MB (raw dumps); smaller files (logs) are kept.
#          Any candidate whose real path is not inside omnipath_cache/ is refused; symlinks are never followed.
#
# Gates (all must hold, otherwise exit 3 and nothing is deleted):
#   1. the rendered book exists: html_local/<book>/<MAIN_HTML> (default Pathway_TF_Activity.html)
#   2. the post-render check passed: workdir/<book>/check_report.json exists and has no entry of level FAIL / ERROR
#   3. the analyst / lead confirms the book is published: PUBLISHED=yes
#
# Environment: PROJECT (required), BOOK (required), MAIN_HTML, THRESHOLD_MB (default 50),
#              DRY_RUN (default 1: list only; DRY_RUN=0 deletes), PUBLISHED (yes|no, default no)
# Log: workdir/<book>/omnipath_cache_cleanup.log (appended; date, action, bytes, path).
set -euo pipefail
PROJECT=${PROJECT:?set PROJECT}; BOOK=${BOOK:?set BOOK}
MAIN_HTML=${MAIN_HTML:-Pathway_TF_Activity.html}
THRESHOLD_MB=${THRESHOLD_MB:-50}; DRY_RUN=${DRY_RUN:-1}; PUBLISHED=${PUBLISHED:-no}
WORK="$PROJECT/workdir/$BOOK"
ROOT="$WORK/omnipath_cache"
LOG="$WORK/omnipath_cache_cleanup.log"
STAMP=$(date '+%Y-%m-%dT%H:%M:%S%z')

[[ "$THRESHOLD_MB" =~ ^[1-9][0-9]*$ ]] || { echo "THRESHOLD_MB must be a positive integer (MB)"; exit 2; }
[ -d "$ROOT" ] || { echo "no cache folder $ROOT - nothing to do"; exit 0; }
ROOT_REAL=$(realpath -e "$ROOT")
case "$ROOT_REAL" in */workdir/"$BOOK"/omnipath_cache) ;; *) echo "REFUSED: cache root resolves to $ROOT_REAL"; exit 2;; esac

## ---- gates ----
fail=0
if [ -f "$PROJECT/html_local/$BOOK/$MAIN_HTML" ]; then echo "gate 1 OK  : rendered book $MAIN_HTML"
else echo "gate 1 FAIL: html_local/$BOOK/$MAIN_HTML missing (book not rendered)"; fail=1; fi
CR="$WORK/check_report.json"
if [ -f "$CR" ] && ! grep -qE '"level": *"(FAIL|ERROR)"' "$CR"; then echo "gate 2 OK  : check_report.json without FAIL/ERROR"
else echo "gate 2 FAIL: $CR missing or contains FAIL/ERROR (check_report not PASSED)"; fail=1; fi
if [ "$PUBLISHED" = "yes" ]; then echo "gate 3 OK  : PUBLISHED=yes"
else echo "gate 3 FAIL: set PUBLISHED=yes once the book is published"; fail=1; fi

## ---- candidates (listed in every case) ----
THR=$((THRESHOLD_MB * 1024 * 1024))
mapfile -d '' CAND < <(
  { [ -d "$ROOT/cache" ] && find -P "$ROOT/cache" -type f -print0
    find -P "$ROOT" -type f -size +"$((THR - 1))"c -not -path "$ROOT/cache/*" -print0; } | sort -zu)
total=0; ok=()
echo "== candidates (threshold ${THRESHOLD_MB} MB outside cache/) =="
for f in "${CAND[@]}"; do
  r=$(realpath -e "$f")
  if [ -L "$f" ] || [[ "$r" != "$ROOT_REAL"/* ]]; then echo "REFUSED (outside $ROOT_REAL or symlink): $f"; continue; fi
  b=$(stat -c %s "$f"); total=$((total + b)); ok+=("$f")
  printf '%12d  %s\n' "$b" "${f#$WORK/}"
done
printf 'files: %d   bytes: %d (%s MB)\n' "${#ok[@]}" "$total" "$(awk -v b="$total" 'BEGIN{printf "%.1f", b/1048576}')"

if [ "$fail" -ne 0 ]; then
  printf '%s\tBLOCKED\t%d\t%s\n' "$STAMP" "$total" "gates not met; nothing deleted" >> "$LOG"
  echo "module not complete - nothing deleted"; exit 3
fi
if [ "$DRY_RUN" != "0" ]; then
  printf '%s\tDRY_RUN\t%d\t%d files listed\n' "$STAMP" "$total" "${#ok[@]}" >> "$LOG"
  echo "DRY_RUN=1 - nothing deleted (re-run with DRY_RUN=0)"; exit 0
fi
for f in "${ok[@]}"; do
  b=$(stat -c %s "$f"); rm -f -- "$f"
  printf '%s\tREMOVED\t%d\t%s\n' "$STAMP" "$b" "${f#$PROJECT/}" >> "$LOG"
done
find "$ROOT/cache" -mindepth 1 -type d -empty -delete 2>/dev/null || true
printf '%s\tSUMMARY\t%d\t%d files removed; kept %s\n' "$STAMP" "$total" "${#ok[@]}" "workdir/$BOOK/resources/" >> "$LOG"
echo "removed ${#ok[@]} files, $total bytes; log $LOG"
du -sh "$WORK/resources" "$ROOT" 2>/dev/null || true
