#!/usr/bin/env bash
# preflight_nfcore.sh - check everything an nf-core run needs BEFORE submitting it
# (skill bulkRNAseq-main-run-nf-core-rnaseq). Metadata reads only: safe on a login node.
#
#   bash preflight_nfcore.sh <params.yaml> <job_script.sh>
#
# Exit code 0 = ready to submit; 1 = at least one blocking problem (printed as FAIL).

set -uo pipefail
PARAMS="${1:?usage: preflight_nfcore.sh <params.yaml> <job_script.sh>}"
JOB="${2:?usage: preflight_nfcore.sh <params.yaml> <job_script.sh>}"
fails=0
ok()   { echo "OK    $*"; }
warn() { echo "WARN  $*"; }
fail() { echo "FAIL  $*"; fails=$((fails+1)); }

echo "== modules =="
NXF_MOD=$(grep -oP 'NEXTFLOW_MODULE="\K[^"]+' "$JOB" | head -1)
SIN_MOD=$(grep -oP 'SINGULARITY_MODULE="\K[^"]+' "$JOB" | head -1)
module purge 2>/dev/null
for m in "$NXF_MOD" "$SIN_MOD"; do
    ml "$m" 2>/dev/null && ok "module $m" || fail "module $m does not load"
done
command -v nextflow   >/dev/null && ok "nextflow   $(nextflow -version 2>&1 | grep -oP 'version \K\S+' | head -1)" || fail "nextflow not on PATH"
command -v singularity >/dev/null && ok "singularity $(singularity --version | awk '{print $NF}')" || fail "singularity not on PATH"

echo "== files referenced by the params file =="
while IFS=: read -r key val; do
    val="$(echo "$val" | sed 's/#.*//; s/^[[:space:]]*//; s/[[:space:]]*$//; s/^"//; s/"$//')"
    [ -z "$val" ] && continue
    [ -r "$val" ] && ok "$key -> $(basename "$val")" || fail "$key -> $val NOT READABLE"
done < <(grep -E '^\s*(input|fasta|gtf|rsem_index|star_index|transcript_fasta)\s*:' "$PARAMS")

echo "== FASTQ listed in the samplesheet =="
SHEET=$(grep -oP '^\s*input:\s*"?\K[^"#]+' "$PARAMS" | head -1 | xargs)
if [ -r "$SHEET" ]; then
    n=0; bad=0
    while IFS=, read -r _s f1 f2 _rest; do
        for f in "$f1" "$f2"; do
            [ -z "$f" ] && continue
            n=$((n+1)); [ -r "$f" ] || { bad=$((bad+1)); echo "      unreadable: $f"; }
        done
    done < <(tail -n +2 "$SHEET")
    [ "$bad" -eq 0 ] && ok "$n FASTQ files readable" || fail "$bad of $n FASTQ files unreadable"
    ok "samples in sheet: $(tail -n +2 "$SHEET" | cut -d, -f1 | sort -u | wc -l)"
else
    fail "samplesheet $SHEET not readable"
fi

echo "== write targets and disk =="
RUN_DIR=$(grep -oP '^RUN_DIR="\K[^"]+' "$JOB" | head -1)
RUN_DIR_REAL=$(readlink -f "$RUN_DIR")
if [ "$RUN_DIR_REAL" = "$RUN_DIR" ]; then
    ok "launch dir is a canonical path (no symlink)"
else
    warn "launch dir goes through a symlink: $RUN_DIR -> $RUN_DIR_REAL (the job script switches to the canonical path; tasks fail otherwise)"
fi
parent="$RUN_DIR"                                   # first ancestor that already exists
while [ ! -e "$parent" ] && [ "$parent" != "/" ]; do parent=$(dirname "$parent"); done
if [ -w "$RUN_DIR" ] 2>/dev/null; then
    ok "launch dir exists and is writable: $RUN_DIR"
elif [ -w "$parent" ]; then
    ok "launch dir will be created under $parent (writable)"
else
    fail "cannot write to $parent - the launch dir cannot be created"
fi
avail=$(df -BG --output=avail "$parent" 2>/dev/null | tail -1 | tr -dc '0-9')
[ -n "$avail" ] && { [ "$avail" -ge 500 ] && ok "free space on the work filesystem: ${avail} GB" || warn "only ${avail} GB free where the work dir goes"; }
home_avail=$(df -BG --output=avail "$HOME" 2>/dev/null | tail -1 | tr -dc '0-9')
[ -n "$home_avail" ] && [ "$home_avail" -lt 10 ] && warn "home has ${home_avail} GB free - keep the singularity cache and NXF_HOME off it (the job script does)"

echo "== scheduler =="
sbatch --test-only "$JOB" 2>&1 | head -2 | sed 's/^/      /'

echo
[ "$fails" -eq 0 ] && echo "PREFLIGHT PASSED - ready to submit" || echo "PREFLIGHT FAILED - $fails blocking problem(s)"
exit $([ "$fails" -eq 0 ] && echo 0 || echo 1)
