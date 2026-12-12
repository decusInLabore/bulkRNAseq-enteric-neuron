#!/usr/bin/env bash
# Independent end-to-end check after the download array: recompute the MD5 of every file on a compute
# node, compare with the manifest (= ENA), create the sample-named symlinks and write the report.
#
# Environment (sbatch --export=ALL,...): MANIFEST OUTDIR LINKDIR REPORT SKILL_DIR, optional VERIFY_ARGS
# Submit after the array:  sbatch --dependency=afterany:<array job id> --output=$LOGDIR/%x_%j.out ... geo_verify.sbatch
#
#SBATCH --job-name=geo_verify
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
set -euo pipefail
: "${MANIFEST:?}" "${OUTDIR:?}" "${LINKDIR:?}" "${REPORT:?}" "${SKILL_DIR:?}"
SKILL_DIR=$(readlink -f "$SKILL_DIR")
command -v python3 >/dev/null 2>&1 || module load Python 2>/dev/null || true
echo "verify on $(hostname) - $(date)"
# shellcheck disable=SC2086
python3 "$SKILL_DIR/scripts/link_and_verify.py" --manifest "$MANIFEST" --raw-dir "$OUTDIR" \
    --link-dir "$LINKDIR" --report "$REPORT" --rehash --threads "${SLURM_CPUS_PER_TASK:-8}" ${VERIFY_ARGS:-}
echo "done $(date)"
