#!/usr/bin/env bash
# One Slurm array task per run of a geo_resolve.py manifest: download from ENA over HTTPS,
# resume, retry, verify MD5 per file. Re-running is safe: verified files are skipped.
#
# Driven by environment variables (pass with sbatch --export=ALL,...):
#   MANIFEST    manifest TSV from geo_resolve.py                      (required)
#   OUTDIR      raw FASTQ directory                                   (required)
#   SKILL_DIR   the bulkRNAseq-prep-GEO-download module directory     (required; holds scripts/)
#   EXTRA_ARGS  extra fetch_fastq.py arguments, e.g. "--sra-fallback" (optional)
#
# Submit (from a login node or over SSH - the login node only runs sbatch):
#   N=$(python3 $SKILL_DIR/scripts/fetch_fastq.py --manifest $MANIFEST --outdir $OUTDIR --list-tasks | wc -l)
#   sbatch --array=1-${N}%8 --output=$LOGDIR/%x_%A_%a.out \
#          --export=ALL,MANIFEST=$MANIFEST,OUTDIR=$OUTDIR,SKILL_DIR=$SKILL_DIR geo_download_array.sbatch
# Resubmit failed tasks only:  sbatch --array=3,7,12 ... (same arguments)
#
#SBATCH --array=1-32%8
#SBATCH --job-name=GSE140291_dl
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=08:00:00
#SBATCH --nodes=1
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/geo_download/%x_%A_%a.out
#SBATCH --ntasks=1
set -euo pipefail
# GSE140291 project defaults (override with --export); generated from the module template
: "${MANIFEST:=/nemo/stp/babs/working/boeings/projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/data/fastq/GSE140291.fastq_manifest.tsv}"
: "${OUTDIR:=/nemo/stp/babs/working/boeings/projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/data/fastq/raw}"
: "${SKILL_DIR:=/nemo/stp/babs/working/boeings/projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/scripts/bulkRNAseq-enteric-neuron/claude_skills/bulkRNAseq-prep-GEO-download}"
: "${MANIFEST:?}" "${OUTDIR:?}" "${SKILL_DIR:?}" "${SLURM_ARRAY_TASK_ID:?array job only}"
# canonical paths (NEMO: /nemo/.../projects is a symlink into .../Projects)
MANIFEST=$(readlink -f "$MANIFEST"); OUTDIR=$(readlink -f "$OUTDIR"); SKILL_DIR=$(readlink -f "$SKILL_DIR")
command -v python3 >/dev/null 2>&1 || module load Python 2>/dev/null || true
# SRA toolkit only matters for the fallback; harmless when the module is absent
if [[ "${EXTRA_ARGS:-}" == *sra-fallback* ]] && ! command -v fasterq-dump >/dev/null 2>&1; then
  module load SRA-Toolkit 2>/dev/null || echo "note: SRA-Toolkit module not found; set SRA_SIF for the container route"
fi
echo "task ${SLURM_ARRAY_TASK_ID} of job ${SLURM_ARRAY_JOB_ID} on $(hostname) - $(date)"
# shellcheck disable=SC2086
python3 "$SKILL_DIR/scripts/fetch_fastq.py" --manifest "$MANIFEST" --outdir "$OUTDIR" \
    --task "$SLURM_ARRAY_TASK_ID" ${EXTRA_ARGS:-}
echo "done $(date)"
