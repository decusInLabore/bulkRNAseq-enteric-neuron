#!/usr/bin/env bash
#SBATCH --job-name=GSE140291_nfcore
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/nfcore_rnaseq/%x.%j.out
#SBATCH --error=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/nfcore_rnaseq/%x.%j.err
#
# run_nfcore_rnaseq.sh - launch nf-core/rnaseq as a Slurm head job (skill bulkRNAseq-main-run-nf-core-rnaseq).
#
# This script IS the head job: it is submitted with sbatch and then submits one Slurm job per pipeline
# task itself (profile `crick`). It must never be started on a login node.
#
#   sbatch run_nfcore_rnaseq.sh                 # first run
#   sbatch run_nfcore_rnaseq.sh --resume-off    # start from scratch instead of resuming
#
# nf-core brings its own containers (singularity); no project apptainer image is involved.

set -euo pipefail

# ---------------------------------------------------------------- settings (edit these) ---
PROJECT_ID="GSE140291"
PIPELINE="nf-core/rnaseq"
PIPELINE_VERSION="3.28.0"   # latest release (2026-11-12), chosen 2026-12-12; needs Nextflow >=25.10.4
RUN_DIR="/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/nfcore_rnaseq"
PARAMS_FILE="/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/scripts/bulkRNAseq-enteric-neuron/design/${PROJECT_ID}.nfcore_params.yaml"
WORK_DIR="${RUN_DIR}/work"                    # Nextflow work dir - large, deleted only on request
SINGULARITY_CACHE="${RUN_DIR}/singularity_cache"   # NOT $HOME: /nemo/homefs has <1 GB free
NEXTFLOW_MODULE="Nextflow/26.04.6"          # verified on NEMO 2026-11-30 (build 12646)
SINGULARITY_MODULE="Singularity/3.6.4"      # verified on NEMO 2026-11-30
REPORT_STAMP="$(date +%Y-%m-%d_%H-%M-%S)"
# -------------------------------------------------------------------------------------------

RESUME="-resume"
[[ "${1:-}" == "--resume-off" ]] && RESUME=""

mkdir -p "${RUN_DIR}"
# The launch and work directories must be the CANONICAL path. A path that reaches the project through a
# symlink (on NEMO /nemo/stp/babs/working/<user>/projects -> /camp/.../Projects) resolves on the login node
# but not inside the task containers on the compute nodes: every task then dies with
#   /bin/bash: line 1: cd: <workdir>: No such file or directory
#   bash: .command.run: No such file or directory
RUN_DIR_REAL="$(readlink -f "${RUN_DIR}")"
if [[ "${RUN_DIR_REAL}" != "${RUN_DIR}" ]]; then
    echo "NOTE: launch dir contains a symlink; using the canonical path instead"
    echo "      given    : ${RUN_DIR}"
    echo "      canonical: ${RUN_DIR_REAL}"
    RUN_DIR="${RUN_DIR_REAL}"
    WORK_DIR="${RUN_DIR}/work"
    SINGULARITY_CACHE="${RUN_DIR}/singularity_cache"
fi
mkdir -p "${WORK_DIR}" "${SINGULARITY_CACHE}"
cd "${RUN_DIR}"

module purge
ml "${NEXTFLOW_MODULE}"
ml "${SINGULARITY_MODULE}"
command -v nextflow   >/dev/null || { echo "nextflow not on PATH after loading ${NEXTFLOW_MODULE}"; exit 1; }
command -v singularity >/dev/null || { echo "singularity not on PATH after loading ${SINGULARITY_MODULE}"; exit 1; }

export NXF_SINGULARITY_CACHEDIR="${SINGULARITY_CACHE}"
export NXF_HOME="${RUN_DIR}/.nextflow_home"   # pipeline assets off the small home filesystem
export NXF_WORK="${WORK_DIR}"
export NXF_OPTS="-Xms1g -Xmx8g"               # head-job JVM; the fit of --mem above
export NXF_ANSI_LOG=false                     # readable Slurm logs

echo "host           : $(hostname)"
echo "nextflow       : $(nextflow -version 2>&1 | head -2 | tr '\n' ' ')"
echo "pipeline       : ${PIPELINE} -r ${PIPELINE_VERSION}"
echo "params file    : ${PARAMS_FILE}"
echo "launch dir     : ${RUN_DIR}"
echo "work dir       : ${WORK_DIR}"
echo "resume         : ${RESUME:-no}"

# Fail early and loudly rather than three hours in.
test -s "${PARAMS_FILE}"   || { echo "params file missing: ${PARAMS_FILE}"; exit 1; }
python3 - "${PARAMS_FILE}" <<'PY'
import re, sys, pathlib
txt = pathlib.Path(sys.argv[1]).read_text()
paths = dict(re.findall(r'^\s*(input|fasta|gtf|rsem_index|star_index|transcript_fasta)\s*:\s*"?([^"\n#]+)"?', txt, re.M))
bad = [f"{k}: {v}" for k, v in paths.items() if not pathlib.Path(v.strip()).exists()]
print("checked reference/input paths:", ", ".join(f"{k} OK" for k in paths if f"{k}: {paths[k]}" not in bad) or "none")
if bad:
    sys.exit("NOT FOUND:\n  " + "\n  ".join(bad))
PY

nextflow run "${PIPELINE}" \
    -r "${PIPELINE_VERSION}" \
    -profile crick \
    -params-file "${PARAMS_FILE}" \
    -work-dir "${WORK_DIR}" \
    -with-trace "pipeline_trace_${REPORT_STAMP}.txt" \
    -with-report "pipeline_report_${REPORT_STAMP}.html" \
    -with-timeline "pipeline_timeline_${REPORT_STAMP}.html" \
    ${RESUME}

echo "finished with exit code $? at $(date)"
echo "results : ${RUN_DIR}/$(grep -E '^\s*outdir' "${PARAMS_FILE}" | head -1 | cut -d: -f2- | tr -d ' "')"
echo "BAM files are under <outdir>/star_rsem/ (save_align_intermeds=true)"
echo "work dir ${WORK_DIR} still holds the intermediates - keep it until the results are checked,"
echo "then ask the analyst before deleting it (deleting it disables -resume)."
