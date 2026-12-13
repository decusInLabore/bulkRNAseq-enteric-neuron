#!/bin/bash
#SBATCH --job-name=GSE140291_dbprobe
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/%x.%j.out
# Generic R step in the 01_main_analysis renv. bioLOGIC DB connection details come from bl_connection()
# (untracked local config envs/local_connections/biologic_db.local.json; the script stops and says what to ask
# for when it is missing). SCRIPT selects the R script (default: the read-only DB probe).
set -euo pipefail
PROJECT=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
LIB=$PROJECT/scripts/bulkRNAseq-enteric-neuron/analysis/01_main_analysis/renv/library/R-4.5/x86_64-pc-linux-gnu
SCRIPT=${SCRIPT:-$PROJECT/scripts/bulkRNAseq-enteric-neuron/scripts_slurm/probe_category_db_GSE140291.R}
module purge; ml Singularity/3.6.4
echo "node $(hostname) $(date -Iseconds) script $SCRIPT"
singularity exec --cleanenv --no-home -B /nemo -B /camp -B /flask \
    --env RN_PROJECT="$PROJECT",R_LIBS_USER="$LIB",OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1} \
    "$IMAGE" Rscript -e ".libPaths(c(Sys.getenv('R_LIBS_USER'), .Library)); source('$SCRIPT')"
