#!/bin/bash
#SBATCH --job-name=GSE140291_dbprobe
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/%x.%j.out
# Generic R step in the 01_main_analysis renv with the bioLOGIC DB password passed as a mode-600 file
# (RN_DB_PWD_FILE; never echoed). SCRIPT selects the R script (default: the read-only DB probe).
set -euo pipefail
PROJECT=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
LIB=$PROJECT/scripts/bulkRNAseq-enteric-neuron/analysis/01_main_analysis/renv/library/R-4.5/x86_64-pc-linux-gnu
PWDF=${PWDF:-$PROJECT/workdir/01_main_analysis/.secrets/biologic_db.pwd}   # module default: /camp/stp/babs/working/boeings/Projects/reference_data/pwd_folder/babs.txt
SCRIPT=${SCRIPT:-$PROJECT/scripts/bulkRNAseq-enteric-neuron/scripts_slurm/probe_category_db_GSE140291.R}
[ -r "$PWDF" ] || { echo "password file missing"; exit 1; }
module purge; ml Singularity/3.6.4
echo "node $(hostname) $(date -Iseconds) script $SCRIPT"
singularity exec --cleanenv --no-home -B /nemo -B /camp -B /flask \
    --env RN_PROJECT="$PROJECT",R_LIBS_USER="$LIB",RN_DB_PWD_FILE="$PWDF",OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1} \
    "$IMAGE" Rscript -e ".libPaths(c(Sys.getenv('R_LIBS_USER'), .Library)); source('$SCRIPT')"
