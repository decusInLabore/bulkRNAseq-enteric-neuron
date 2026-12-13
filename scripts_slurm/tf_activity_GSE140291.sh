#!/bin/bash
#SBATCH --job-name=GSE140291_tf_activity
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --account=u_babs
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/%x.%j.out
# GSE140291 project runner (generated from claude_skills/bulkRNAseq-programs-CollecTRI-DoRothEA/scripts/run_tf_activity.sh; skill bulkRNAseq-programs-CollecTRI-DoRothEA). TF activity: CollecTRI (primary) + DoRothEA
# (robustness), decoupleR ulm, contrast level (Wald stat of every Wald comparison, no LRTs) and sample level
# (gene-centred VST), BH within column, UniProt accessions translated with the Ensembl map of the counts' release,
# TF own-mRNA check, target tables. Reads the cached resources only (decoupler fetch job + fetch_uniprot_map job
# first); writes workdir/<book>/tf_activity/.
# TFS_OF_INTEREST (colon-separated symbols) get target tables in every comparison; N_TOP_TARGETS per comparison.
set -euo pipefail
PROJECT=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
BOOK=04_pathway_tf_activity
MOD=$PROJECT/scripts/bulkRNAseq-enteric-neuron/analysis/$BOOK
LIB=$MOD/renv/library/R-4.5/x86_64-pc-linux-gnu
OPC=$PROJECT/workdir/$BOOK/omnipath_cache      # decoupleR may load OmnipathR: keep anything it writes out of ~
mkdir -p "$PROJECT/workdir/$BOOK/tf_activity" "$PROJECT/workdir/tmp" "$OPC/xdg_cache" "$OPC/xdg_config" "$OPC/xdg_data"
module purge; ml Singularity/3.6.4
singularity exec --cleanenv -B /nemo -B /camp -B /flask \
  --env R_LIBS_USER="$LIB",TMPDIR="$PROJECT/workdir/tmp",XDG_CACHE_HOME="$OPC/xdg_cache",XDG_CONFIG_HOME="$OPC/xdg_config",XDG_DATA_HOME="$OPC/xdg_data",R_USER_CACHE_DIR="$OPC/xdg_cache",R_USER_CONFIG_DIR="$OPC/xdg_config",R_USER_DATA_DIR="$OPC/xdg_data",TFA_PROJECT="$PROJECT",TFA_PROJECT_ID=GSE140291,TFA_REPO=bulkRNAseq-enteric-neuron,TFA_BOOK="$BOOK",TFA_DE_BOOK=01_main_analysis,TFA_ORGANISM=mouse,TFA_DOROTHEA_LEVELS=ABC,TFA_MINSIZE="${MINSIZE:-5}",TFA_PADJ="${PADJ:-0.05}",TFA_ENSEMBL_RELEASE=105,TFA_N_TOP_TARGETS="${N_TOP_TARGETS:-6}",TFA_TFS_OF_INTEREST="${TFS_OF_INTEREST:-Ahr}",TFA_N_SAMPLE_HEATMAP="${N_SAMPLE_HEATMAP:-50}",TFA_SLURM_JOB="${SLURM_JOB_ID:-}" \
  --pwd "$MOD" "$IMAGE" Rscript "$MOD/R/tf_activity.R"
echo "TF ACTIVITY JOB EXIT: $?"
