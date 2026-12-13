#!/bin/bash
#SBATCH --job-name=GSE140291_programs_fetch
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --account=u_babs
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/%x.%j.out
# GSE140291 project runner (generated from claude_skills/bulkRNAseq-programs-decoupler/scripts/run_fetch_resources.sh).
# Fetch once and cache the decoupleR resources (PROGENy, CollecTRI, DoRothEA) with provenance and the target
# coverage report (skill bulkRNAseq-programs-decoupler). MODE=fetch (default; fetches only what is not cached),
# MODE=cache (read only - what every analysis run does), MODE=refresh (archive the cache and fetch again).
# Needs internet on the compute node (OmniPath, orthology tables). No sandbox / login-node fallback: if the
# compute nodes cannot reach OmniPath the job fails - stop and ask the analyst (skill Gotchas).
set -euo pipefail
PROJECT=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
BOOK=04_pathway_tf_activity
MOD=$PROJECT/scripts/bulkRNAseq-enteric-neuron/analysis/$BOOK
LIB=$MOD/renv/library/R-4.5/x86_64-pc-linux-gnu
OPC=$PROJECT/workdir/$BOOK/omnipath_cache      # ALL OmniPath / OmnipathR downloads, config and logs (never ~)
mkdir -p "$PROJECT/workdir/$BOOK/resources" "$PROJECT/workdir/tmp" "$OPC/cache" "$OPC/xdg_cache" "$OPC/xdg_config" "$OPC/xdg_data" "$OPC/log"
module purge; ml Singularity/3.6.4
singularity exec --cleanenv -B /nemo -B /camp -B /flask \
  --env R_LIBS_USER="$LIB",TMPDIR="$PROJECT/workdir/tmp",XDG_CACHE_HOME="$OPC/xdg_cache",XDG_CONFIG_HOME="$OPC/xdg_config",XDG_DATA_HOME="$OPC/xdg_data",R_USER_CACHE_DIR="$OPC/xdg_cache",R_USER_CONFIG_DIR="$OPC/xdg_config",R_USER_DATA_DIR="$OPC/xdg_data",DCP_PROJECT="$PROJECT",DCP_PROJECT_ID=GSE140291,DCP_REPO=bulkRNAseq-enteric-neuron,DCP_BOOK="$BOOK",DCP_DE_BOOK=01_main_analysis,DCP_MODE="${MODE:-fetch}",DCP_SLURM_JOB="${SLURM_JOB_ID:-}",DCP_ORGANISM=mouse,DCP_PROGENY_TOP=500,DCP_DOROTHEA_LEVELS=ABC,DCP_MINSIZE=5,DCP_HELPERS="$MOD/R/decoupler_helpers.R" \
  --pwd "$OPC" "$IMAGE" Rscript "$MOD/R/fetch_resources.R"
