#!/bin/bash
#SBATCH --job-name=GSE140291_progeny
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --account=u_babs
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/%x.%j.out
# GSE140291 project runner (generated from claude_skills/bulkRNAseq-programs-PROGENy-signaling/scripts/run_progeny_activity.sh).
# PROGENy pathway activity (skill bulkRNAseq-programs-PROGENy-signaling): 14 pathways, mlm (primary) + ulm (check),
# contrast level (DESeq2 Wald stat of every Wald comparison) and sample level (gene-centred VST), BH within column.
# Reads the cached resource only (run the decoupler fetch job first); writes workdir/<book>/progeny/.
# KEY_COMPS (colon-separated comparisonIDs) = comparisons whose top pathways get footprint-gene scatter plots.
set -euo pipefail
PROJECT=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
BOOK=04_pathway_tf_activity
MOD=$PROJECT/scripts/bulkRNAseq-enteric-neuron/analysis/$BOOK
LIB=$MOD/renv/library/R-4.5/x86_64-pc-linux-gnu
OPC=$PROJECT/workdir/$BOOK/omnipath_cache      # decoupleR may load OmnipathR: keep anything it writes out of ~
mkdir -p "$PROJECT/workdir/$BOOK/progeny" "$PROJECT/workdir/tmp" "$OPC/xdg_cache" "$OPC/xdg_config" "$OPC/xdg_data"
module purge; ml Singularity/3.6.4
singularity exec --cleanenv -B /nemo -B /camp -B /flask \
  --env R_LIBS_USER="$LIB",TMPDIR="$PROJECT/workdir/tmp",XDG_CACHE_HOME="$OPC/xdg_cache",XDG_CONFIG_HOME="$OPC/xdg_config",XDG_DATA_HOME="$OPC/xdg_data",R_USER_CACHE_DIR="$OPC/xdg_cache",R_USER_CONFIG_DIR="$OPC/xdg_config",R_USER_DATA_DIR="$OPC/xdg_data",PRG_PROJECT="$PROJECT",PRG_PROJECT_ID=GSE140291,PRG_REPO=bulkRNAseq-enteric-neuron,PRG_BOOK="$BOOK",PRG_DE_BOOK=01_main_analysis,PRG_ORGANISM=mouse,PRG_TOP=500,PRG_MINSIZE=5,PRG_KEY_COMPS="${KEY_COMPS:-comp_1:comp_3:comp_4:comp_5}",PRG_N_TOP="${N_TOP:-2}",PRG_SLURM_JOB="${SLURM_JOB_ID:-}" \
  --pwd "$MOD" "$IMAGE" Rscript "$MOD/R/progeny_activity.R"
echo "PROGENY JOB EXIT: $?"
