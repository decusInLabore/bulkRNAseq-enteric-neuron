#!/bin/bash
#SBATCH --job-name=@@PROJECT_ID@@_progeny
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --account=@@ACCOUNT@@
#SBATCH --output=@@PROJECT@@/workdir/logs/%x.%j.out
# PROGENy pathway activity (skill bulkRNAseq-programs-PROGENy-signaling): 14 pathways, mlm (primary) + ulm (check),
# contrast level (DESeq2 Wald stat of every Wald comparison) and sample level (gene-centred VST), BH within column.
# Reads the cached resource only (run the decoupler fetch job first); writes workdir/<book>/progeny/.
# KEY_COMPS (colon-separated comparisonIDs) = comparisons whose top pathways get footprint-gene scatter plots.
set -euo pipefail
PROJECT=@@PROJECT@@
IMAGE=@@IMAGE@@
BOOK=@@BOOK@@
MOD=$PROJECT/scripts/@@REPO@@/analysis/$BOOK
LIB=$MOD/renv/library/R-4.5/x86_64-pc-linux-gnu
OPC=$PROJECT/workdir/$BOOK/omnipath_cache      # decoupleR may load OmnipathR: keep anything it writes out of ~
mkdir -p "$PROJECT/workdir/$BOOK/progeny" "$PROJECT/workdir/tmp" "$OPC/xdg_cache" "$OPC/xdg_config" "$OPC/xdg_data"
module purge; ml Singularity/3.6.4
singularity exec --cleanenv -B /nemo -B /camp -B /flask \
  --env R_LIBS_USER="$LIB",TMPDIR="$PROJECT/workdir/tmp",XDG_CACHE_HOME="$OPC/xdg_cache",XDG_CONFIG_HOME="$OPC/xdg_config",XDG_DATA_HOME="$OPC/xdg_data",R_USER_CACHE_DIR="$OPC/xdg_cache",R_USER_CONFIG_DIR="$OPC/xdg_config",R_USER_DATA_DIR="$OPC/xdg_data",PRG_PROJECT="$PROJECT",PRG_PROJECT_ID=@@PROJECT_ID@@,PRG_REPO=@@REPO@@,PRG_BOOK="$BOOK",PRG_DE_BOOK=@@DE_BOOK@@,PRG_ORGANISM=@@ORGANISM@@,PRG_TOP=500,PRG_MINSIZE=5,PRG_KEY_COMPS="${KEY_COMPS:-@@KEY_COMPS@@}",PRG_N_TOP="${N_TOP:-2}",PRG_SLURM_JOB="${SLURM_JOB_ID:-}" \
  --pwd "$MOD" "$IMAGE" Rscript "$MOD/R/progeny_activity.R"
echo "PROGENY JOB EXIT: $?"
