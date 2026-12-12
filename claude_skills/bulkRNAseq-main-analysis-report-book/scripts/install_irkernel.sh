#!/bin/bash
#SBATCH --job-name=GSE140291_irkernel
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=%x.%j.out
# Install an R jupyter kernel into the project library so the mirror notebook can execute the
# same R code as the book (the image has no rpy2 and no IRkernel).
set -uo pipefail
PROJECT=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
IMAGE=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
BOOK=$PROJECT/scripts/bulkRNAseq-enteric-neuron/analysis/01_main_analysis
LIB=$BOOK/renv/library/R-4.5/x86_64-pc-linux-gnu
QHOME=$PROJECT/workdir/quarto_home
mkdir -p "$QHOME" "$PROJECT/workdir/tmp"
module purge; ml Singularity/3.6.4
singularity exec --cleanenv -B /nemo -B /camp -B /flask \
  --env HOME="$QHOME",R_LIBS_USER="$LIB",TMPDIR="$PROJECT/workdir/tmp",XDG_CACHE_HOME="$QHOME/.cache" \
  "$IMAGE" Rscript -e '
    options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = 4)
    need <- setdiff(c("IRkernel"), rownames(installed.packages()))
    if (length(need)) install.packages(need, lib = Sys.getenv("R_LIBS_USER"))
    if (requireNamespace("IRkernel", quietly = TRUE)) {
      IRkernel::installspec(name = "ir45", displayname = "R 4.5 (GSE140291)", user = TRUE)
      cat("IRKERNEL OK\n")
    } else cat("IRKERNEL FAILED\n")'
echo "--- kernels ---"
singularity exec --cleanenv -B /nemo -B /camp -B /flask --env HOME="$QHOME" "$IMAGE" jupyter kernelspec list 2>&1 | head
