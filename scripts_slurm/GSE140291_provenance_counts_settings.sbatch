#!/usr/bin/env bash
# Phase 'Pipeline and inputs', steps 2-3 (GSE140291):
#   bulkRNAseq-main-locate-input-data      -> design/GSE140291.input_data.yaml, .nfcore_methods.md
#   bulkRNAseq-main-create-design-file     -> data/rsem.merged.gene_counts.tsv, data/rsem.merged.gene_tpm.tsv (unmodified),
#                                             data/rsem.count.txt, data/dfTPM.txt (design-table order)
#   bulkRNAseq-main-define-analysis-settings -> design/GSE140291.analysis.settings.json
# Small text-file work; runs in the project container on a compute node (cluster first).
#SBATCH --job-name=GSE140291_inputs
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=00:30:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/%x_%j.out
set -euo pipefail
P=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
REPO=$P/scripts/bulkRNAseq-enteric-neuron
SK=$REPO/claude_skills
RES=$P/workdir/nfcore_rnaseq/rnaseq-results
IMG=/flask/apps/containers/all-singularity-images/r450.python310.ubuntu.22.04.v3.sif
ml Singularity/3.6.4
SING="singularity exec --bind /nemo:/nemo --bind /camp:/camp --bind /flask:/flask --pwd $REPO $IMG"
STEPS=${STEPS:-"1 2 3"}   # sbatch --export=ALL,STEPS=3 re-runs only the settings record
echo "node $(hostname) $(date) steps: $STEPS"
$SING python3 -c "import sys; print(sys.version)"

if [[ " $STEPS " == *" 1 "* ]]; then
echo "== 1 locate-input-data"
$SING python3 $SK/bulkRNAseq-main-locate-input-data/scripts/capture_nfcore_provenance.py \
    --project-id GSE140291 --primary $P/data/fastq --processed $RES --level gene --outdir $REPO/design
fi

if [[ " $STEPS " == *" 2 "* ]]; then
echo "== 2 count matrices"
$SING python3 $SK/bulkRNAseq-main-create-design-file/scripts/prepare_count_matrix.py \
    --design $REPO/design/design.table.txt \
    --counts $RES/star_rsem/rsem.merged.gene_counts.tsv --tpm $RES/star_rsem/rsem.merged.gene_tpm.tsv \
    --datadir $P/data
fi

if [[ " $STEPS " == *" 3 "* ]]; then
echo "== 3 analysis settings"
$SING python3 $SK/bulkRNAseq-main-define-analysis-settings/scripts/create_analysis_settings.py \
    --project-id GSE140291 --metadata $REPO/design/GSE140291.metadata.json --model $REPO/design/model.table.txt \
    --input-data $REPO/design/GSE140291.input_data.yaml --results-dir $RES \
    --answers $REPO/design/GSE140291.settings.answers.json --outdir $REPO/design \
    --container $IMG --git-repo-dir $REPO
fi
echo "done $(date)"
