#!/bin/bash
#SBATCH --job-name=GSE140291_rm_tf_probe
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --account=u_babs
#SBATCH --output=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis/workdir/logs/%x.%j.out
# One-off: remove the TF-activity probe diagnostics workdir/tmp/tf_probe (requested by the analyst in the book phase);
# lists and logs what is removed to workdir/04_pathway_tf_activity/omnipath_cache_cleanup.log. Only that folder.
set -euo pipefail
PROJECT=/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/693_bulkRNASeq_enteric_neurons_Crick_vs_Bern_reanalysis
D=$PROJECT/workdir/tmp/tf_probe
LOG=$PROJECT/workdir/04_pathway_tf_activity/omnipath_cache_cleanup.log
[ -d "$D" ] && [ ! -L "$D" ] || { echo "nothing to remove: $D"; exit 0; }
[ "$(realpath "$D")" = "$D" ] || { echo "refused: $D resolves elsewhere"; exit 3; }
B=$(du -sb "$D" | cut -f1); N=$(find "$D" -type f | wc -l)
find "$D" -type f -printf '%s\t%p\n'
rm -rf -- "$D"
printf '%s\tremove_tf_probe\t%s\t%s\t(%s files; job %s)\n' "$(date -Iseconds)" "$B" "$D" "$N" "${SLURM_JOB_ID:-}" >> "$LOG"
echo "removed $D: $N files, $B bytes"
