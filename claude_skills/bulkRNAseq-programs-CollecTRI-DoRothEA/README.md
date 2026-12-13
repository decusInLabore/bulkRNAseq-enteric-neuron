# bulkRNAseq-programs-CollecTRI-DoRothEA

Transcription-factor (TF) activity from bulk RNA-seq results with decoupleR and signed regulons: **CollecTRI**
(primary, ulm) and **DoRothEA A-C** (robustness check), contrast level (DESeq2 Wald statistic of every Wald
comparison) and sample level (gene-centred VST), minsize 5, BH within each column, padj < 0.05 only. Rules: `SKILL.md`.
Builds on `bulkRNAseq-programs-decoupler` (renv, resource cache, `dcp_*` helpers, book scaffold).

**Cluster first:** the UniProt map fetch, the activity job and the chapter render are Slurm jobs; the sandbox / login
node only edits files, submits, polls and reads results back. No sandbox fallback.

| file | purpose |
|---|---|
| `SKILL.md` | signed regulons and ulm, UniProt accession translation, DoRothEA check, own-expression check, figures, links, caveats, gotchas |
| `scripts/tf_activity_helpers.R` | `tf_*` functions: regulon preparation (accession translation + cleaning), annotation, CollecTRI vs DoRothEA agreement, own-expression check, target tables, figures, gene-view URLs |
| `scripts/tf_activity.R` | driver run inside the container (`TFA_*` environment): writes `workdir/<book>/tf_activity/` |
| `scripts/run_fetch_uniprot_map.sh` | Slurm template: Ensembl `<release>.uniprot.tsv.gz` of the counts' release into `resources/` + provenance (fetch once) |
| `scripts/run_tf_activity.sh` | Slurm template: the activity job (`TFS_OF_INTEREST`, `N_TOP_TARGETS`, `N_SAMPLE_HEATMAP`, `MINSIZE`, `PADJ`) |
| `scripts/run_render_chapter.sh` | Slurm template: test-render one chapter (`CHAPTER=`) |
| `templates/03_tf_activity.qmd.template` | book chapter (`@@KEY_COMPS@@ @@FRACTION_COL@@ @@NEURON_LEVEL@@ @@GLIA_LEVEL@@ @@TF_OF_INTEREST@@`) |
| `examples/` | real records of the GSE140291 run: significant TFs per comparison, DoRothEA agreement, TF-of-interest status, regulon preparation log |

Order: decoupler renv + fetch -> `run_fetch_uniprot_map.sh` -> `run_tf_activity.sh` -> chapter -> `run_render_chapter.sh`.
Runner placeholders: `@@PROJECT@@ @@PROJECT_ID@@ @@REPO@@ @@BOOK@@ @@DE_BOOK@@ @@ORGANISM@@ @@ACCOUNT@@ @@IMAGE@@
@@ENSEMBL_RELEASE@@ @@ENSEMBL_SPECIES@@ @@ENSEMBL_PREFIX@@ @@TFS_OF_INTEREST@@`.
