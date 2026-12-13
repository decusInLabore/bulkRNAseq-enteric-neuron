# bulkRNAseq-programs-PROGENy-signaling

Signalling-pathway activity (14 PROGENy pathways) from bulk RNA-seq results with decoupleR: mlm (primary) and ulm
(check) on the DESeq2 Wald statistic of every Wald comparison and on the gene-centred VST of every sample, BH within
each column, padj < threshold only. Rules: `SKILL.md`. Builds on `bulkRNAseq-programs-decoupler` (resource cache,
`dcp_*` helpers, renv, book scaffold) - run its renv and fetch jobs first.

**Cluster first:** the activity job (`scripts/run_progeny_activity.sh` -> `scripts/progeny_activity.R`) and the chapter
test render (`scripts/run_render_chapter.sh`) are Slurm jobs; the job reads the cached resource only, never OmniPath.

| file | purpose |
|---|---|
| `SKILL.md` | pathways, methods, inputs, BH, outputs, figures, interpretation caveats, gotchas |
| `scripts/progeny_activity.R` | activity driver (`PRG_*` environment): long / wide tables, agreement, significance summary, footprint genes, figures, parameters |
| `scripts/progeny_plots.R` | `prg_contrast_heatmap()`, `prg_bar()`, `prg_sample_heatmap()`, `prg_footprint_scatter()` - shared by job and chapter |
| `scripts/run_progeny_activity.sh` | Slurm template of the activity job (`KEY_COMPS`, `N_TOP` overridable) |
| `scripts/run_render_chapter.sh` | Slurm template: test render of one chapter (`CHAPTER=02_progeny.qmd`) |
| `templates/02_progeny.qmd.template` | book chapter: coverage, comparison heatmaps / bars / tables, method agreement, footprint scatter, sample heatmaps all / neuron / glia, reading guide |
| `examples/` | significance summary, method agreement and parameter record of the GSE140291 run |

Placeholders in the runner templates: `@@PROJECT@@ @@PROJECT_ID@@ @@ACCOUNT@@ @@IMAGE@@ @@BOOK@@ @@REPO@@ @@DE_BOOK@@
@@ORGANISM@@ @@KEY_COMPS@@`. Copy both R scripts into `analysis/<book>/R/`.
