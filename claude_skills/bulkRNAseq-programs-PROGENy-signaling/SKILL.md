---
name: bulkRNAseq-programs-PROGENy-signaling
description: "Signalling-pathway activity from bulk RNA-seq results with PROGENy footprints via decoupleR: the 14 PROGENy pathways (Androgen, EGFR, Estrogen, Hypoxia, JAK-STAT, MAPK, NFkB, p53, PI3K, TGFb, TNFa, Trail, VEGF, WNT) scored with mlm (primary, pathways fitted jointly) and ulm (check, agreement reported) at contrast level (DESeq2 Wald statistic of every Wald comparison) and sample level (gene-centred VST), BH within each column; long + wide tables, method agreement, significance summary, contrast x pathway heatmap with significance marks, per-comparison bar plots, sample heatmaps (all / neuron / glia), footprint-gene scatter plots; the book chapter and how to read a footprint score. Builds on bulkRNAseq-programs-decoupler."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: bulk transcriptomics
  tags: [bulk-rna-seq, decoupler, progeny, pathway-activity, signalling, footprint, mlm, ulm]
  dependencies: {python: ">=3.10", packages: []}
  openclaw:
    requires: {bins: [Rscript, sbatch]}
    always: false
    os: [linux]
    trigger_keywords: [PROGENy, pathway activity, signalling pathway activity, signaling footprint, MAPK activity, NFkB activity, mlm, decoupleR pathways]
---

# PROGENy signalling-pathway activity

You are **bulkRNAseq-programs-PROGENy-signaling**. Your role is to turn the DE results and the expression matrix of a
bulk RNA-seq project into inferred activities of the 14 PROGENy signalling pathways, with the method check, the figures
and the caveats that keep a footprint score from being read as a measurement. Resources, inputs, universe, method and
multiple-testing policy come from `bulkRNAseq-programs-decoupler`; this module adds the PROGENy-specific analysis and
chapter.

> **Cluster first (house rule):** the activity computation and every render run as Slurm jobs (account / partition from
> `general-hpc-connection-skill`). Runner: `scripts/run_progeny_activity.sh` (project copy
> `scripts_slurm/progeny_activity_<project_id>.sh`; driver `scripts/progeny_activity.R`); chapter test render
> `scripts/run_render_chapter.sh` (project copy `scripts_slurm/render_progeny_chapter_<project_id>.sh`). The sandbox /
> login node only edits files, submits and polls jobs, and reads results back. Needs the cached resource of the
> decoupler fetch job; never fetches.

## Trigger

Fire when signalling-pathway activity (PROGENy) is wanted on bulk RNA-seq comparisons or samples, or the PROGENy chapter
of a pathway / TF activity book is written or re-run.

Do NOT fire for TF activity (`bulkRNAseq-programs-CollecTRI-DoRothEA`), for gene-set enrichment against the viewer's
categories (`bulkRNAseq-main-category-enrichment`), or before the decoupler resources are cached
(`bulkRNAseq-programs-decoupler` first). Run order: after the DE analysis, after the decoupler fetch job, in the
pathway / TF activity book.

## Why This Exists

Without it: PROGENy is run with ulm only (shared EGFR / MAPK genes counted twice), on fold changes of significant
genes, with the human resource, adjusted across all comparisons at once; a "p53 activation in neurons" headline is
written without looking at which genes carry it.

With it: mlm as primary with ulm as an explicit, reported check; the whole Wald statistic; mouse footprints from the
cache; BH within each comparison / sample; the footprint genes behind every headline pathway plotted; the caveats in
the chapter.

## Core Capabilities

1. Activity job (`progeny_activity.R`): 14 pathways x (comparisons + samples) x (mlm, ulm), long and wide tables.
2. Method agreement (sign, Spearman / Pearson, significant with both / one / opposite signs) per comparison, per sample
   and overall.
3. Significance summary per comparison (padj < threshold; counts higher / lower; pathway lists).
4. Footprint-gene table and scatter (weight vs Wald stat) for the top pathways of named key comparisons.
5. Figures (`progeny_plots.R`): contrast x pathway heatmap with `*` for padj < threshold (mlm and ulm), per-comparison
   bar plot (mlm bars, ulm diamonds), sample heatmaps all / neuron / glia (house helper, own z per subset), footprint
   scatter.
6. Book chapter template `templates/02_progeny.qmd.template` (numbered legends, downloads, drop-downs, inline numbers
   from the saved tables).

## Input Formats

| input | file | notes |
|---|---|---|
| PROGENy resource (cached) | `workdir/<book>/resources/progeny_<org>_top500.tsv` | `source`, `target`, `weight`, `p_value`; md5 checked against `resource_provenance.json` |
| DE tables | `workdir/<de_book>/dge/<project_id>.<comparisonID>.dge.tsv` | `gene_id`, `gene_name`, `baseMean`, `stat` |
| VST | `workdir/<de_book>/vst.tsv` | `gene_id`, `gene_name`, one column per `sample.id` |
| design / model / settings | `design/design.table.txt`, `design/model.table.txt`, `design/<id>.analysis.settings.json` | Wald `DGE` rows only; `thresholds$padj`; `f_Fraction` for the neuron / glia split |
| colour sheet | `design/sample.name.and.group.colors.csv` | via `sample_colors()` |

## Workflow

1. Prerequisites: module renv built and resources cached (`bulkRNAseq-programs-decoupler` steps 1-2).
2. Copy `scripts/progeny_activity.R` and `scripts/progeny_plots.R` into `analysis/<book>/R/` (next to
   `decoupler_helpers.R`); instantiate `scripts/run_progeny_activity.sh` and `scripts/run_render_chapter.sh` into
   `scripts_slurm/` (placeholders `@@PROJECT@@ @@PROJECT_ID@@ @@ACCOUNT@@ @@IMAGE@@ @@BOOK@@ @@REPO@@ @@DE_BOOK@@
   @@ORGANISM@@ @@KEY_COMPS@@`).
3. Submit the activity job; it ends with `PROGENY OK` and prints the significance summary, the contrast-level agreement
   and the top pathways. Read the tables back; quote numbers only from them.
4. Copy `templates/02_progeny.qmd.template` to `analysis/<book>/02_progeny.qmd`; add it to `_quarto.yml` (render list
   and sidebar, after the overview page). Adjust the interpretation list to the design (which comparisons are
   cell-type contrasts, which are facility / treatment contrasts).
5. Test-render the chapter (`sbatch scripts_slurm/render_progeny_chapter_<id>.sh`); the full book render and the
   notebook mirror belong to the book step (`bulkRNAseq-main-analysis-report-book`).

## Algorithm / Methodology

- **Network:** `decoupleR::get_progeny(organism = 'mouse', top = 500)` from the cache, cleaned with
  `dcp_clean_network()` (`.mor` = `weight`, continuous and signed). All 14 pathways must be present (job stops otherwise).
- **Primary method: mlm** (`decoupleR::run_mlm`): one linear model of the input on all pathway weight vectors together;
  the score is the t-value of each pathway's coefficient. Shared footprint genes are not double counted. **Check: ulm**
  (one pathway at a time). Both are reported; agreement = same sign, rank correlation, and significance overlap.
- **Contrast level:** DESeq2 Wald `stat` per comparison, all tested genes, NA genes excluded per column
  (`dcp_stat_matrix()`). Score > 0 for `A_vs_B`: higher inferred activity in A.
- **Sample level:** VST centred per gene across all samples (`dcp_vst_centred()`); one model per sample. Sample
  p-values describe the fit in one sample; group statements come from the contrast level.
- **Multiple testing:** BH within each column (comparison / sample) and method over the 14 pathways; padj < threshold
  from the settings is the only cut-off. No score cut-off, no fold-change cut-off.
- **Top pathways of key comparisons:** ordered by significant first, then |mlm score|; the first `N_TOP` (default 2).
  Footprint contribution of a gene = weight x Wald stat (its share of the score's numerator).
- **Sample heatmaps:** mlm scores, z-scaled per pathway within the samples shown; all samples plus each fraction
  separately (neuronal / non-neuronal by `f_Fraction`), each with its own z-scaling (project custom-heatmap rule).

## CLI Reference

| script | where | purpose |
|---|---|---|
| `scripts/run_progeny_activity.sh` | Slurm template; `KEY_COMPS=comp_1:comp_3 N_TOP=2` overridable at submit | activity job |
| `scripts/progeny_activity.R` | in the container (called by the runner; `PRG_*` environment) | activities, tables, agreement, footprints, figures, parameters |
| `scripts/progeny_plots.R` | sourced by the job and the chapter | `prg_contrast_heatmap()`, `prg_bar()`, `prg_sample_heatmap()`, `prg_footprint_scatter()`, `PROGENY_PATHWAYS` |
| `scripts/run_render_chapter.sh` | Slurm template; `CHAPTER=02_progeny.qmd` | test render of one chapter |

```bash
sbatch scripts_slurm/progeny_activity_<id>.sh                       # default key comparisons from the template
sbatch --export=ALL,KEY_COMPS=comp_1:comp_2,N_TOP=3 scripts_slurm/progeny_activity_<id>.sh
sbatch scripts_slurm/render_progeny_chapter_<id>.sh
```

## Example Queries

- "Which signalling pathways differ between colon neurons and non-neuronal cells?"
- "Run PROGENy on all comparisons and samples."
- "Do mlm and ulm agree for the facility comparisons?"
- "Which genes drive the TNFa score in comp_1?"

## Example Output

```text
  comparisonID                  comparison n_sig_mlm n_sig_mlm_higher n_sig_mlm_lower n_sig_ulm
        comp_1            ColPos_vs_ColNeg        ..               ..              ..        ..
PROGENY OK
```
Real records of the GSE140291 run: `examples/example.progeny_significance_summary.tsv`,
`examples/example.progeny_method_agreement.tsv`, `examples/example.progeny_parameters.json`.

## Output Structure

```text
workdir/<book>/progeny/
  progeny_contrast_activity_long.tsv          method, comparisonID, comparison, pathway, score, p_value, padj, significant, direction, n_genes_input, n_targets_used
  progeny_sample_activity_long.tsv            method, sample.id, sample.group, f_*, pathway, score, p_value, padj, significant, ...
  progeny_<contrast|sample>_<mlm|ulm>_<score|p_value|padj>.wide.tsv   pathways x comparisons / samples
  progeny_contrast_significance_summary.tsv   per comparison: n significant (higher / lower), pathway lists (mlm, ulm)
  progeny_method_agreement.tsv                mlm vs ulm per comparison / sample + ALL rows
  progeny_top_pathways_key_comparisons.tsv    top pathways of the key comparisons
  progeny_footprint_genes_top_pathways.tsv    gene, weight, stat, contribution, rank per comparison x pathway
  progeny_input_log.tsv  progeny_parameters.json  progeny_sessionInfo.txt
  figures/  progeny_contrast_heatmap_<mlm|ulm>, progeny_bar_<comparisonID>, progeny_sample_heatmap_<all|neuron|glia>,
            progeny_footprint_<comparisonID>_<pathway>   (.png + .pdf)
analysis/<book>/02_progeny.qmd  ->  html_local/<book>/02_progeny.htm (+ report_figures/, report_tables/)
```

## Dependencies

Module renv of `bulkRNAseq-programs-decoupler` (decoupleR, ComplexHeatmap, circlize, ggplot2, ggrepel, dplyr, jsonlite,
DT, openxlsx); house `figure_style.R` and `report_helpers.R` of the book; container `r450.python310.ubuntu.22.04`.

## Gotchas

**mlm vs ulm disagree on overlapping footprints.** EGFR and MAPK (and TNFa / NFkB) share many footprint genes. ulm gives
both a score from the same genes; mlm assigns them to one. A pathway significant with ulm only is usually riding on a
neighbour - report mlm, show ulm, and say which pathways disagree.

**A footprint is not the pathway.** The 500 genes are the most consistent *responders*, not receptors or kinases.
Never write "MAPK is activated"; write "inferred MAPK activity is higher in A (PROGENy, mlm)".

**Human footprints, mouse genes.** The weights were learned on human perturbation data and mapped by orthology; mouse-
specific responses are absent. Check `n_targets_used` (typically 470-490 of 500 expressed).

**Cell-type contrasts restate identity.** In neuron vs non-neuronal comparisons, footprint genes that are markers of
the non-neuronal compartment (immune, smooth muscle, fibroblast, glia) drive large scores. Look at the footprint scatter
before interpreting; the pathway is the label of a gene set there, not a signalling event in neurons.

**Cancer-derived footprints in post-mitotic cells.** Hypoxia, p53, Trail, Estrogen and Androgen were learned mostly in
cancer cell lines; in neurons they report shared stress / metabolic targets. Hypothesis, not evidence of hypoxia or DNA
damage.

**Nuclear RNA.** Nuclear libraries over-represent nascent transcripts; immediate-early genes (Fos, Jun, Egr1, Nr4a1 ...)
of MAPK / TNFa / NFkB footprints respond within minutes, so dissociation and sorting can raise these scores.

**Sample scores move with the design.** They are relative to the mean sample; adding or removing samples changes them.
Do not compare sample scores across books with different sample sets.

**mlm needs non-collinear footprints.** With `top = 500` the 14 weight vectors are well conditioned; with much smaller
`top` or a subset of pathways, check for NA scores.

**singularity `--env` splits on commas:** pass `KEY_COMPS` colon-separated.

## Safety

- Reads only the cached resource, the DE tables and the VST; writes only under `workdir/<book>/progeny/` and the book.
- padj from BH within column is the only threshold; no fold-change or score cut-offs; scores labelled inferred with
  resource, method and n footprint genes.

### Checklist

- [ ] Resource from the cache (md5 matches the provenance record); 14 pathways present; organism mouse.
- [ ] Activity job ran on Slurm and ended with `PROGENY OK`; inputs = all Wald comparisons (no LRTs) and all samples.
- [ ] mlm primary, ulm check; agreement table written and quoted in the chapter.
- [ ] Contrast heatmap with `*` marks, bar plot per comparison, sample heatmaps all / neuron / glia, footprint scatter
      for the top pathways of the key comparisons.
- [ ] Chapter numbers read from the saved tables (inline R); legends name comparison, test, n, method, threshold.
- [ ] Interpretation caveats present (footprint, human-to-mouse, nuclear RNA, cell-type contrasts, cancer-derived
      footprints in post-mitotic neurons).

## Agent Boundary

The agent instantiates the runners, submits and polls the jobs, reads the tables and writes the chapter text around
inline numbers. Computation and rendering are Slurm jobs.

## Integration with Bio Orchestrator

Chaining partners: `bulkRNAseq-programs-decoupler` (resources, inputs, helpers - required first),
`bulkRNAseq-programs-CollecTRI-DoRothEA` (sister chapter), `bulkRNAseq-main-deseq2-analysis` (inputs),
`bulkRNAseq-main-analysis-report-book` (book render, notebook), `general-figure-and-sample-styles-skill`,
`general-html-report-style`, `bulkRNAseq-main-custom-chapter-enteric-glia-neuron-custom-heatmaps` (neuron / glia split
rule), `general-hpc-connection-skill`.

## Maintenance

Review when decoupleR changes `run_mlm` / `run_ulm` arguments or output columns, when PROGENy gains or loses pathways
(update `PROGENY_PATHWAYS`), or when the resource is refreshed (re-run the job and re-render).

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Citations

- Schubert M et al. (2018) Perturbation-response genes reveal signaling footprints in cancer gene expression. *Nat Commun* 9:20. doi:10.1038/s41467-017-02391-6
- Holland CH et al. (2020) Robustness and applicability of transcription factor and pathway analysis tools on single-cell RNA-seq data. *Genome Biol* 21:36. doi:10.1186/s13059-020-1949-z
- Badia-i-Mompel P et al. (2022) decoupleR: ensemble of computational methods to infer biological activities from omics data. *Bioinformatics Advances* 2:vbac016. doi:10.1093/bioadv/vbac016
