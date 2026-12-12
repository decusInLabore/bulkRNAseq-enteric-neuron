---
name: bulkRNAseq-coverageplot-plotting
description: "IGV-style read-coverage figures and the coverage Quarto book of a bulk RNA-seq project, from the outputs of bulkRNAseq-coverageplot-preprocessing: one track per sample group with explicit replicate-agreement shading, the Ensembl transcript track with a reference transcript and its exon numbers, a whole-locus and an intron-compressed exon view, per-sample tracks, highlight bands and a per-exon coverage table. Re-implements the lab's wiggleplotr template look in ggplot2/patchwork. Load when coverage plots or the coverage report module are to be made or changed."
---

# Coverage plots and the coverage book

> **Cluster first (GSE140291 house rule):** run this module's compute as a Slurm job on Crick NEMO (SSH `boeings@login007.nemo.thecrick.org`, key `~/.ssh/id_rsa`, account `u_babs`, partition `ncpu`; `general-hpc-connection-skill`). Runner: `templates/render_coverage_book.sh`. The sandbox / login node only edits files, looks up metadata and submits / polls jobs.

## Trigger

Fire after `bulkRNAseq-coverageplot-preprocessing` has written `workdir/<module>/coverage/<gene>.coverage.rds`,
when figures or chapters of the coverage module are to be drawn. The optional knockout chapters belong to
`bulkRNAseq-coverageplot-knockout-efficiency`.

## Why This Exists

The house template drew coverage with wiggleplotr from RPKM bigWigs: semi-transparent per-sample areas whose
overlaps darkened where replicates agreed. That look reads well but the shading was an accident of alpha
blending and the input was smoothed and unstranded. This module keeps the look, makes the replicate shading
exact, and draws from the strand-specific, size-factor-normalised coverage of the preprocessing module.

## Figure design (fixed)

| element | rule |
|---|---|
| tracks | one per sample group, in the group colours of the design table, shared y axis, label `group (n = k)` |
| y | mean coverage per window / DESeq2 size factor ("fragments per base / size factor") |
| replicate shading | at each window the n replicate values are sorted; band k spans the k-th to (k+1)-th highest value with opacity k/n. Darkest = level reached by all replicates, faintest = by the top replicate only. Explain this in the first legend/section of every book. |
| views | `locus` (genomic scale, ~1500 windows) and `exons` (exonic blocks +30 bp at full scale, every intron compressed to the same gap, dotted lines; tick labels = genomic Mb of the block start) |
| transcript track | all Ensembl transcripts of the gene; the **reference transcript** first, labelled "(reference; exon numbers)", with its exon numbers in blue. Thick boxes protein-coding, thin boxes other biotypes; label `name  ENST  >` (direction) |
| reference transcript | set explicitly (`reference =`): Ensembl GTFs before ~release 108 carry no `Ensembl_canonical` tag. Choose the CCDS transcript whose exon numbering the biology uses (e.g. the allele description) |
| highlight | `data.frame(start, end)` in genomic coordinates; yellow band across tracks and transcript track |
| per-sample view | one track per sample, sample colours, free y axes (shape comparison independent of level) |
| sizes | group figure 12 x 8.5 in, per-sample 12 x 14 in; pdf + png via `rn_save_plot` |

## Functions (`scripts/coverage_plotting.R`, copy to `analysis/<module>/R/`)

- `cov_plot_gene(obj, groups, group_cols, view, highlight, reference, title, subtitle)` - group figure.
- `cov_plot_samples(obj, groups, sample_cols, view, highlight, reference)` - per-sample figure.
- `cov_xmap`, `cov_windows`, `cov_window_matrix`, `cov_band_data` - coordinates, windows, matrix, bands.
- `cov_tx_track`, `cov_tx_order` - transcript track.
- `cov_bin_summary(bin_counts, gene, groups)` - mean normalised fragments per exon bin and group.
- `cov_focus(obj, max_fold = 3)` - drops transcripts spanning > 3x the median span of the gene's CCDS transcripts
  (read-through models), trims locus and coverage; dropped ids in `obj$dropped_tx` (name them in the legend).
- `cov_reference_transcript(obj, given)` - the transcript whose exon numbers are printed: `reference_transcript` of
  the gene in `coverage_settings.yaml`, else the CCDS protein-coding transcript with most exons (then longest).

`groups` is a named character vector sample -> group in display order (design-table order of groups).

## The book (`analysis/<NN_coverage_plots>/`)

Same house setup as the main book (skills `bulkRNAseq-main-analysis-report-book`, `general-html-report-style`):
`_quarto.yml` (website, embed-resources, own `output-dir: html_local/<module>`), `_common.R` (paths,
`coverage_settings.yaml`, design, colours, `read_gene_coverage()`), `report_helpers.R`, `figure_style.R`,
css/scss/logos copied from the main book; chapters `NN_*.qmd` with `output-ext: htm`.

| page | content |
|---|---|
| `Coverage_Plots.qmd` | what the module adds; optional allele section (only if a `knockout:` block exists) |
| `01_<gene>_coverage.qmd` per gene of interest | how to read the figures; locus view; exon view; per-sample view; per-exon coverage table with KO/control ratios per stratum |
| `NN_gene_coverage_survey.qmd` (all genes) | every gene of `coverage_settings.yaml` in one place (target and control genes first): a gene table (role, documented event, region, transcripts drawn / not drawn, reference transcript, median fragments) and three drop-downs (`rn_dropdown_figures`, one figure number per entry) - exon view, whole locus, per mouse; `cov_focus()` on every gene; the knockout highlight on the target gene. Purpose stated up front: **visual inspection** of exon usage, no statistics; the text says what alternative splicing looks like (an exon changing relative to its neighbours) and what is easily over-read (alternative first/last exons, 5' coverage drop, tissue composition). Figure height 6 + 0.25 x transcripts (12 + ... per mouse) |
| knockout chapters | from `bulkRNAseq-coverageplot-knockout-efficiency` (optional) |
| methods, data access, process map | as in the main book; methods quote the counting rules of the preprocessing skill and the container |

Render on Slurm with `templates/render_coverage_book.sh` (CHAPTERS=... first, then the full book; one
`singularity exec`); `check_report.py` must pass.

## Gotchas

- Genes with an inflated Ensembl gene span (example: Fgfr2 record 3.26 Mb; two transcripts, ENSMUST00000020107 and ENSMUST00000124096, exceed 3x the CCDS span): use `cov_focus()`,
  or the exons are invisible at genomic scale.
- `geom_ribbon` joins across compressed introns unless the group aesthetic includes the exon block.
- The reference transcript is drawn with extra space below it (y + 0.6) so its exon numbers do not run into the
  next transcript label.
- Publishing the book as a bioLOGIC tab: skill `bulkRNAseq-main-build-biologic-website`, "Adding an analysis
  module tab" - the Report text gets the module intro with links to each chapter (`biologic.website.modules`).
- Free y axes only in the per-sample view; group tracks must share the axis.
- Keep project values (gene names, transcript ids, allele text) in `coverage_settings.yaml` and the chapters,
  never in `coverage_plotting.R`.
