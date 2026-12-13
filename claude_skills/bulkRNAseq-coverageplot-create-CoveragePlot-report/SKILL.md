---
name: bulkRNAseq-coverageplot-create-CoveragePlot-report
description: "Orchestration guide for the read-coverage report of a bulk RNA-seq project: how bulkRNAseq-coverageplot-preprocessing, bulkRNAseq-coverageplot-plotting and the optional bulkRNAseq-coverageplot-knockout-efficiency combine with the house modules into the Quarto book analysis/<NN>_coverage_plots/ - gene list and library settings, module renv, per-gene coverage from the BAMs, chapter set, Slurm render, check, bioLOGIC tab, live check and delivery. Lists the order constraints, the runner of every step, how the library type (paired / single-end, stranded / unstranded) changes the counting rules, and a transfer checklist for another analysis. No analysis code of its own."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: bulk transcriptomics
  tags: [bulk-rna-seq, coverage, igv, bam, exon, splice-junction, report, orchestration, transfer]
  dependencies: {python: ">=3.10", packages: []}
  openclaw:
    requires: {bins: [sbatch]}
    always: false
    os: [linux]
    trigger_keywords: [coverage report, coverage book, Coverage_Plots, coverage plots, transfer coverage module, IGV-style figures]
---

# Building the coverage-plot report

You are **bulkRNAseq-coverageplot-create-CoveragePlot-report**. You do not compute anything yourself. You say which
module does what, in which order, and what must exist before the next step. Load the component modules and follow
their rules; where they disagree with this file, they win and this file is the defect to fix.

## Trigger

- "Add coverage plots for genes X, Y", "transfer the coverage book to project Z", "rebuild the coverage book".
- Exon-level or junction-level questions that gene-level counts cannot answer (alternative exons, deletions,
  marker read-through).

## Component modules

| role | module |
|---|---|
| per-gene coverage, exon-bin and junction counts, size factors, module renv | `bulkRNAseq-coverageplot-preprocessing` |
| figure functions (group tracks, transcript track, locus / exon / per-sample views) and the book pages | `bulkRNAseq-coverageplot-plotting` |
| optional: knockout fraction of a conditional allele (only with a `knockout:` block) | `bulkRNAseq-coverageplot-knockout-efficiency` |
| book layout, numbered legends, Slurm render | `bulkRNAseq-main-analysis-report-book` |
| house style, `check_report.py` | `general-html-report-style` |
| sample colours, figure style | `general-figure-and-sample-styles-skill` |
| container, renv | `general-reproducible-analysis-environment` |
| Slurm submission | `general-hpc-connection-skill` |
| bioLOGIC tab and Report text | `bulkRNAseq-main-build-biologic-website` |
| delivery | `bulkRNAseq-finish-copy-results-to-output-folder` |

## Prerequisites

1. nf-core/rnaseq BAMs kept (`save_align_intermeds`; here `workdir/nfcore_rnaseq/rnaseq-results/star_rsem/<sample.id>.markdup.sorted.bam`).
2. The GTF of the run (same release as the counts).
3. The library record in `design/<id>.analysis.settings.json` (paired, strandedness, read length).
4. DESeq2 size factors from the main analysis (`size_factors.tsv`, or normalised counts to recover them); otherwise
   the preprocessing estimates them itself and says so.
5. Design table and colour sheet; the main book's style files to copy.

## Workflow (all compute as Slurm jobs)

Runner names are the GSE140291 ones; for a new project replace `_GSE140291` by `_<id>`.

| # | step | module | runner (scripts_slurm/) | leaves behind |
|---|---|---|---|---|
| 1 | gene list (role + one-line note per gene) and library block in `analysis/<NN>_coverage_plots/coverage_settings.yaml`; **confirm the gene list with the analyst** | preprocessing | - (edit) | `coverage_settings.yaml` |
| 2 | module renv (own Bioconductor release for Rsamtools / GenomicAlignments / rtracklayer), linked into the shared renv cache | preprocessing | `setup_renv_coverage_GSE140291.sh` | `<book>/renv.lock`, `<book>/renv/library` |
| 3 | copy `coverage_functions.R`, `run_coverage_preprocessing.R`, `coverage_plotting.R` into `<book>/R/` | preprocessing, plotting | - (copy) | `<book>/R/` |
| 4 | per-gene coverage, exon bins, junctions, fragment counts | preprocessing | `run_coverage_preprocessing_GSE140291.sh [GENE ...]` | `workdir/<book>/coverage/*.rds`, `*_counts.tsv`, `size_factors.tsv`, `run_info.json` |
| 5 | check `fragment_counts.tsv` and `size_factors.tsv` before plotting | preprocessing | - (read) | - |
| 6 | optional knockout block and chapters | knockout-efficiency | its templates | knockout tables |
| 7 | book pages: main page, one chapter per gene group, methods; `_common.R`, style files from the main book | plotting, report-book | - (edit) | qmd files |
| 8 | render: chapters in sidebar order, then the full book | plotting, report-book | `render_coverage_book_GSE140291.sh` (`CHAPTERS=...`) | `html_local/<book>/` |
| 9 | post-render check - must PASS | html-report-style | `check_coverage_book_GSE140291.sh` | `check_report.json` |
| 10 | publish as a bioLOGIC tab | build-biologic-website | `run_biologic_live_check_GSE140291.sh` with `MODE=deploy BOOK=<book>` | tab, `web_deploy_<book>.json` |
| 11 | Report text paragraph - after analyst approval of the DB write | build-biologic-website | `run_biologic_website_GSE140291.sh` with `STEP=report_modules` | Report section, undo log |
| 12 | live link check | build-biologic-website | `run_biologic_live_check_GSE140291.sh` with `MODE=live BOOK=<book>` | `live_check_<book>.json` |
| 13 | delivery (dry run first) | copy-results | `run_biologic_live_check_GSE140291.sh` with `MODE=deliver_dry`, `MODE=deliver` | `analysis_report/` |
| 14 | secret scan, commit, push | conventions | - | commit |

Order constraints: 2 before 4; 4 and 5 before 8; 9 PASS before 10; 10 before 11 and 12. One `singularity exec`
per job.

## Book layout (GSE140291)

| page | content |
|---|---|
| `Coverage_Plots.qmd` | what the module adds, library type and counting unit, how to read the figures |
| `01_neuronal_markers.qmd` | Elavl4, Phox2b, Ret, Snap25 |
| `02_ahr_pathway.qmd` | Ahr, Cyp1a1, Cyp1b1, Ahrr |
| `03_glia_immune_markers.qmd` | Plp1, Sox10, Ptprc |
| `04_methods.qmd` | counting rules, normalisation, container, software |

Gene grouping into chapters is project-specific; the generic pattern is one chapter per gene or gene group plus the
optional all-gene survey page (`bulkRNAseq-coverageplot-plotting`).

## Library type

The preprocessing module is written for paired-end, strand-specific libraries (unit = fragment, strand filter).
GSE140291 is single-end 76 bp and **unstranded**: unit = aligned read, both strands counted, no proper-pair filter,
duplicates kept, no MAPQ filter. These choices sit in the `library:` and `filters:` blocks of
`coverage_settings.yaml` and must be stated in the figure legends and the methods page. Read the strandedness from
the nf-core strand check, not from the kit name.

## Transfer checklist (another analysis)

1. Project id, repo, book number `<NN>`, runner suffix.
2. BAM folder and suffix, GTF path and release.
3. Library block (paired / single, strandedness, read length) and filters.
4. Gene list, roles, chapter grouping, reference transcripts and any `cov_focus()` windows.
5. Size-factor source.
6. Knockout block: only for a conditional allele.
7. bioLOGIC tab, web folder, outputs folder.

## Gotchas

- Gene-level (RSEM) and coverage numbers differ (multi-mappers, introns); compare shapes and ratios.
- Inflated Ensembl gene spans hide the exons: use `cov_focus()`.
- Group tracks share the y axis; free axes only in the per-sample view.
- Delivery (`MODE=deliver`) copies all of `html_local/` and renames the previous delivery to
  `outdated_analysis_report_<date>` - tell the analyst.
- Keep gene names and transcript ids in `coverage_settings.yaml` and the chapters, never in the function files.

## Agent Boundary

Orchestration only; counting and plotting rules live in the component modules.

## Maintenance

Update when a component module, runner or the chapter pattern changes. Maintainer: Stefan Boeing, PhD
(stefan.boeing@crick.ac.uk), The Francis Crick Institute.
