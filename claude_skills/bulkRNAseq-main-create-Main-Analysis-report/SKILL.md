---
name: bulkRNAseq-main-create-Main-Analysis-report
description: "Orchestration guide for the main analysis report of a bulk RNA-seq project, from raw data to a published, delivered Quarto book: how the bulkRNAseq-prep-*, bulkRNAseq-main-*, bulkRNAseq-powerpoint/publish-* and bulkRNAseq-finish-* modules are chained - GEO download, design file, nf-core/rnaseq, input record, analysis settings, DESeq2, PCA attribution, category enrichment, the 16-page book analysis/01_main_analysis/ (chapter-to-module map), methods, result review, literature context, Excel result table, bioLOGIC website, slide deck, delivery. Gives the runner of every step, the order constraints, the analyst decisions to collect, and a transfer checklist for another analysis. No analysis code of its own."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: bulk transcriptomics
  tags: [bulk-rna-seq, deseq2, report, quarto, biologic, orchestration, transfer]
  dependencies: {python: ">=3.10", packages: []}
  openclaw:
    requires: {bins: [sbatch]}
    always: false
    os: [linux]
    trigger_keywords: [main analysis report, Main_Analysis, main book, end to end bulk RNA-seq, transfer main analysis, rebuild report]
---

# Building the main analysis report

You are **bulkRNAseq-main-create-Main-Analysis-report**. You do not compute anything yourself. You say which module
does what, in which order, what must exist before the next step, and which decisions the analyst makes. Load the
component modules and follow their rules; where they disagree with this file, they win and this file is the defect
to fix.

## Trigger

- "Run the bulk RNA-seq analysis end to end", "transfer this analysis to project X", "which module builds chapter N".

## Analyst decisions to collect first (ask; never assume)

1. Data source: public GEO series (which SubSeries) or in-house FASTQ / nf-core results.
2. Contrasts (`comp_*`), LRT models, factors that are recorded but not modelled.
3. Reference genome and annotation release; nf-core/rnaseq version.
4. Sample colours; report title; lab, scientist, analyst; publication to cite.
5. Significance thresholds (GSE140291: padj < 0.05 only, no log2FC cut-off, no threshold lines).
6. Genes of interest; category collections for enrichment.
7. bioLOGIC: whether to build a website, database, category table, viewer name, access (public / users).
8. Outputs folder for delivery.

## Workflow

All compute runs as Slurm jobs (`general-hpc-connection-skill`); the sandbox only edits, looks up metadata and
submits / polls. Runner names are the GSE140291 ones (`_GSE140291` -> `_<id>`).

### A. Data and design

| # | step | module | runner (scripts_slurm/) | leaves behind |
|---|---|---|---|---|
| A1 | project folder, `envs/ workdir/ html_local/ data/ scripts/`, repo clone | `general-setup-folder-structure-and-project-directory` | - | folders |
| A2 | GEO / SRA FASTQ download + MD5 verification (public data only) | `bulkRNAseq-prep-GEO-download` | `GSE140291_geo_download_array.sbatch`, `GSE140291_geo_verify.sbatch` | `data/fastq/raw/`, `by_sample/`, manifest |
| A3 | base design sheet + answers from GEO / ENA (+ prior in-house design) - **show for review** | `bulkRNAseq-prep-create-design-file-from-GEO` | - (python, light) | design review TSVs, answers JSON |
| A4 | design table, model table, metadata JSON, colour sheet | `bulkRNAseq-main-create-design-file` | - | `design/` |
| A5 | nf-core/rnaseq (reference preflight, samplesheet in sample names, params, head job; keep BAMs) | `bulkRNAseq-main-run-nf-core-rnaseq` | `preflight_nfcore.sh`, `run_nfcore_rnaseq_GSE140291.sh` | `workdir/nfcore_rnaseq/` |
| A6 | provenance record, counts and TPM in sample names | `bulkRNAseq-main-locate-input-data` (+ `create-design-file` count prep) | `GSE140291_provenance_counts_settings.sbatch` | `data/rsem.count.txt`, `data/dfTPM.txt`, provenance |
| A7 | analysis settings (strandedness, read length, thresholds, genes of interest, viewer labels, bioLOGIC DB) | `bulkRNAseq-main-define-analysis-settings` | (same job as A6) | `design/<id>.analysis.settings.json` |

### B. Analysis

| # | step | module | runner | leaves behind |
|---|---|---|---|---|
| B1 | module renv of the main book | `general-reproducible-analysis-environment` | `setup_renv_main_GSE140291.sh` (+ `add_renv_heatmap_*`, `add_renv_biologic_*` for later additions) | `renv.lock` |
| B2 | DESeq2: Wald per comparison, LRTs, shrinkage, VST, PCA, viewer column contract | `bulkRNAseq-main-deseq2-analysis` | `run_deseq2_GSE140291.sh` (driver `deseq2_analysis_GSE140291.R`) | `workdir/01_main_analysis/` |
| B3 | PCA variance attribution (incl. unmodelled factors) | `bulkRNAseq-main-pca-variance-attribution` | driver `pca_attribution_GSE140291.R` (no dedicated `.sh`; submit via `general-hpc-connection-skill`) | attribution table + tile plots |
| B4 | category DB probe, project GMT keyed by cat_id | `bulkRNAseq-main-category-enrichment` | `run_probe_category_db_GSE140291.sh`; driver `build_project_gmt_GSE140291.R` (module template `run_build_gmt.sh`) | project GMT, category index |
| B5 | hypergeometric + fGSEA | `bulkRNAseq-main-category-enrichment` | driver `enrichment_GSE140291.R` (module template `run_enrichment.sh`) | enrichment tables |

### C. Book (`analysis/01_main_analysis/`)

| page | module(s) |
|---|---|
| `Main_Analysis.qmd` (main page, tab) | `bulkRNAseq-main-analysis-report-book`, `general-html-report-style` (front matter, cited paper + abstract) |
| `00_process_map.qmd` (first, rendered last) | `general-nf-metro-dokumentation-skill` (`build_process_map_GSE140291.sh`, `setup_nfmetro_venv_GSE140291.sh`) |
| `01_analysis_guide.qmd`, `02_data_access.qmd` | report-book (templates), `bulkRNAseq-main-locate-input-data` |
| `03_design_and_model.qmd` | `bulkRNAseq-main-create-design-file` |
| `04_alignment_qc.qmd` | `bulkRNAseq-main-locate-input-data` (nf-core / MultiQC) |
| `05_sample_characterization.qmd` | report-book, `general-figure-and-sample-styles-skill` |
| `06_pca.qmd` | `bulkRNAseq-main-deseq2-analysis`, `bulkRNAseq-main-pca-variance-attribution` (loadings plot: all genes as dots) |
| `07_heatmaps.qmd` (+ include `07b_heatmaps_neuron_glia.qmd`) | report-book; `bulkRNAseq-main-custom-chapter-enteric-glia-neuron-custom-heatmaps` (**project-only**, drop when transferring) |
| `08_dge.qmd`, `09_lrt.qmd` | `bulkRNAseq-main-deseq2-analysis` (MA plot before every volcano) |
| `10_enrichment_hypergeometric.qmd`, `11_gsea.qmd` | `bulkRNAseq-main-category-enrichment` (MA / volcano / heatmap links with `&cat_id=`) |
| `12_project_summary.qmd` | report-book |
| `13_methods.qmd` | `bulkRNAseq-main-methods-summary` |
| `14_result_review.qmd` | `bulkRNAseq-main-result-reasoning` (written last among analysis chapters) |
| `15_literature_context.qmd` | `bulkRNAseq-main-analysis-contextualization` (`literature_context_GSE140291.sh`; LITERATURE RULES) |

Render and check: `render_book_GSE140291.sh` (`FRESH=1` default: counters rebuilt in sidebar order; never two
renders at once), then `check_book_GSE140291.sh` (`check_report.py` + GSEA link check) - must PASS. The Excel result
table (`<id>.result.table.xlsx`) is built by the website module **before** the render so the book can link it.

### D. Publication and delivery

| # | step | module | runner | leaves behind |
|---|---|---|---|---|
| D1 | viewer tables, Excel result table | `bulkRNAseq-main-build-biologic-website` | `run_biologic_website_GSE140291.sh` `STEP=build` | `workdir/02_biologic_website/` |
| D2 | pre-upload link check | build-biologic-website | `run_biologic_live_check_GSE140291.sh` `MODE=pre` | `precheck.json` |
| D3 | upload tables, gene sets, settings, project / experiment / report rows, users (DB writes: analyst approval, undo log, `bl_connection()` resolver) | build-biologic-website | `run_biologic_website_GSE140291.sh` `STEP=upload` (`replace`, `verify_r`) | DB rows, `operational_db_changes.json` |
| D4 | web folder: tabs, GitHub_Repo button | build-biologic-website | `run_biologic_live_check_GSE140291.sh` `MODE=deploy BOOK=01_main_analysis` | web folder |
| D5 | live link check | build-biologic-website | `MODE=live` | `live_check_<book>.json` |
| D6 | result deck (from rendered results only) | `bulkRNAseq-powerpoint-presentation` | `build_presentation_GSE140291.sh` | `presentations/<id>.result.summary.pptx` |
| D7 | slides + downloads on bioLOGIC (deck and Excel in the Report section) | `bulkRNAseq-publish-powerpoint-presentation-on-biologic` | `MODE=publish_pres` | `slides/`, `report_presentations/` |
| D8 | delivery to the outputs folder | `bulkRNAseq-finish-copy-results-to-output-folder` | `MODE=deliver_dry`, then `MODE=deliver` | `analysis_report/`, manifest |
| D9 | repository scrub + secret scan, commit, push | `GSE140291-project-conventions` | - | commit |

Further books (coverage, pathway / TF activity) follow `bulkRNAseq-coverageplot-create-CoveragePlot-report` and
`bulkRNAseq-programs-create-Pathway-TF-Activity-report` and reuse D4, D5, D8.

## Order constraints

A3 reviewed before A4; A4 before A5; A5 before A6/A7; A7 before B2; B2 before B3-B5 and every chapter;
`14_result_review` after all other analysis chapters; `15_literature_context` after the review; D1 before the final
render; check PASS before D3/D4; D6 after the books are final; D8 last.

## Transfer checklist (another analysis)

1. Project id, repo, project folder, runner suffix, output and web paths.
2. Data source (A2-A3 only for public data) and the design: factors, contrasts, LRTs, unmodelled factors.
3. Reference and annotation release; nf-core version and params.
4. Colours, title, authors, cited publication.
5. Thresholds, genes of interest, category collections.
6. Drop project-only modules (here the neuron / glia heatmap include).
7. bioLOGIC project, database, viewer, access.
8. Rewrite the summary, review and literature chapters from the new results; nothing interpretive transfers.

## Gotchas

- Use the canonical project path (`.../Projects/...`), not a symlinked variant; symlinks break inside the container.
- Never reuse results of an earlier analysis of the same data ("no old results").
- Delivery copies all of `html_local/` and renames the previous delivery to `outdated_analysis_report_<date>`.
- Three R drivers (`pca_attribution_*`, `build_project_gmt_*`, `enrichment_*`) have no project `.sh` runner in
  GSE140291; when transferring, generate one from the module template so every step has a runner.
- The nbstripout git filter points at a python that exists only inside the container: `git add` / `git diff` of
  notebooks fail on the login node; scan secrets with `--no-textconv`.

## Agent Boundary

Orchestration only; method rules live in the component modules, house rules in the project conventions.

## Maintenance

Update when a module, runner or chapter is added, renamed or removed. Maintainer: Stefan Boeing, PhD
(stefan.boeing@crick.ac.uk), The Francis Crick Institute.
