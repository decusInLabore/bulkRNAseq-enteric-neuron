---
name: bulkRNAseq-programs-create-Pathway-TF-Activity-report
description: "Orchestration guide for the pathway and transcription-factor (TF) activity report of a bulk RNA-seq project: which of the bulkRNAseq-programs-* and general-* modules are used, in which order, with which Slurm runner, which inputs each step needs and which outputs it leaves, how the steps assemble into the Quarto book analysis/<NN>_pathway_tf_activity/ (overview, PROGENy, TF activity, methods, downloads) plus the mirrored rpy2 notebook, and how the book is checked, published as a bioLOGIC tab, delivered and cleaned up. Written so the module can be transferred to another analysis: a transfer checklist lists every project-specific value. Contains no analysis code of its own; the rules live in the component modules."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: bulk transcriptomics
  tags: [bulk-rna-seq, decoupler, progeny, collectri, dorothea, pathway-activity, tf-activity, report, orchestration, transfer]
  dependencies: {python: ">=3.10", packages: []}
  openclaw:
    requires: {bins: [sbatch]}
    always: false
    os: [linux]
    trigger_keywords: [pathway activity report, TF activity report, Pathway_TF_Activity, activity book, transfer activity module, decoupleR report]
---

# Building the pathway / TF activity report

You are **bulkRNAseq-programs-create-Pathway-TF-Activity-report**. You do not compute anything yourself. You say
which module does what, in which order, and what must exist before the next step starts. Load the component modules
named in each step and follow their rules; where this file and a component disagree, the component wins and this
file is the defect to fix.

## Trigger

- "Add the pathway / TF activity analysis to project X", "transfer the activity book", "rebuild the activity book".
- A new project needs PROGENy and CollecTRI / DoRothEA results as a separate book next to the main analysis.

## Why This Exists

The activity report is built from three method modules plus five house modules and about a dozen Slurm runners.
Each module documents its own step. None of them shows the whole chain, the order constraints, or the list of
values that change when the module moves to another dataset. This file does.

## Component modules

| role | module |
|---|---|
| shared infrastructure: renv, resource fetch + cache + provenance, gene universe, inputs, method / BH policy, book + notebook scaffold, OmniPath cleanup | `bulkRNAseq-programs-decoupler` |
| pathway chapter `02_progeny.qmd` | `bulkRNAseq-programs-PROGENy-signaling` |
| TF chapter `03_tf_activity.qmd` | `bulkRNAseq-programs-CollecTRI-DoRothEA` |
| book layout, numbered legends, Slurm render, mirrored notebook | `bulkRNAseq-main-analysis-report-book` |
| house style, `check_report.py` | `general-html-report-style` |
| figures, sample colours | `general-figure-and-sample-styles-skill` |
| container, renv, Jupyter venv + rpy2, nbstripout | `general-reproducible-analysis-environment` |
| Slurm submission | `general-hpc-connection-skill` |
| bioLOGIC tab and Report text | `bulkRNAseq-main-build-biologic-website` |
| delivery to the outputs folder | `bulkRNAseq-finish-copy-results-to-output-folder` |

## Prerequisites (must exist before step 1)

From the main analysis (`bulkRNAseq-main-create-Main-Analysis-report`):

1. `design/design.table.txt`, `design/model.table.txt`, `design/<id>.analysis.settings.json` and the colour sheet.
2. The DESeq2 outputs of `bulkRNAseq-main-deseq2-analysis` in `workdir/01_main_analysis/`: one Wald result table
   per `comp_*` (column `stat` is the contrast input) and the VST matrix (the sample-level input).
3. The GTF of the counts (gene symbols, and the Ensembl UniProt xrefs of the same release for the TF step).
4. The organism and the main book's style files (`_common.R`, `report_helpers.R`, `figure_style.R`, css / scss /
   logos), copied into the new book.

## Workflow (all compute as Slurm jobs; cluster first, no sandbox fallback)

Runner names are the GSE140291 ones; for a new project replace `_GSE140291` by `_<id>`. Each project runner was
generated from the template named in its header comment.

| # | step | module | runner (scripts_slurm/) | leaves behind |
|---|---|---|---|---|
| 1 | book scaffold: `analysis/<NN>_pathway_tf_activity/` from the decoupler templates (`_quarto.yml`, `_common.R`, overview qmd, notebook); copy style files from the main book | decoupler | - (edit) | book folder, `workdir/<book>/` |
| 2 | module renv (decoupleR, OmnipathR pinned to GitHub, house helpers) linked into the shared renv cache | decoupler | `setup_renv_programs_GSE140291.sh` | `<book>/renv.lock`, `<book>/renv/library` |
| 3 | fetch PROGENy, CollecTRI, DoRothEA once for the organism; cache + provenance + coverage; needs internet on the compute node (if not: stop, ask) | decoupler | `fetch_programs_resources_GSE140291.sh` (`MODE=fetch|cache|refresh`) | `workdir/<book>/resources/`, `omnipath_cache/` |
| 4 | PROGENy: mlm (primary) + ulm (check) on the Wald stat of every comparison and the gene-centred VST of every sample; BH per column | PROGENy | `progeny_activity_GSE140291.sh` | `workdir/<book>/progeny/` |
| 5 | translate UniProt accessions left in the mouse regulons via the Ensembl xrefs of the counts' release (analyst decision) | CollecTRI-DoRothEA | `fetch_uniprot_map_GSE140291.sh` | mapping table, `regulon_preparation_log.tsv`, `regulon_coverage.tsv` |
| 6 | TF activity: CollecTRI ulm (primary) + DoRothEA A-C (check); TF own-expression check | CollecTRI-DoRothEA | `tf_activity_GSE140291.sh` | `workdir/<book>/tf_activity/` |
| 7 | chapter renders while developing (optional) | PROGENy / TF | `render_progeny_chapter_GSE140291.sh`, `render_tf_chapter_GSE140291.sh` | - |
| 8 | write the overview (`<Main>.qmd`), methods (`04_activity_methods.qmd`) and downloads (`05_activity_downloads.qmd`) chapters; numbers only read from the step 4-6 tables | report-book, decoupler | - (edit) | qmd files |
| 9 | project Jupyter venv inside the container (jupyter, rpy2, nbconvert, nbstripout; kernel registered in `envs/jupyter_data`) - once per project | reproducible-environment | `setup_jupyter_venv_GSE140291.sh` | `envs/jupyter_venv_py310/`, env record |
| 10 | fresh full book render in chapter order (`FRESH=1` clears freeze cache, numbering registry and output) | report-book | `render_activity_book_GSE140291.sh` | `html_local/<book>/` |
| 11 | execute the mirrored notebook after the render (a fresh render deletes the notebook page); executed copy to workdir, repo copy stays output-free | report-book | `run_notebook_activity_GSE140291.sh` | `<Main>_notebook.htm`, reproduction check TSVs |
| 12 | post-render check - must PASS; its JSON is the gate of step 16 | html-report-style | `check_activity_book_GSE140291.sh` | `workdir/<book>/check_report.json` |
| 13 | publish as a bioLOGIC tab (`web_deploy.py`, tab name = main qmd name) | build-biologic-website | `run_biologic_live_check_GSE140291.sh` with `MODE=deploy BOOK=<book>` | web folder tab, `web_deploy_<book>.json` |
| 13b | Report text paragraph for the tab - only after the analyst approves the DB write | build-biologic-website | `run_biologic_website_GSE140291.sh` with `STEP=report_modules` | Report section, undo-log entry |
| 14 | live link check of the tab | build-biologic-website | `run_biologic_live_check_GSE140291.sh` with `MODE=live BOOK=<book>` | `live_check_<book>.json` |
| 15 | deliver `html_local/` to the outputs folder (`copy_results_to_output.py`) | copy-results | `run_biologic_live_check_GSE140291.sh` with `MODE=deliver_dry`, then `MODE=deliver` | `analysis_report/`, manifest |
| 16 | **last**: delete the raw OmniPath cache (keeps `resources/`), dry run first | decoupler | `cleanup_omnipath_cache_GSE140291.sh` (`PUBLISHED=yes DRY_RUN=0`) | `omnipath_cache_cleanup.log` |
| 17 | secret scan, commit and push (lead agent only) | conventions | - | commit |

Order constraints: 3 before 4 and 6; 5 before 6; 4 and 6 are independent (submit together); 10 before 11 and 12;
12 PASS before 13; 13 before 13b and 14; 13-15 before 16. Never run two renders of the same book at once (shared numbering
registry).

## Book layout (GSE140291)

| page | source |
|---|---|
| `Pathway_TF_Activity.qmd` (main page, bioLOGIC tab) | project table, aim, at-a-glance counts, inputs, methods summary, links to the main book |
| `02_progeny.qmd` | `bulkRNAseq-programs-PROGENy-signaling` template |
| `03_tf_activity.qmd` | `bulkRNAseq-programs-CollecTRI-DoRothEA` template |
| `04_activity_methods.qmd` | software table from `renv.lock`, container, repository, Slurm job table, reproduce commands, citations |
| `05_activity_downloads.qmd` | Excel workbooks (per comparison, per sample) and every TSV / JSON table |
| `Pathway_TF_Activity_notebook.htm` | executed notebook, written by step 11, not in the sidebar (`check_report` WARN, expected) |

## Transfer checklist (another analysis)

Change, and only change, these values:

1. Project id, repo name, project folder, book number `<NN>` and the runner suffix `_<id>`.
2. Organism (resources are organism-specific; PROGENy top-n, CollecTRI / DoRothEA organism argument).
3. Annotation release of the counts (symbol matching; the UniProt xref table for step 5 must be the same release).
4. The comparison list (`comp_*` of the model table; LRTs are not inputs) and the sample groups used for the
   sample-level subsets (here neuron / glia heatmaps - project-specific, drop or replace).
5. TFs / pathways of interest named in the chapter text.
6. bioLOGIC project, web folder and tab name; outputs folder.
7. Interpretive text: none of the GSE140291 conclusions transfer. Rewrite the overview and the chapter
   commentary from the new tables.

Keep unchanged: padj < 0.05 only (no score cut-offs), BH within each column, mlm primary for PROGENy, ulm for TFs,
minsize 5, the OmnipathR GitHub pin until a Bioconductor release fetches the organism correctly.

## Gotchas (learned on GSE140291)

- **nbstripout filter path.** `setup_jupyter_venv` writes the venv's python as the git `clean` and `textconv`
  filter. That python only exists inside the container, so `git add` / `git diff` of a `.ipynb` fails on the login
  node (`clean filter 'nbstripout' failed`; `git diff` aborts with "unable to read files to diff", which also aborts
  any grep-based secret scan piped from it). Commit from inside the container, or confirm the notebook has no outputs
  and use `git -c filter.nbstripout.clean=cat add`. Secret-scan with `git diff --cached --no-textconv` (or
  `git show --no-textconv <commit>`) and check the scan saw every file.
- **Delivery copies all of `html_local/`.** `copy_results_to_output.py` re-delivers every book and renames the
  previous delivery to `outdated_analysis_report_<date>`. Nothing is deleted; tell the analyst that the old copy
  doubles the space until they remove it.
- **Fresh render removes the notebook page**: always run step 11 after step 10.
- **Notebook scope**: the GSE140291 notebook recomputes the contrast-level PROGENy mlm and CollecTRI ulm results
  (identical to the book, max |diff| < 1e-13); DoRothEA and sample-level activities are read from the book tables.
  Say so in the methods chapter.
- **UniProt accessions** in the OmnipathR mouse regulons (e.g. Ahr = Q3U5D9) silently drop TFs unless translated
  (step 5). Report recovered and dropped counts from `regulon_coverage.tsv`.
- **Activity is not expression.** A TF can score low where its mRNA is high (Ahr in GSE140291). Report both.
- Any bioLOGIC DB write needs an explicit analyst approval and goes through the `bl_connection()` resolver.

## Safety

No credentials or DB connection details in the book, notebook or runners. The cleanup step deletes only inside
`workdir/<book>/omnipath_cache/` and refuses other paths.

## Agent Boundary

This module orchestrates. It does not replace the method rules of the component modules.

## Maintenance

Update when a component module, a runner or the chapter set changes. Maintainer: Stefan Boeing, PhD
(stefan.boeing@crick.ac.uk), The Francis Crick Institute.
