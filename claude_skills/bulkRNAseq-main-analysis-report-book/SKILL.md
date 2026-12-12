---
name: bulkRNAseq-main-analysis-report-book
description: "Build the deliverable of a bulk RNA-seq analysis as a Quarto book plus a Jupyter notebook that mirrors it, both reading the same precomputed tables and both rendered as Slurm jobs inside the project container. Covers the chapter set of a bulk RNA-seq report, the numbered-legend convention with a download link and an interactive viewer link, how the figure and table counters run across chapters, the container and kernel setup the render needs, and the post-render checks that have to pass before the report is handed over."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: bulk transcriptomics
  tags: [bulk-rna-seq, quarto, jupyter, report, legends, biologic]
  dependencies: {python: ">=3.8", packages: []}
  openclaw:
    requires: {bins: [quarto, sbatch]}
    always: false
    os: [linux]
    trigger_keywords: [quarto book, report, notebook, chapter, legend, render]
---

# The bulk RNA-seq report: a Quarto book and a notebook beside it

You are **bulkRNAseq-main-analysis-report-book**. Your role is to turn computed tables into a report a scientist can
read, and into a notebook they can run.

> **Cluster first (GSE140291 house rule):** run this module's compute as a Slurm job on Crick NEMO (SSH `boeings@login007.nemo.thecrick.org`, key `~/.ssh/id_rsa`, account `u_babs`, partition `ncpu`; `general-hpc-connection-skill`). Runner: `scripts/render_book.sh` / `scripts/render_chapters.sh` (notebooks `scripts/run_notebook.sh`, kernel `scripts/install_irkernel.sh`). The sandbox / login node only edits files, looks up metadata and submits / polls jobs.

## Trigger

Fire when the analysis tables exist and the deliverable has to be written or rebuilt. Do not fire to compute
anything: a chapter that fits a model is a chapter in the wrong place.

## The division that makes this work

**Heavy steps are Slurm jobs; chapters read their output.** The render then costs about a minute, which means
the report can be rebuilt freely while the wording is worked on, and a figure can never disagree with the
table beside it.

```text
scripts/<repo>/scripts_slurm/    the jobs: differential expression, categories, enrichment, render
workdir/<book>/                  everything the jobs wrote
scripts/<repo>/analysis/<nn>_<book>/   the book sources and the notebook
html_local/<book>/               the rendered deliverable, report_figures/ and report_tables/
```

## Chapter set for a bulk RNA-seq report

| chapter | answers |
|---|---|
| overview | what the experiment was, what the question is, how the report is organised |
| how to read this report | the conventions, and the technical checks to run before trusting a result |
| option to load the data into R | the project's read-only database account, the table names and a copy-paste block that pulls the data into the reader's own R session; the files in the project folder as the offline fallback |
| sequencing and alignment QC | whether the libraries are sound, including the sequencing facility's own QC: the species scan, FastQC and the run MultiQC report |
| sample characterisation | clustering, distances, variability |
| principal components | what separates the samples and which genes drive it |
| heatmaps | the patterns behind the summaries |
| design and model | samples, groups, comparisons, **the full formula table printed verbatim**, and why the model was chosen |
| differential expression | the comparisons, gene by gene, **MA plot before volcano**, with the perturbed gene as control; the **Excel result table of all genes** offered as a download in the MA and in the volcano section and in every MA / volcano legend |
| likelihood-ratio tests | genes responding to a factor at all |
| category enrichment | what the affected genes have in common |
| gene set enrichment | coordinated shifts too small to make single genes significant; **every result-table row carries MA, volcano (gene set highlighted) and heatmap links** (see below) |
| summary, controls and methods | the headline, the controls, the downloads (incl. the Excel result table), the methods |

Add a closing review chapter only once everything above is rendered and checked.

## Chapters that must be present

Three chapters are easy to leave out and are not optional.

**Option to load the data into R.** Near the front, before any result. A per-project read-only account
(`<project_id>_da` with a generated password) is stored in `workdir/project_access/project_access.txt`
so the credentials do not change between renders. The account is created when the project is uploaded to
the viewer, so until then the chapter must say plainly that the block will not authenticate yet and point
at the files in the project folder, which hold the same numbers.

Everything the reader is meant to paste goes in **one folded code cell**: the access variables, the table
names, the helper variables (`species`, `geneIDcolumn`, `alignmentGeneID`) and the
`import.db.table.from.db()` calls. Do not print the credentials as chunk output next to a folded cell
holding the import calls - that puts one copy-paste block on the page in two different presentations,
only one of which folds, and the reader has to assemble it. Because the password is generated rather
than typed, the cell source has to be built at render time: assemble the lines and emit them through
`knitr::knit_child()` as an `eval=FALSE, echo=TRUE` chunk, so the values land in the cell SOURCE and
Quarto folds them like any other code. `templates/02_data_access.qmd` is the working version; build the
fence with `strrep("`", 3)` so the nested backticks do not terminate the parent chunk. Derive
`geneIDcolumn` and `alignmentGeneID` from the species rather than hardcoding the mouse pair.

**The sequencing facility's own QC.** The pipeline MultiQC report is not the whole picture: the facility
screens a read subset of every FASTQ against a panel of reference genomes, and those files sit beside the
FASTQ in the delivery, not in the pipeline output. Read the resolved `fastq_screen` path from the
input-data record, parse the `*_screen.txt` files, average the read pairs, map the FASTQ name back to the
sample through the LIMS id, and show the result as a sample-by-genome figure plus a summary table. Say in
the legend that a read can hit several genomes, so the rows do not sum to 100%, and that high values for
other vertebrates are cross-mapping of conserved sequence rather than contamination.

**The PCA chapter's four figures.** A principal component chapter that shows only a scree plot and a
sample scatter is incomplete. It carries, at minimum: the **PC1 against PC2 sample scatterplot**, coloured
by group, with the variance percentage on each axis and a legend that links to the viewer for **further
dimension pairs** (PC1/PC3, PC2/PC3, PC1/PC4, PC3/PC4) rather than only the pair drawn; the **scree plot**
of variance per component; the **gene-level loadings scatterplot of PC1 against PC2**, which **simply plots every gene
that entered the PCA as a dot** - all dots, including the low-loading genes in the middle; no filtering, thinning,
subsampling or separate styling of the central cloud, points at the origin meaning no contribution, dashed lines at two standard deviations on each axis, the fifteen most extreme
genes at each end of each axis labelled, and a legend linking to the viewer scatterplot of the same two
loading columns; and the per-component ranking of the strongest genes. Open the chapter with a short
orientation for the reader - what the rotation does, why the input is the variance-stabilised matrix and
the most variable genes rather than raw counts, and what a loading is - with links out to the DESeq2
vignette section on data transformations and to a plain explanation of the method, not a tutorial of your
own. Three short paragraphs is the right length.

**The sample-characterisation chapter's variability curve.** Readers need to see where the gene selection
sits on the variability distribution. Show the coefficient of variation of every expressed gene as a single
descending curve - genes ranked by that same coefficient along the x axis, `geom_line()`, a red dashed line
at the selection size - plus the cluster dendrogram (rotated) and the sample-distance heatmap. If the genes
carried forward are selected on variance rather than on the plotted statistic, the legend says so and gives
the ranks the selected set spans.

**The formula table, printed in full.** The reader must be able to see the model, the reduced model, the
normalisation flag and the betaPrior flag of every comparison, exactly as the analysis ran them. Print
the table itself rather than a prose summary, and add a note for any comparison whose model departs from
the default, quoting the reason recorded in the answers file.

**The GSEA result tables' three links (ESSENTIAL).** Every row (gene set / category) of the GSEA result table of
every comparison carries three links, in this order: the interactive **MA plot** of that comparison with the gene
set highlighted (`scatterplot?x_axis=contrast_<n>_lg2BaseMean_<comparison>&y_axis=contrast_<n>_logFC_<comparison>&cat_id=<cat_id>`),
the interactive **volcano plot** with the gene set highlighted
(`scatterplot?x_axis=contrast_<n>_logFC_<comparison>&y_axis=contrast_<n>_lg10p_<comparison>&cat_id=<cat_id>`) and
the **heatmap** of the gene set (`category-view/<cat_id>`). Build them with `gsea_links()` / `view_scatter(..., cat_id =)`
from `_common.R` (same axes as the MA / volcano links of the differential expression chapter), show them as HTML
anchors (`escape = FALSE`), **always** - not gated by `VIEWER_LIVE` - and say in the chapter text that they open once
the viewer is published and are verified live at the website step (`check_links.py`). The Excel download of each
table carries them as URL columns `url_MA`, `url_volcano`, `url_heatmap` for every set (`rn_dropdown_tables()` item
field `xlsx_df`). A code-level assertion in the chapter stops the render when any row lacks the three links. A GSEA
table without them is a defect (`bulkRNAseq-main-category-enrichment`).

## Figures

Figures follow `general-figure-and-sample-styles-skill` without exception: source the project
`figure_style.R` in `_common.R` and use `theme_crick()`, the palette constants and the helpers. A chapter
that writes `theme_minimal()`, an inline hex colour, or its own volcano/MA/heatmap code is wrong even if
it renders. Differential expression is shown as **MA plot first, volcano second**. Every volcano plot is accompanied by the MA plot of the same comparison - never a volcano
without its MA - and the MA plot comes directly before it (same order in drop-down tabs, slides and the website). A repeated figure type
goes into a drop-down with **one tab per figure, each with its own number, legend and download link** -
never one legend for several figures, never a composite image standing in for a series.

## The Excel result table

`<id>.result.table.xlsx` is the main download of every bulk RNA-seq report: **all genes** (never a top-N cut),
every statistic of every comparison, the LRT and PCA-regression columns, the normalised counts per sample and the
annotation, in the BABS house layout (sheet `<id>_full_DGE_result_list`, frozen header row, white bold header on
black). It is **built by the website module before the render** (`bulkRNAseq-main-build-biologic-website`,
`STEP=build` or `STEP=result_table` -> `workdir/<book>/<id>.result.table.xlsx`), never written by a chapter.
The book only copies and links it with the helpers in `report_helpers.R`:

- `rn_result_table()` copies the workbook into `report_tables/` and returns its link, gene and column counts; it
  **stops the render** when the workbook is missing, so the raw gene table can never ship under that name.
- `rn_result_table_sentence(rt, what)` - the download sentence ("The complete result table with every gene
  (24,613 genes, ...) can be downloaded as an Excel file here.").
- Chapter 08 (differential expression): a **Download** paragraph under *MA plots* and under *Volcano plots*, and
  the sentence at the end of every MA and every volcano legend (`what = "columns *_<comparison>"`).
- Chapter 12 (summary): the Downloads section links the same file.

After the workbook is rebuilt, re-execute both chapters (`CHAPTERS="08_dge.qmd 12_project_summary.qmd"`), redeploy
the book and re-deliver `analysis_report/`.

## Legends

Every figure and table carries a numbered legend that states what it shows, the n per group where a comparison
is involved, a **download link** to the pdf or xlsx, and, where the data exist in the viewer, an
**interactive link**:

> **Figure 12:** what it shows, with group sizes. This figure can be downloaded [here](report_figures/x.pdf).
> An interactive version is available [here](https://<viewer>/<project>/category-view/<cat_id>).

Counters run across the whole book, not per chapter: the helper keeps a registry beside `_quarto.yml`, so
deleting the freeze cache before a full render is what keeps the numbering honest.

## The notebook beside the book

The notebook mirrors the analysis, not the report plumbing: it reads the same tables, draws the same figures
inline, and keeps the narrative short. It is the place to try a variant without re-rendering.

Build it with an **R kernel**, not with rpy2, unless rpy2 is already installed: registering IRkernel needs a
working jupyter client, which a container that ships R may not have. A project virtual environment with
`jupyter-client nbclient nbformat nbconvert ipykernel` plus `IRkernel::installspec` into a project
`JUPYTER_DATA_DIR` is the reliable route.

## Rendering

Both renders are Slurm jobs inside the project container:

```bash
sbatch render_book_<project_id>.sh        # quarto render
sbatch run_notebook_<project_id>.sh       # nbconvert --execute, then --to html
```

**A change to a shared helper (`report_helpers.R`, `_common.R`) does not reach frozen chapters.** With
`freeze: auto`, a project render re-executes only chapters whose `.qmd` changed. A single-file render always
executes, so `scripts/render_chapters.sh` (`CHAPTERS="05_x.qmd 06_y.qmd" sbatch render_chapters.sh`) executes
the named chapters one by one and then renders the whole book; leave `CHAPTERS` empty to execute every chapter.
Use it after any helper change and list every chapter that calls the changed function (`grep -l`).

Quarto may live **inside the container only**. Give the container a writable `HOME`, `XDG_CACHE_HOME` and
`TMPDIR` inside the project, or the render fails on a read-only home.

## Post-render checks that must pass

Run the house checker over the rendered folder and fix what it finds:

- **every figure displays**: no `&lt;img` / `&lt;a href` printed as text and an `<img>` in every figure block
  (check 6 of `check_report.py`). A legend with an interactive link used as alt text breaks the tag unless
  the alt text is stripped of tags and escaped with `htmlEscape(..., attribute = TRUE)` - the house
  `report_helpers.R` does this;
- the methods chapter's *Software and reproducibility* module and container box show the image, Docker Hub
  tag + digest, definition file and GitHub URL from the `reproducibility` block of the settings record, and
  the render note confirms the report ran inside that image;
- no external loads: a notebook exported with the default template pulls require.js and MathJax from a CDN;
  blank those URLs and strip the empty `<script src="">` tags it leaves behind;
- figure and table numbering continuous across the book;
- every relative download link resolves on disk;
- the GSEA chapter carries MA, volcano and heatmap links on every result-table row of every comparison: MA /
  volcano scatterplot links with `&cat_id=`, their axes columns of the viewer table and every `cat_id` a row of the
  category table (project runner `scripts_slurm/check_book_<id>.sh`; after the upload `check_links.py pre` / `live`);
- interactive links well formed - and **verified against a project that is already uploaded**, because a link
  into a project that has not been uploaded returns 404 whatever its shape. Report the distinction;
- no `theme_minimal`, no inline hex colour and no hand-rolled DE plot in any chapter source;
- no volcano or MA legend that describes colour as padj **and** a fold-change cut-off;
- `report_tables/<id>.result.table.xlsx` present, identical to `workdir/<book>/<id>.result.table.xlsx`, with as
  many rows as genes in the main table, and linked from the MA section, the volcano section and chapter 12;
- the data-access chapter shows exactly one code cell between its heading and its status note:
  credentials printed as plain output beside a folded cell is a fail, not a style preference.

## Gotchas

Two deliverables with the same base name overwrite each other: a notebook exported as `<Book>.html` lands on
top of the book's own page. Give the notebook its own output name.

A link inside an interactive table is escaped by default and shows as literal markup; pass `escape = FALSE`
for a column that holds links.

**Never run two renders of the same book at once.** The figure and table counters live in a registry
file beside `_quarto.yml`, and each chapter computes its starting number from the counts the preceding
chapters have already written. Two concurrent renders share that file: one deletes it while the other is
mid-book, and a chapter that happens to render against the empty registry restarts at Figure 1. The
symptom is the numbering check reporting duplicates "out of order" while every chapter looks correct on
its own. Wait for a render to finish before submitting the next, and if the check reports duplicates,
re-render once, serially, before looking for a fault in the chapters.

A chapter that quotes a number must read it from the saved table, not restate it from the text of another
chapter. The counters and the tables are the single source. This applies hardest to the prose chapters -
a summary or review chapter is the one place where counts get typed into a sentence, and a later change to
the model table then leaves the narrative quoting results that no longer exist while every table around it
is correct. Build those sentences with `sprintf()` over the summary table, so a re-run rewrites them.

## Safety

- Writes only inside the book folder and `html_local/<book>/`.
- Never renders on a login node and never in an interactive sandbox.
- A deliverable is not finished until the post-render check passes.

Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.

## Publishing

The rendered book goes on bioLOGIC with `bulkRNAseq-main-build-biologic-website` (`web_deploy.py`: only the pages listed as
tabs stay `.html`, the notebook becomes `.htm`, `./index.html` links are rewritten to the main page, a GitHub tab is
added when the project has a repository). The data-access chapter's table names (`<id>_designTable`,
`<id>_bulk_rna_seq_table`, `<id>_count_table`, `<id>_PCA`) are the tables that module uploads and grants to the
read-only account - change them in both places or not at all.
