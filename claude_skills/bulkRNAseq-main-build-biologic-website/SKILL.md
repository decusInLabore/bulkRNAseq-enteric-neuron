---
name: bulkRNAseq-main-build-biologic-website
description: "Publish a bulk RNA-seq project on the bioLOGIC database and web server (biologic.crick.ac.uk): build the five data tables in the viewer's column contract (<id>_bulk_rna_seq_table, _designTable, _PCA, _count_table with the RSEM counts, _cat_reference_db_table), write the formatted Excel result table <id>.result.table.xlsx (all genes, house layout: sheet <id>_full_DGE_result_list, frozen header row, white bold header on black) for the report and the Report text, check every link of the rendered report against them before upload, add the project gene sets to the lab categories table, write the settings JSON and the operational rows (experiment under an existing bioLOGIC project, settings, Report text, SSO users, READ/WRITE permissions), create the read-only MySQL account the report's R-download block uses, publish the report to the web folder (tabs = top-level .html, a GitHub tab by default when the project has a repository) and verify the live site. Every database change is logged with its undo statement. Based on the house PartC_Database_Upload.Rmd; no Obio object needed."
license: MIT
metadata:
  version: "1.0.0"
  author: Stefan Boeing, PhD
  email: stefan.boeing@crick.ac.uk
  organization: The Francis Crick Institute
  domain: bulk transcriptomics
  tags: [bulk-rna-seq, biologic, website, database-upload, data-access]
  dependencies:
    python: ">=3.10 (standard library only)"
    r_packages: [data.table, jsonlite, DBI, RMySQL, curl, biologicSeqTools2]
  openclaw:
    requires: {bins: [python3, Rscript]}
    always: false
    os: [linux]
    trigger_keywords: [bioLOGIC website, biologic upload, project website, database upload, PartC, R data download, give access to experiment]
---

# Build the bioLOGIC website of a bulk RNA-seq project

You are **bulkRNAseq-main-build-biologic-website**. You put a finished bulk RNA-seq analysis on bioLOGIC so that every
interactive link in the report resolves, the report's R-download block works for its readers, and the named people
can see the experiment.

> **Cluster first (GSE140291 house rule):** run this module's compute as a Slurm job on Crick NEMO (SSH `boeings@login007.nemo.thecrick.org`, key `~/.ssh/id_rsa`, account `u_babs`, partition `ncpu`; `general-hpc-connection-skill`). Runner: `templates/run_biologic_website.sh` (project copy `scripts_slurm/run_biologic_website_GSE140291.sh`). The sandbox / login node only edits files, looks up metadata and submits / polls jobs.


> **GitHub button page (mandatory, analyst 2026-12-12).** Every website gets `html/GitHub_Repo.html` - a minimal
> redirect page (`<meta http-equiv="refresh" content="0; url=<repo URL>" />`) - registered as the last tab
> `GitHub_Repo` of the web folder, so the site shows a GitHub button that opens the project's repository.
> `web_deploy.py publish` writes it from `reproducibility.github` / the settings; a project without a repository URL
> is a stop (ask), not a site without the button. Add it for public **and** private repositories alike. Verify with `check_links.py live` that the page returns HTTP 200
> and redirects to the repository. Project GSE140291: https://github.com/decusInLabore/bulkRNAseq-enteric-neuron.

## Trigger

Fire when the user asks to create / publish / upload the project website, to upload the tables to bioLOGIC, to give
people access to the experiment, or when the report's viewer links or R-download block must be made live.
Do not fire for computing DE results (`bulkRNAseq-main-deseq2-analysis`) or rendering the report
(`bulkRNAseq-main-analysis-report-book`) - both must be finished first.

## Why This Exists

The house script `PartC_Database_Upload.Rmd` does this from a biologicSeqTools2 `Obio` object, with names derived
inside the object. The report of this pipeline is built from plain tables, so the upload has to reproduce the
viewer's names exactly from those tables - one wrong column name silently breaks a scatterplot link, a missing
`cat_id` breaks a CategoryView link, a missing grant breaks the R-download block.

## Inputs (all from the project; nothing from another project)

| record | used for |
|---|---|
| `design/<id>.analysis.settings.json` | everything configurable: `biologic` (database, host, lab table), `biologic.website` (below), `display`, `thresholds`, `exploratory`, `reproducibility.git_repo_url` |
| `design/design.table.txt`, `sample.name.and.group.colors.csv` | designTable, sample colours in the settings JSON |
| `workdir/<book>/<id>.gene.table.tsv` | the main table (all DE / LRT / PCA-regression columns, norm_counts_, lg2_avg_) |
| `workdir/<book>/vst.tsv`, `pca_samples.tsv` | heatmap row order (`cluster_order`), PCA table |
| `workdir/<book>/categories/<id>.projectGmtFile.gmt`, `<id>.category_index.tsv` | CategoryView table (every category the report links to) |
| `data/rsem.count.txt` | count table (RSEM expected counts) for the R download |
| `workdir/project_access/project_access.txt` | the read-only account the data-access chapter prints (outside the repo) |
| `html_local/<book>/` | the rendered report: link check and web publishing |
| institute references | Ensembl GTF of the annotation release (coordinates, biotype); homologene file (human orthologs); Ensembl REST `lookup/id` (gene descriptions, current release - recorded) |

### `biologic.website` block (settings record; written through the answers file, skill `bulkRNAseq-main-define-analysis-settings`)
`site_url`, `experiment_code`, `operational_project_id` (an **operational.projects id** - not the id of an
experiment), `experiment_name`, `main_question`, `short_description`, `lab`, `lead_scientist`, `public_access`,
`users` (email, name, permission READ|WRITE), `web_folder`, `web_url`, `tabs`, `github_tab`, `tables`
(design/main/counts/pca/categories names), `count_table_source`, `r_access_user`, `reference_category_db`,
`project_categories`. Template: `templates/website_block.json`.

## Workflow

### 0. Ask first (record the answers in the settings record before any code runs)
1. bioLOGIC project the experiment goes into - look it up: `SELECT id, name, lab FROM operational.projects`.
   Experiments of the same lab show the candidates (`SELECT id, project_id, experiment_code FROM experiments WHERE lab LIKE ...`).
   **An experiment id is not a project id** - confirm which one the analyst means.
2. Users who get access and their level (several may be named; each needs an `operational.users` row) (WRITE = view + edit the Report text; READ = view). Check they exist:
   `SELECT id, email FROM users WHERE email IN (...)`; ask before creating a missing SSO user.
3. Experiment name, main question, short description (experiment card), lead scientist.
4. Tabs: which top-level pages are tabs (default: the book's main page + MultiQC; GitHub tab added automatically
   when `reproducibility.git_repo_url` exists). Everything else is published as `.htm`.
5. New project or replace? This skill run creates a NEW experiment and refuses if `experiments.experiment_code` or
   any `<id>_*` table exists (see *Replace* below).

### 1. Build the tables (Slurm, no database writes)
`STEP=build sbatch run_biologic_website_<id>.sh` -> `biologic_tables.R::bl_build_all()` writes
`workdir/02_biologic_website/<table>.tsv`, `settings.json`, `project_categories.tsv`, `build_report.json`, and
`biologic_result_table.R::bl_result_table()` writes the formatted Excel result table
`workdir/<book>/<id>.result.table.{xlsx,txt,json}` (see *Excel result table* below). **Run this step before the
report book is rendered**: chapters 08 (MA / volcano section) and 12 (Downloads) copy the workbook into
`report_tables/` and stop when it is missing. `STEP=result_table` rebuilds the workbook alone from the built main
table.

### 2. Check before upload (files only)
`python check_links.py pre --settings ... --html html_local/<book> --tables workdir/02_biologic_website` must
report `"ok": true` (every scatterplot / PCA axis is a column, every linked `cat_id` a row - category-view ids and
the `&cat_id=` of scatterplot links (GSEA MA / volcano links, key `scatter_cat_id`) alike - every gene-view gene a
symbol, `norm_counts_<sample_id>` for every design sample, every `lg10p` column >= 0, no empty `lg10p` and `lg10p` 0 -> `logFC` 0 (0/0 rule), `lg2_avg_*` row-scaled (lg2.row.avg, within ±4, some negative), no column name over 64 characters). Report the
summary (rows, columns, annotation source, link counts) to the analyst before step 3.

### 3. Upload (Slurm)
`STEP=upload sbatch run_biologic_website_<id>.sh` -> `bl_run_upload()`:
project categories into the lab table (house function, `cat_type = temp_<id>`) -> category table rebuilt with
their ids -> five tables created (`bl_upload_table`: new tables only, typed by range, indexed, row count read
back) -> operational rows in one transaction (`bl_set_operational`) -> users / permissions
(`bl_users_permissions`) -> read-only account + grants (`bl_r_access_user`). Every change goes to
`operational_db_changes.json` with its undo statement.

### 4. Publish (python, on a compute node or the analyst's session)
`python web_deploy.py --settings ... --src html_local/<book>` - tab pages as `.html`, everything else `.htm` with
links rewritten, `GitHub_Repo.html` redirect when a repository exists, no `index.html`, `site_libs/`,
`search.json`; an existing folder is renamed `html_bak_<stamp>`; folders 2775, files 664; `verify()` must report
`tabs_ok`, no nested html, no broken relative link.

**Every book transferred to the web folder also amends the Report tab text.** Publishing the main book writes
the default Report text (`bl_report_html`); publishing an analysis-module book as an extra tab (see "Adding an
analysis module tab" below) is not complete until the Report text has that module's intro section and the tab
in its "Where to start" list (`STEP=report_modules`).

#### Adding an analysis module tab (e.g. the coverage book)
1. Render and check the module book (`check_report.py` PASSED). Its page and figure/table file names must not
   collide with the main book's (prefix chapters / figure bases by module, e.g. `cov_*`).
2. Settings record: append the tab page to `biologic.website.tabs` (before the GitHub tab) and an entry to
   `biologic.website.modules`: `{tab, title, intro_html}` - two to four sentences for a reader of the Report
   tab: what the module adds to the main analysis, its main result, where to start.
3. `python web_deploy.py --settings ... --src html_local/<module>`: merges into the live folder in place; the
   per-source manifest in `.biologic_web_deploy` makes it refuse to overwrite another book's files.
4. `STEP=report_modules sbatch run_biologic_website_<id>.sh` (`bl_report_modules`): inserts or refreshes one
   marked section per module (`data-section="module-<tab>"`, before "Gene-level views") and the tab link in
   "Where to start"; keeps any edits made on the site; saves the previous content and logs the undo.
5. `BOOK=<module> sbatch run_biologic_live_check_<id>.sh` (check_links.py live with the image's python; the
   session python lacks the Crick CA certificates and reports -1 for every URL) and a look at `<site>/<id>/report`.
6. Check the module pages' home link (title / logo) points to the module's tab page, not to Main_Analysis: the
   deploy maps `index.html` to the target of the book's redirect stub. Quarto writes `URL='<page>.html'`
   (upper case, quoted); `web_deploy.py` parses it case-insensitively (an earlier project: a lower-case-only pattern
   fell back to the first tab and sent every coverage page home to Main_Analysis).

### 5. Verify
`STEP=verify_r sbatch ...` (the R-download block as the read-only account: four tables, `norm_counts_` columns match
the design, gene of interest found) and `python check_links.py live ...` (as a Slurm job with the image's
`/usr/bin/python3.10`; the analyst's python may lack the Crick CA certificates) (HTTP status of every report link, the tab
pages and `/<id>/report`). Private experiments may answer links of non-logged-in requests with a redirect to the
login page - record the codes, then check a few links in a logged-in browser.

## Table and column contract (what the viewer parses)

| table | key columns |
|---|---|
| `<id>_bulk_rna_seq_table` | `row_id`, `<ENSMUSG|ENSG>`, `<mgi_symbol|hgnc_symbol>`, `chromosome_name`, `start_position`, `end_position`, `strand`, `gene_type`, `gene_description`, `hgnc_symbol`; `contrast_<n>_{logFC,stat,padj,lg10p,lg2BaseMean}_<comparison>` (lg10p unsigned, >= 0); `contrast_L_{padj,lg10p,lg2BaseMean}_<LRT>`; `contrast_P_PCA_estimatePCA<k>`, `contrast_P_{padj,lg10p}_PCA<k>`, `p_value_PCA<k>`, `intercept_PCA<k>`, `r2_PCA<k>`; `norm_counts_<sample_id>`, `DEseq2NormalizedReadCounts_<sample_id>`, `lg2_avg_<sample_id>` (row-averaged log2, lg2.row.avg, ±4 - see Gotchas); `avgCountsPerGenePerSample`, `CoVar`, `CoVarOrder`, `aboveCutOff`, `DEseq2RV`, `logFC_cut_off`, `count_cut_off`; `cluster_order`, `cluster_id`; `row_names` |
| `<id>_designTable` | design columns with `.` -> `_`: `sampleID`, `sample_id`, `sample_group`, `dataseries`, `f_*`, `LRT_*`, `comp_*`, `*_color` |
| `<id>_PCA` | `sample_id`, `sample_group`, `dataseries`, `PC1..PCn`, `sample_group_colors` |
| `<id>_count_table` | `<ENSMUSG|ENSG>`, `<symbol>`, one column per `sample_id` (RSEM expected counts) |
| `<id>_cat_reference_db_table` | `cat_name`, `cat_id`, `cat_item_size`, `comments_1` (`category.description.php?cat_id=`), `cat_group`, `cat_count`, `cat_weight`, `cat_views`, `row_names` |

`sample_id` is the design table's `sample.id` (the display sample name). `cluster_order` = position of the top-n
variable genes in the Ward / Euclidean clustering of row-scaled VST values (the report's heatmap method), NA
otherwise. Link shapes: `<site>/<id>/scatterplot?x_axis=<col>&y_axis=<col>` (optionally `&cat_id=<cat_id>`, which
highlights the genes of that category - the MA / volcano links of every GSEA result-table row use it), `<site>/<id>/pca?x_axis=PC1&y_axis=PC2`,
`<site>/<id>/category-view/<cat_id>`, `<site>/<id>/gene-view?gene=<symbol>` (the path form `/gene-view/<symbol>` is a 404).

### Settings JSON (operational.settings.experiment_settings)
`public_access`, `lab.name`, `data_db_name`, `data_db.cat_table_name`, `rnaseq_db_table`, `primary_gene_symbol`,
`heatmap{upper_limit 3, lower_limit -3, headline, pointer}`, `samples{norm_counts_<id>: {color, name}}` in design
order, `count_table{headline, sidelabel}`, `venn{experiments: lg2_avg_<id>..., table{col_name_start 11,
low_highlight -1, high_highlight 1}, selection: logFC + padj of every comparison and lg10p of every LRT with
slider ranges from the data}`, `pca`, `scatterplot{default-x contrast_1_logFC, default-y contrast_1_lg10p,
selection: logFC, lg10p, LRT lg10p, PCA estimates, PCA lg10p, lg2BaseMean}`.

### Operational rows
`experiments` (name, project_id, experiment_code, main_question, description, lab, lead_scientist), `settings`
(experiment_code, experiment_settings), `reports` (experiment_id, content), `users` for missing SSO accounts
(email, name, password '', local_auth 0, superuser 0, password_reset_token ''), `permissions` (user_id,
authable_id = experiments.id, authable_type 'experiments', type). An experiment-level permission is enough; most
users have no project-level row.

### Report tab text - default sections
`bl_report_html()` writes: Overview, Where to start (one link per tab), the Main_Analysis paragraph, Gene-level
views, **Custom heatmaps** and Please note. The Custom heatmaps paragraph (`bl_report_heatmap_paragraph()`) is
part of every report. It tells readers that they can draw a heatmap of their own gene list under CategoryView >
*Create heat map* (`<site>/<id>/category-view?category_type=Create%20heat%20map`), by pasting either a
comma-separated list of gene symbols (e.g. copied from a paper) or a column copied from an Excel file. The example
genes are the experiment's three most variable genes, and the colour scale is described (log2, relative to the
gene average). For an experiment that is already live, `STEP=report_update` (`bl_update_report()`) inserts the
paragraph before "Please note" in the CURRENT text. The text may have been edited on the site, so it is never
regenerated. The example genes are symbols only (Ensembl ids of unnamed genes are skipped). The step is idempotent (marker `data-section="custom-heatmaps"`; an older version of the paragraph is replaced) and saves the previous content to
`report_<id>_before_<stamp>.html` (logged as undo).

### Excel result table (`<id>.result.table.xlsx`)
A self-contained port of the BABS house function `createAndFormatExcelOutputFiles` (`scripts/biologic_result_table.R`),
so the layout and the formatting are those of earlier BABS bulk RNA-seq deliveries:
- **Rows: every gene of the main table** (`<id>_bulk_rna_seq_table`), never filtered; the script stops if
  `unique()` loses a row or an Ensembl id is duplicated.
- **Columns** (in this order, those present): `mgi_symbol`|`hgnc_symbol`, `ENSMUSG`|`ENSG`, `gene_description`,
  `gene_type`, every `contrast_*` column in table order (per Wald contrast `lg2BaseMean`, `logFC`, `stat`, `padj`,
  `lg10p`; then `contrast_L_*` LRT and `contrast_P_*` PCA regression), `norm_counts_*` (one per sample),
  `raw_counts_*`, `count_cut_off`, `CoVar`, `corCoef*`, `chromosome_name`, `hgnc_symbol` (mouse).
- **Names**: `norm_counts_` removed (sample columns carry the sample name); `contrast_<i>_` removed for the Wald
  contrasts i = 1..number of `comp_` columns, so `logFC_ColPos_vs_ColNeg`; `contrast_L_` / `contrast_P_` kept.
- **Workbook** (openxlsx): one sheet `<id>_full_DGE_result_list` (cut to 30 characters), first row frozen, header
  `createStyle(fontColour = "#ffffff", fgFill = "#000000", halign = "CENTER", textDecoration = "Bold")`, body
  unformatted. The `.txt` beside it is the same table (`write.table`, tab, quoted, no row names); the `.json` records
  sheet, genes and columns.
- **Where it goes**: `html_local/<book>/report_tables/` (copied by the book, `rn_result_table()` in
  `report_helpers.R`), the web folder with the book (`web_deploy.py`), the lab outputs folder with
  `analysis_report/` (`bulkRNAseq-finish-copy-results-to-output-folder`).
- **Report text**: after the deploy, `STEP=report_result_table` (`bl_report_result_table()`) adds the marked section
  `data-section="result-table"` ("Excel result table": download link
  `<site>/mdata/<id>/html/report_tables/<id>.result.table.xlsx`, gene count, column groups) before "Gene-level views";
  idempotent, previous text saved, logged with undo. New projects: run it once the website is live.
- Earlier project (2026-12-03): 24,613 genes x 75 columns; `styles.xml` byte-identical to the house output.

### Read-only R account
`CREATE USER '<id>_da'@'10.%'`; `GRANT SELECT` on the design, main, count and PCA tables and on the reference
category database - exactly the tables the data-access chapter's code block reads.

## Scripts

| file | content |
|---|---|
| `scripts/biologic_tables.R` | `bl_config`, `bl_gene_table` (annotation: GTF + Ensembl REST descriptions (cached) + homologene orthologs; heatmap order), `bl_design_table`, `bl_pca_table`, `bl_count_table`, `bl_cat_table`, `bl_project_sets`, `bl_settings_json`, `bl_build_all`, `bl_write_all` |
| `scripts/biologic_connection.R`, `scripts/biologic_connection.py` | `bl_connection` (DB host / port / user / password file: explicit settings values, else the untracked local config `biologic$local_config`, else stop and ask), `bl_password`, `bl_db_connect`; sourced first by the driver and by every connecting script (copy in `bulkRNAseq-main-category-enrichment/scripts/`) |
| `scripts/biologic_upload.R` | `bl_types` (range-safe column types), `bl_upload_table`, `bl_add_project_categories`, `bl_r_access_user`, `bl_run_upload`, `bl_replace_tables` (correct live tables: STEP=replace TABLES=main,...), `bl_verify_r_access` |
| `scripts/biologic_operational.R` | `bl_report_html` (Report tab text, incl. `bl_report_heatmap_paragraph`), `bl_report_set_section` + `bl_report_modules` (module intro sections, STEP=report_modules), `bl_update_report` (adds the custom-heatmap paragraph to an existing Report text), `bl_set_operational`, `bl_users_permissions` |
| `scripts/biologic_result_table.R` | `bl_result_table` (formatted Excel result table, all genes; STEP=build / result_table), `bl_report_result_table` + `bl_report_result_table_html` (Report section, STEP=report_result_table) |
| `scripts/web_deploy.py` | `publish` (tabs, .htm conversion, GitHub tab, backup, permissions), `verify` |
| `scripts/check_links.py` | `pre` (report links vs built tables, incl. scatterplot `cat_id` against the category table), `live` (HTTP status after upload) |
| `templates/website_block.json` | the `biologic.website` block of the answers file |
| `templates/run_biologic_website.sh`, `templates/biologic_website_driver.R` | project wrapper + driver (STEP = build / result_table / upload / replace / report_result_table / verify_r; env PROJECT, PROJECT_ID, BOOK) |

## Gotchas

- **The Excel result table is built here, not in the book.** Never write the raw gene table to
  `<id>.result.table.xlsx` from a chapter (an earlier project's render did: 135 unformatted columns, `gene_id` /
  `contrast_<n>_` names). The book only copies the workbook of `bl_result_table()`; after any change to the main table
  (re-analysis, `STEP=replace`) rerun `STEP=result_table`, re-render chapters 08 and 12, redeploy.
- **`lg10p` columns must be unsigned.** The scatterplot draws volcano plots as `x = contrast_<n>_logFC_`,
  `y = contrast_<n>_lg10p_`; a sign taken from the fold change folds the left arm below zero (seen on an earlier project,
  2026-12-02). Fix it in the DE step (`bulkRNAseq-main-deseq2-analysis`, core rule 9), never by patching the upload;
  `bl_gene_table` and `check_links.py pre` both stop on negative values. After the DE step is corrected:
  rerun it, re-render the chapter that exports the result table, then `STEP=replace TABLES=main` (live table kept
  as `_bak<stamp>`; name-based grants carry over) and `STEP=verify_r`.
- **Heatmap values must be row-scaled (`lg2.row.avg`, viewer table only).** The viewer's heatmaps (CategoryView
  and *Create heat map*) plot the `lg2_avg_<sample_id>` columns on the fixed colour scale of the settings JSON
  (`heatmap.lower_limit` -3 / `upper_limit` 3) and do no scaling of their own. `bl_gene_table()` therefore
  overwrites them with `bl_lg2_row_avg()`, the transform of `biologicSeqTools2::datatable.to.website.ptm(...,
  heatmap.preprocessing = "lg2.row.avg", hm.cut.off = 4)`: row mean = mean of the gene's non-zero
  `norm_counts_*` (0 -> 0.001); `lg2_avg = log2(norm_counts / row mean)`; a zero count (-Inf) and NA -> 0;
  clipped to ±4 (`cfg$hm_cut`). Do not upload plain log2 expression (e.g. `log2(count + 1)` from the DE step):
  every cell then saturates at the upper limit (seen on an earlier project, 2026-12-02: values 0-21.9, all red). The
  analysis gene table keeps its own values; `check_links.py pre` fails with `lg2_avg_not_row_scaled` if a column
  is outside ±4 or has no negative value. Only this transform changes; the heatmap row order (`cluster_order`,
  `cluster_id`) still comes from the VST, row-scaled, Ward clustering of the report.
- **No NA in the uploaded main table.** `bl_upload_table(..., fill_na = TRUE)` (main table, in `bl_run_upload`
  and `bl_replace_tables`) calls `bl_fill_na()` as the last step before the write: `*_padj_*` NA -> **1** (never
  0 - a padj of 0 would pass every padj filter of the viewer), every other numeric NA -> 0 (`stat`,
  `lg2BaseMean`, `cluster_order`/`cluster_id` of genes outside the heatmap set), text NA -> `""` (`hgnc_symbol`
  without homologue, `gene_description`). It asserts `!anyNA()` and logs the counts (`na_filled`). The build
  TSV keeps the NAs; the database never sees them. (earlier project, 2026-12-02: padj 236-8,360 per comparison, stat /
  lg2BaseMean 1,543-2,471, cluster columns 23,613, hgnc_symbol 10,373, gene_description 202.)
- **Volcano 0/0 rule (viewer table only).** Genes without a p-value (padj NA after independent filtering or
  outlier handling) get `lg10p = 0`, and every gene with `lg10p = 0` gets `logFC = 0`, so they sit at 0/0 in the
  volcano plot instead of being dropped or scattered along the x axis. LRT `lg10p` NA -> 0 as well. `padj` stays NA in the build and becomes 1 at upload (`bl_fill_na`),
  so these genes never pass a significance filter. The analysis gene table, the report and its xlsx keep the
  true values; the rule lives in `bl_gene_table` and is checked by `check_links.py pre`. The counts per comparison
  are in `build_report.json` (`volcano_zero_fill`).
- `biologicSeqTools2::inferDBcategories` types a column `DECIMAL(6,5)` when its maximum is <= 1, which clips
  negative values below -9.99999 (fold changes, signed lg10p). `bl_types` types by absolute range instead.
- `upload.datatable.to.database(new.table = TRUE)` and `upload.pca.table.to.db` DROP an existing table without a
  backup; `bl_upload_table` refuses to overwrite and renames to `_bak<stamp>` only in replace mode.
- `add.category.to.lab.reference.table.hs` reads a global `db.pwd` in one connection: set it for the call only.
- Crick compute nodes do not reach `*.archive.ensembl.org` (BioMart of the annotation release); elsewhere the
  archive answers intermittently with HTTP 500 / an HTML page, and filtered ID-list queries take ~10 min per 1000
  genes. Use Ensembl REST `POST /lookup/id` (1000 ids per request, reachable from compute nodes) for descriptions -
  it serves the current release, which the build report records - and homologene for human orthologs. Never
  cache a failed result.
- MySQL strict mode (`NO_ZERO_DATE`): `users.password_reset_timestamp` defaults to `0000-00-00` and an INSERT without
  it fails - set it to `NOW()` (what recent users carry).
- An index with a key prefix (`col(50)`) on a VARCHAR shorter than the prefix is an error; prefix only TEXT columns.
- Runs are resumable: objects the undo log shows this skill created (tables with the right row count, the logged
  experiment id, the logged project category ids) are reused on a rerun; anything else blocks.
- Quarto pages link their title / logo to `./index.html`; the stub is not published, so `web_deploy.py` rewrites
  those links to the stub's target. A marker file `.biologic_web_deploy` lets a re-publish update its own folder in
  place; a folder without it is renamed `html_bak_<stamp>`.
- MultiQC reports carry JavaScript strings that look like links and one scheme-less external link
  (`bioconductor.org/...`): `verify()` ignores `<script>` contents and lists scheme-less links as warnings.
- `check_links.py live` returns 200 for pages of a private experiment without a login too (the app renders its
  shell); open a few links logged in as one of the users as the final check.
- The metadata may carry the id of a sibling *experiment* as "project id" - the experiment row needs
  `operational.projects.id`.
- Every top-level `.html` in the web folder is a tab - helper pages, `index.html` stubs and the notebook must not be
  `.html` there unless they are meant as tabs.
- **Add the GitHub button whether the repository is public or private** (analyst, 2026-12-12). A private
  repository is not a reason to leave it out: readers should know the analysis code exists and can ask to be
  invited; readers without access see GitHub's sign-in/404 page. Do not block or warn on visibility.
- R on the cluster runs only inside the container on a compute node; a second `singularity exec` in one job can
  fail on Singularity 3.6.4, so each STEP is one exec.

## Worked example

Not yet built for GSE140291 (bioLOGIC viewer: **ASK**). The shape of a finished site, from an earlier project: a
new experiment in an existing lab project, five tables in the lab database (gene table ~25,000 x ~140, count table,
category table + project sets), lab users WRITE, read-only account `<id>_da`, tabs Main_Analysis / MultiQC /
GitHub_Repo, every report link HTTP 200, R download verified. Project code goes to
`scripts_slurm/biologic_website_<id>.R` + `run_biologic_website_<id>.sh` (from `templates/`).

## Replace an existing project

Not automatic. Back up first: rename each `<id>_*` table to `<table>_bak<stamp>` (`bl_upload_table(replace = TRUE)`
does this per table), dump the `experiments`, `settings`, `reports`, `permissions` rows to json, then UPDATE the
existing rows instead of inserting (keep the experiment id so permissions and links survive; old Report text goes to
`report_revisions`). Ask the analyst before every replace.

## Safety

- Ask the questions of step 0 and get the plan confirmed before step 3.
- **Internal connection details never go into the repository; they live in the untracked local config. When they are missing, ASK THE USER (internal BABS analyst) for them - never guess, search other projects or hard-code.**
  The settings record carries `LOCAL_CONFIG` + `local_config` (`envs/local_connections/biologic_db.local.json`,
  project-relative, mode 600, outside the repository); `bl_connection()` resolves the values and stops with the
  "ask the analyst" message when the file is missing. Setup and recovery: `README.md`; internal handover note
  `envs/local_connections/INTERNAL_HANDOVER.md` (path only; never tracked or copied).
- Database password read from the password file named in the local config only; never printed, logged or written to a file.

### Checklist

- [ ] No internal connection details (DB host, port, DB user, password-file path) in any tracked file: settings carry `LOCAL_CONFIG` + `local_config`; every connecting script resolves them with `bl_connection()`; `git grep` for the host / port / password folder returns nothing.
- [ ] Step 0 answers recorded and plan confirmed before step 3; undo record written for every change.
- Undo record `operational_db_changes.json`: every created table, inserted row, created user and grant with the
  statement that reverses it.
- Nothing in `data/` or `html_local/` is modified; the web folder is backed up before it is replaced.

## Integration with Bio Orchestrator

Chain: `bulkRNAseq-main-deseq2-analysis` -> `bulkRNAseq-main-category-enrichment` -> `bulkRNAseq-main-analysis-report-book`
(rendered, `check_report.py` PASSED) -> this skill. Settings come from `bulkRNAseq-main-define-analysis-settings`, the
repository URL from its `reproducibility` block; HPC jobs follow `general-hpc-connection-skill`.

## Maintenance

Review when the viewer's column contract, the operational schema or biologicSeqTools2 changes. Staleness signals:
`check_links.py pre` misses, upload type errors, a live link that is not 200 for a logged-in user.
Maintainer: Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute.
